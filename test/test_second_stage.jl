# Tests of the ATT(r,t)-first second stage.
# Uses a small deterministic panel: regions s1..s8 observed 2001-2006 with cell sizes that vary by
# region and period; y = region effect + period effect + treatment effect + within-cell noise.

using Dates

const SECOND_STAGE_AGGS = ["cohort", "simple", "region", "rgt", "time", "calendar"]

function small_panel(; cohorts::Dict{String, Int}, n_regions::Int = 8, years = 2001:2006,
                     effect::Float64 = 0.0, noise::Float64 = 0.0, shock = nothing)
    region_col = String[]; year_col = Int[]; y_col = Float64[]
    for si in 1:n_regions, (k, yr) in enumerate(years)
        r = "s$si"
        g = get(cohorts, r, nothing)
        n_rt = 2 + mod(si + 2 * k, 4) + (si == 1 && k >= 4 ? 5 : 0)
        for j in 1:n_rt
            y = si + 0.5 * k^2 + noise * sin(37 * si + 11 * k + 3 * j)
            if !isnothing(g) && yr >= g
                y += effect * (1 + 0.5 * (yr - g))
            end
            if !isnothing(shock) && r == shock.region && yr == shock.year
                y += shock.size
            end
            push!(region_col, r); push!(year_col, yr); push!(y_col, y)
        end
    end
    return DataFrame(region = region_col, year = year_col, y = y_col)
end

function quiet_didint(data, cohorts::Dict{String, Int}; kwargs...)
    treated = sort(collect(keys(cohorts)))
    return Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        didint_table("y", "region", "year", data; treated_regions = treated,
                      treatment_times = [cohorts[r] for r in treated], nperm = 19, seed = 1234,
                      kwargs...)
    end
end

const STAG_COHORTS = Dict("s1" => 2003, "s2" => 2003, "s3" => 2005, "s4" => 2005)
const COMMON_COHORTS = Dict("s1" => 2004, "s2" => 2004, "s3" => 2004)

@testset "The batched engine reproduces the regression-based estimates" begin
    # The jackknife and RI recompute estimates with the batched engine; at the observed
    # assignment it must reproduce every sub-aggregate and aggregate.
    # Uses the hand-built design of test_construct_diff_df.jl (A treated 2005, B 2007).
    # More engine tests are in test_engine.jl.
    labels = Dict("A" => Date(2005), "B" => Date(2007))
    policies = Dict("A" => DiDInt.DEFAULT_POLICY, "B" => DiDInt.DEFAULT_POLICY)
    for use_pre_controls in [false, true]
        diff_df, ri_diff_df = run_construct_diff_df(use_pre_controls)
        long_diffs = vcat(diff_df, ri_diff_df)
        regions = unique(long_diffs.region)
        for weighting in ["both", "att", "diff", "none"]
            att_rt = DiDInt.build_att_rt(diff_df, weighting, "hc1", nothing)
            engine = DiDInt.build_engine(long_diffs, DiDInt.att_rt_cells(att_rt), regions, weighting)
            L, P = DiDInt.assignment_row(regions, labels, policies, Dict(DiDInt.DEFAULT_POLICY => 1))
            for agg in SECOND_STAGE_AGGS
                results = DiDInt.aggregate_att(DiDInt.sub_aggregate_results(att_rt, agg, weighting, "hc1"),
                                               agg, weighting, "hc1")
                est = DiDInt.engine_estimates(engine, results, agg, weighting, use_pre_controls, reshape(L, 1, :), reshape(P, 1, :))
                suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
                @test vec(est.sub) ≈ Float64.(results[!, suffix]) atol = 1e-10
                @test est.top[1] ≈ results.agg_att[1] atol = 1e-10
            end
        end
    end
end

@testset "Zero effect: parallel trends, no noise, unequal cell sizes" begin
    # Every agg returns 0 for every weighting and use_pre_controls
    data = small_panel(cohorts = STAG_COHORTS)
    for agg in SECOND_STAGE_AGGS, weighting in ["both", "att", "diff", "none"], upc in [false, true]
        results = quiet_didint(data, STAG_COHORTS; agg = agg, weighting = weighting, use_pre_controls = upc)
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        @test all(abs.(results[!, suffix]) .< 1e-10)
        @test abs(results.agg_att[1]) < 1e-10
    end
end

@testset "Weight of an ATT(r,t) within its sub-aggregate: n_{r,t} under att/both, 1 under diff/none" begin
    # Two cohorts; the treated regions have different numbers of observations per period
    cohorts = Dict("s1" => 2004, "s2" => 2004, "s3" => 2005)
    data = small_panel(cohorts = cohorts, n_regions = 6, effect = 1.0, noise = 0.3)
    cell_n(r, yr) = count((data.region .== r) .& (data.year .== yr))
    for weighting in ["both", "att", "diff", "none"]
        rgt = quiet_didint(data, cohorts; agg = "rgt", weighting = weighting)
        n_t = [cell_n(rgt.region[i], year(rgt.t[i])) for i in 1:nrow(rgt)]
        @test length(unique(n_t)) > 1
        u = weighting in ["both", "att"] ? Float64.(n_t) : ones(nrow(rgt))
        @test DiDInt.treated_unit_weights(DataFrame(n_t = n_t), weighting) == u

        # Every sub-aggregate is the u-weighted mean of its ATT(r,t)'s
        cohort = quiet_didint(data, cohorts; agg = "cohort", weighting = weighting)
        for i in 1:nrow(cohort)
            of_cohort = rgt.gvar .== cohort.treatment_time[i]
            @test cohort.att_cohort[i] ≈ sum(u[of_cohort] .* rgt.att_rgt[of_cohort]) / sum(u[of_cohort])
        end
        simple = quiet_didint(data, cohorts; agg = "simple", weighting = weighting)
        for i in 1:nrow(simple)
            in_cell = (rgt.gvar .== simple.gvar[i]) .& (rgt.t .== simple.time[i])
            @test simple.att_gt[i] ≈ sum(u[in_cell] .* rgt.att_rgt[in_cell]) / sum(u[in_cell])
        end
        by_region = quiet_didint(data, cohorts; agg = "region", weighting = weighting)
        for i in 1:nrow(by_region)
            of_region = rgt.region .== by_region.region[i]
            @test by_region.att_r[i] ≈ sum(u[of_region] .* rgt.att_rgt[of_region]) / sum(u[of_region])
        end
    end
end

@testset "Consistency: under att/both, agg_att is the same for every agg" begin
    # DID-INT eq. 49 with the eq. 84 weights
    data = small_panel(cohorts = STAG_COHORTS, effect = 1.0, noise = 0.3)
    for weighting in ["att", "both"], upc in [false, true]
        agg_atts = [quiet_didint(data, STAG_COHORTS; agg = agg, weighting = weighting, use_pre_controls = upc).agg_att[1]
                    for agg in SECOND_STAGE_AGGS]
        @test all(isapprox.(agg_atts, agg_atts[1]; atol = 1e-10))
    end
end

@testset "SE fallbacks: single ATT(r,t) groups and HC2-HC4" begin
    # One treated region per cohort, so every simple cell holds a single ATT(r,t)
    cohorts = Dict("s1" => 2003, "s3" => 2005)
    data = small_panel(cohorts = cohorts, effect = 1.0, noise = 0.3)
    simple = quiet_didint(data, cohorts; agg = "simple")
    rgt = quiet_didint(data, cohorts; agg = "rgt")
    for i in 1:nrow(simple)
        j = findfirst((rgt.gvar .== simple.gvar[i]) .& (rgt.t .== simple.time[i]))
        @test simple.se_att_gt[i] == rgt.se_att_rgt[j]
        @test simple.pval_att_gt[i] == rgt.pval_att_rgt[j]
    end
    # A single treated row has leverage 1, so HC2, HC3 and HC4 SEs of ATT(r,t) are NaN
    for hc in ["hc2", "hc3", "hc4"]
        @test all(isnan, quiet_didint(data, cohorts; agg = "rgt", hc = hc).se_att_rgt)
    end
end

@testset "The base period: g - 1 under staggered adoption, every pre-treatment period under common adoption" begin
    # Staggered adoption: long differences are taken from the period before treatment, so a
    # shock in an earlier pre-treatment period of a treated region leaves every estimate unchanged
    data = small_panel(cohorts = STAG_COHORTS, effect = 1.0, noise = 0.3)
    shocked = small_panel(cohorts = STAG_COHORTS, effect = 1.0, noise = 0.3, shock = (region = "s1", year = 2001, size = 5.0))
    for agg in ["rgt", "cohort"]
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        @test quiet_didint(shocked, STAG_COHORTS; agg = agg)[!, suffix] ≈ quiet_didint(data, STAG_COHORTS; agg = agg)[!, suffix]
    end

    # Common adoption: one regression on region and period effects, in which every
    # pre-treatment period is part of the base. Without weights, a shock of 5 in one of the
    # three pre-treatment periods of one of the three treated regions lowers the ATT by 5 / 9.
    # (More tests of common adoption are in test_common_adoption.jl.)
    data = small_panel(cohorts = COMMON_COHORTS, effect = 1.0, noise = 0.3)
    shocked = small_panel(cohorts = COMMON_COHORTS, effect = 1.0, noise = 0.3, shock = (region = "s1", year = 2002, size = 5.0))
    base = quiet_didint(data, COMMON_COHORTS; weighting = "none")
    @test quiet_didint(shocked, COMMON_COHORTS; weighting = "none").agg_att[1] ≈ base.agg_att[1] - 5 / 9
    @test abs(quiet_didint(shocked, COMMON_COHORTS).agg_att[1] - quiet_didint(data, COMMON_COHORTS).agg_att[1]) > 0.1

    # Every agg gives that one regression
    for agg in SECOND_STAGE_AGGS
        @test isequal(quiet_didint(data, COMMON_COHORTS; agg = agg, weighting = "none"), base)
    end

    # A single treatment time is broadcast to every treated region
    treated = sort(collect(keys(COMMON_COHORTS)))
    broadcast = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        didint_table("y", "region", "year", data; treated_regions = treated, treatment_times = 2004,
                      weighting = "none", nperm = 19, seed = 1234)
    end
    @test isequal(broadcast, base)
end

@testset "Jackknife needs at least 2 treated and 2 control regions, overall and per sub-aggregate" begin
    # Cohort 2003 has two treated regions, cohort 2005 one: only cohort 2003 gets a jackknife SE
    cohorts = Dict("s1" => 2003, "s2" => 2003, "s3" => 2005)
    data = small_panel(cohorts = cohorts, n_regions = 6, effect = 1.0, noise = 0.3)
    results = quiet_didint(data, cohorts; agg = "cohort")
    @test !ismissing(results.jknifese_att_cohort[results.treatment_time .== Date(2003)][1])
    @test ismissing(results.jknifese_att_cohort[results.treatment_time .== Date(2005)][1])
    @test !ismissing(results.jknifese_agg_att[1])

    # With a single control region no jackknife SE or p-value is computed at all
    one_control = filter(row -> row.region in ["s1", "s2", "s3", "s4"], data)
    results = quiet_didint(one_control, cohorts; agg = "cohort")
    @test all(ismissing, results.jknifese_att_cohort)
    @test ismissing(results.jknifese_agg_att[1])
    @test ismissing(results.jknifepval_agg_att[1])
end

@testset "Unbalanced panels: a control missing a period is left out of that period only" begin
    # Control s6 has no observations in 2005. Its long differences to 2005 are missing, so the
    # ATTs for 2005 use the other controls (as if s6 were not in the data) and the ATTs for
    # every other period are unaffected.
    data = small_panel(cohorts = STAG_COHORTS, effect = 1.0, noise = 0.3)
    gap = filter(row -> !(row.region == "s6" && row.year == 2005), data)
    with_gap = quiet_didint(gap, STAG_COHORTS; agg = "rgt")
    full = quiet_didint(data, STAG_COHORTS; agg = "rgt")
    without_s6 = quiet_didint(filter(row -> row.region != "s6", data), STAG_COHORTS; agg = "rgt")
    @test with_gap.region == full.region && with_gap.t == full.t
    in_2005 = with_gap.t .== Date(2005)
    @test any(in_2005) && !all(in_2005)
    @test with_gap.att_rgt[in_2005] ≈ without_s6.att_rgt[in_2005] atol = 1e-10
    @test with_gap.att_rgt[.!in_2005] ≈ full.att_rgt[.!in_2005] atol = 1e-10
    @test maximum(abs.(with_gap.att_rgt[in_2005] .- full.att_rgt[in_2005])) > 1e-6

    # Randomization inference needs every region's long difference in every period: it is not
    # performed, and the result says so
    @test all(ismissing, with_gap.ri_pval_att_rgt) && ismissing(with_gap.ri_pval_agg_att[1]) && ismissing(with_gap.nperm[1])
    @test !ismissing(full.ri_pval_agg_att[1])
    result = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        DiDInt.didint("y", "region", "year", gap; treated_regions = ["s1", "s2", "s3", "s4"], treatment_times = [2003, 2003, 2005, 2005],
                      agg = "cohort", nperm = 19, seed = 1234)
    end
    @test ismissing(result.specs.nperm)
    @test occursin("randomization inference was not performed", sprint(show, MIME("text/plain"), result))
end

@testset "Without never-treated regions, not-yet-treated regions are the only controls" begin
    # Every region is eventually treated (2003 or 2005). With notyet = true the regions treated in
    # 2005 are controls for the 2003 cohort in 2003 and 2004; later periods, and the 2005 cohort,
    # have no controls and no ATT. The estimates equal those from the data up to 2004 with the
    # 2005 cohort as never-treated controls.
    data = small_panel(cohorts = STAG_COHORTS, n_regions = 4, effect = 1.0, noise = 0.3)
    notyet = quiet_didint(data, STAG_COHORTS; agg = "rgt", notyet = true)
    @test Set(zip(notyet.region, notyet.t)) == Set((r, Date(y)) for r in ["s1", "s2"] for y in [2003, 2004])

    # The same ATT(r,t)'s from the long differences of the data up to 2004, where s3 and s4 are
    # never treated (didint() itself would treat that as common adoption)
    early_data = filter(row -> row.year <= 2004, data)
    prepared = DataFrame(region_71X9yTx = String.(early_data.region), time_71X9yTx = string.(Date.(early_data.year)),
                         time_dmG5fpM = Date.(early_data.year), outcome_71X9yTx = Float64.(early_data.y))
    dates = Date.(sort(unique(early_data.year)))
    lambda_df, _, _ = DiDInt.first_stage(prepared, "int", String[], "hc1", false)
    diff_df, _ = DiDInt.construct_diff_df(lambda_df, ["s1", "s2"], Date.([2003, 2003]), Dict(d => i for (i, d) in enumerate(dates)),
                                          dates, false, prepared)
    early = DiDInt.build_att_rt(diff_df, "both", "hc1", nothing)
    @test notyet.region == early.region && notyet.t == early.t
    @test notyet.att_rgt ≈ early.att atol = 1e-10
    @test notyet.agg_att[1] ≈ sum(early.n_t .* early.att) / sum(early.n_t) atol = 1e-10
end
