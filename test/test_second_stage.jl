# Tests of the ATT(s,t)-first second stage.
# Uses a small deterministic panel: regions s1..s8 observed 2001-2006 with cell sizes that vary by
# region and period; y = region effect + period effect + treatment effect + within-cell noise.

using Dates

const SECOND_STAGE_AGGS = ["cohort", "simple", "region", "sgt", "time", "calendar"]

function small_panel(; cohorts::Dict{String, Int}, n_regions::Int = 8, years = 2001:2006,
                     effect::Float64 = 0.0, noise::Float64 = 0.0, shock = nothing)
    region_col = String[]; year_col = Int[]; y_col = Float64[]
    for si in 1:n_regions, (k, yr) in enumerate(years)
        s = "s$si"
        g = get(cohorts, s, nothing)
        n_st = 2 + mod(si + 2 * k, 4) + (si == 1 && k >= 4 ? 5 : 0)
        for j in 1:n_st
            y = si + 0.5 * k^2 + noise * sin(37 * si + 11 * k + 3 * j)
            if !isnothing(g) && yr >= g
                y += effect * (1 + 0.5 * (yr - g))
            end
            if !isnothing(shock) && s == shock.region && yr == shock.year
                y += shock.size
            end
            push!(region_col, s); push!(year_col, yr); push!(y_col, y)
        end
    end
    return DataFrame(region = region_col, year = year_col, y = y_col)
end

function quiet_didint(data, cohorts::Dict{String, Int}; kwargs...)
    treated = sort(collect(keys(cohorts)))
    return Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        didint_table("y", "region", "year", data; treated_regions = treated,
                      treatment_times = [cohorts[s] for s in treated], nperm = 19, seed = 1234,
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
            att_st = DiDInt.build_att_st(diff_df, weighting, "hc1", nothing)
            engine = DiDInt.build_engine(long_diffs, DiDInt.att_st_cells(att_st), regions, weighting)
            L, P = DiDInt.assignment_row(regions, labels, policies, Dict(DiDInt.DEFAULT_POLICY => 1))
            for agg in SECOND_STAGE_AGGS
                results = DiDInt.aggregate_att(DiDInt.sub_aggregate_results(att_st, agg, weighting, "hc1"),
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

@testset "Weight of an ATT(s,t) within its sub-aggregate: n_{s,t} under att/both, 1 under diff/none" begin
    # One cohort, two treated regions with different numbers of observations per period
    cohorts = Dict("s1" => 2004, "s2" => 2004)
    data = small_panel(cohorts = cohorts, n_regions = 5, effect = 1.0, noise = 0.3)
    cell_n(s, yr) = count((data.region .== s) .& (data.year .== yr))
    for weighting in ["both", "att", "diff", "none"]
        sgt = quiet_didint(data, cohorts; agg = "sgt", weighting = weighting)
        n_t = [cell_n(sgt.region[i], year(sgt.t[i])) for i in 1:nrow(sgt)]
        @test length(unique(n_t)) > 1
        u = weighting in ["both", "att"] ? Float64.(n_t) : ones(nrow(sgt))
        @test DiDInt.treated_unit_weights(DataFrame(n_t = n_t), weighting) == u

        # Every sub-aggregate is the u-weighted mean of its ATT(s,t)'s
        cohort = quiet_didint(data, cohorts; agg = "cohort", weighting = weighting)
        @test cohort.att_cohort[1] ≈ sum(u .* sgt.att_sgt) / sum(u)
        simple = quiet_didint(data, cohorts; agg = "simple", weighting = weighting)
        for i in 1:nrow(simple)
            in_cell = sgt.t .== simple.time[i]
            @test simple.att_gt[i] ≈ sum(u[in_cell] .* sgt.att_sgt[in_cell]) / sum(u[in_cell])
        end
        by_region = quiet_didint(data, cohorts; agg = "region", weighting = weighting)
        for i in 1:nrow(by_region)
            of_region = sgt.region .== by_region.region[i]
            @test by_region.att_s[i] ≈ sum(u[of_region] .* sgt.att_sgt[of_region]) / sum(u[of_region])
        end
    end
    # The removed argument is rejected
    @test_throws MethodError quiet_didint(data, cohorts; agg = "cohort", treated_weight = "treated")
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

@testset "SE fallbacks: single ATT(s,t) groups and HC2-HC4" begin
    # One treated region per cohort, so every simple cell holds a single ATT(s,t)
    cohorts = Dict("s1" => 2003, "s3" => 2005)
    data = small_panel(cohorts = cohorts, effect = 1.0, noise = 0.3)
    simple = quiet_didint(data, cohorts; agg = "simple")
    sgt = quiet_didint(data, cohorts; agg = "sgt")
    for i in 1:nrow(simple)
        j = findfirst((sgt.gvar .== simple.gvar[i]) .& (sgt.t .== simple.time[i]))
        @test simple.se_att_gt[i] == sgt.se_att_sgt[j]
        @test simple.pval_att_gt[i] == sgt.pval_att_sgt[j]
    end
    # A single treated row has leverage 1, so HC2, HC3 and HC4 SEs of ATT(s,t) are NaN
    for hc in ["hc2", "hc3", "hc4"]
        @test all(isnan, quiet_didint(data, cohorts; agg = "sgt", hc = hc).se_att_sgt)
    end
end

@testset "Common adoption is the one-cohort case of the same estimator" begin
    data = small_panel(cohorts = COMMON_COHORTS, effect = 1.0, noise = 0.3)

    # Every agg runs and reports an aggregate ATT
    for agg in SECOND_STAGE_AGGS
        @test isfinite(quiet_didint(data, COMMON_COHORTS; agg = agg).agg_att[1])
    end

    # A single treatment time is broadcast to every treated region
    treated = sort(collect(keys(COMMON_COHORTS)))
    broadcast = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        didint_table("y", "region", "year", data; treated_regions = treated, treatment_times = 2004,
                      agg = "simple", nperm = 19, seed = 1234)
    end
    @test isequal(broadcast, quiet_didint(data, COMMON_COHORTS; agg = "simple"))

    # The base period is g - 1: a shock in an earlier pre period leaves every estimate unchanged
    shocked = small_panel(cohorts = COMMON_COHORTS, effect = 1.0, noise = 0.3, shock = (region = "s1", year = 2002, size = 5.0))
    for agg in ["sgt", "cohort"]
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        @test quiet_didint(shocked, COMMON_COHORTS; agg = agg)[!, suffix] ≈ quiet_didint(data, COMMON_COHORTS; agg = agg)[!, suffix]
    end

    # A one-cohort panel gives the same ATT(s,t)'s and ATT(g,t)'s as that cohort in a staggered panel
    stag_data = small_panel(cohorts = STAG_COHORTS, effect = 1.0, noise = 0.3)
    one_cohort = Dict("s1" => 2003, "s2" => 2003)
    one_data = filter(r -> r.region ∉ ["s3", "s4"], stag_data)
    for agg in ["sgt", "simple"]
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        full = quiet_didint(stag_data, STAG_COHORTS; agg = agg)
        full = full[full.gvar .== Date(2003), :]
        single = quiet_didint(one_data, one_cohort; agg = agg)
        @test single[!, suffix] ≈ full[!, suffix]
        @test single[!, "se_" * suffix] ≈ full[!, "se_" * suffix]
    end

    # The edge case works with two regions (one treated, one control)
    two = filter(r -> r.region in ["s1", "s5"], data)
    @test all(isfinite, quiet_didint(two, Dict("s1" => 2004); agg = "sgt", edgecase = true).se_att_sgt)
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
    one_control = filter(r -> r.region in ["s1", "s2", "s3", "s4"], data)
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
    gap = filter(r -> !(r.region == "s6" && r.year == 2005), data)
    with_gap = quiet_didint(gap, STAG_COHORTS; agg = "sgt")
    full = quiet_didint(data, STAG_COHORTS; agg = "sgt")
    without_s6 = quiet_didint(filter(r -> r.region != "s6", data), STAG_COHORTS; agg = "sgt")
    @test with_gap.region == full.region && with_gap.t == full.t
    in_2005 = with_gap.t .== Date(2005)
    @test any(in_2005) && !all(in_2005)
    @test with_gap.att_sgt[in_2005] ≈ without_s6.att_sgt[in_2005] atol = 1e-10
    @test with_gap.att_sgt[.!in_2005] ≈ full.att_sgt[.!in_2005] atol = 1e-10
    @test maximum(abs.(with_gap.att_sgt[in_2005] .- full.att_sgt[in_2005])) > 1e-6

    # Randomization inference needs every region's long difference in every period: it is not
    # performed, and the result says so
    @test all(ismissing, with_gap.ri_pval_att_sgt) && ismissing(with_gap.ri_pval_agg_att[1]) && ismissing(with_gap.nperm[1])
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
    notyet = quiet_didint(data, STAG_COHORTS; agg = "sgt", notyet = true)
    @test Set(zip(notyet.region, notyet.t)) == Set((s, Date(y)) for s in ["s1", "s2"] for y in [2003, 2004])
    early = quiet_didint(filter(r -> r.year <= 2004, data), Dict("s1" => 2003, "s2" => 2003); agg = "sgt")
    @test notyet.region == early.region && notyet.t == early.t
    @test notyet.att_sgt ≈ early.att_sgt atol = 1e-10
    @test notyet.agg_att[1] ≈ early.agg_att[1] atol = 1e-10
end
