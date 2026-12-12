# Tests of the batched engine behind randomization inference and the jackknife, of the draws
# and of the RI p-values.
# The panel is test/data/didintpy_panel.csv: 12 regions observed 2001-2008, cohorts 2004 (s01,
# s02), 2006 (s03, s04) and 2007 (s05), seven never-treated regions, covariates x1 and x2.

using Dates
using LinearAlgebra
using Random
using Statistics

# The per-draw loops the engine replaced, kept as a slow reference
include("loop_reference.jl")

const ENGINE_PANEL = rename!(CSV.read(joinpath(@__DIR__, "data", "didintpy_panel.csv"), DataFrame), :state => :region)
const ENGINE_TREATED = ["s01", "s02", "s03", "s04", "s05"]
const ENGINE_TIMES = Date.([2004, 2004, 2006, 2006, 2007])
# Policy A: s01, s02 (2004) and s05 (2007); policy B: s03, s04 (2006)
const ENGINE_POLICIES = Dict("s01" => "A", "s02" => "A", "s03" => "B", "s04" => "B", "s05" => "A")
const ENGINE_AGGS = ["cohort", "simple", "region", "rgt", "time", "calendar"]
const ENGINE_POLICY_AGGS = ["policy", "policy_gt", "policy_cohort", "policy_calendar", "policy_time"]
const ENGINE_POLICY_WEIGHTINGS = ["equal", "treated_obs", "treated_cells", "treated_regions"]

quietly(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

# The first stage of one specification, as didint() computes it (it does not depend on the
# treatment assignment). Integration only applies under ccc = "int" with covariates.
function engine_first_stage(ccc::AbstractString, covariates::Bool)
    data, dates, time_to_index = first_stage_inputs(ENGINE_PANEL)
    lambda_df, vcov_lambda, fit = quietly() do
        DiDInt.first_stage(data, ccc, covariates ? ["x1", "x2"] : String[], "hc1", false)
    end
    return (data = data, dates = dates, time_to_index = time_to_index, lambda_df = lambda_df, vcov_lambda = vcov_lambda,
            integration = (ccc == "int" && covariates) ? fit : nothing)
end

# Policy labels and codes as didint() passes them: the policy aggregations use the policies,
# every other aggregation the single default policy
engine_policy_names(agg) = DiDInt.is_policy_agg(agg) ? ["A", "B"] : [DiDInt.DEFAULT_POLICY]
engine_policy_labels(agg, policies) = DiDInt.is_policy_agg(agg) ? policies : Dict(r => DiDInt.DEFAULT_POLICY for r in keys(policies))

# The regression-based second stage for an assignment (treated region => treatment time and
# policy): rebuilds the long differences and the ATT(r,t) table, then aggregates. This is the
# path didint() uses for its point estimates.
function second_stage(stage, times::Dict, policies::Dict, agg, weighting, upc; policy_weighting = "equal")
    treated = sort(collect(keys(times)))
    labels = engine_policy_labels(agg, policies)
    return quietly() do
        diff_df, ri_diff_df = DiDInt.construct_diff_df(stage.lambda_df, treated, [times[r] for r in treated], stage.time_to_index,
                                                        stage.dates, upc, stage.data)
        att_rt = DiDInt.build_att_rt(diff_df, weighting, "hc1", stage.vcov_lambda; integration = stage.integration, policies = labels)
        results = DiDInt.sub_aggregate_results(att_rt, agg, weighting, "hc1"; pooled = DiDInt.is_policy_agg(agg))
        if DiDInt.is_policy_agg(agg)
            results = DiDInt.policy_att_results(results, att_rt, agg, weighting, "hc1",
                                                (labels = labels, pooled = true, weighting = policy_weighting))
        else
            results = DiDInt.aggregate_att(results, agg, weighting, "hc1")
        end
        (results = results, att_rt = att_rt, diff_df = diff_df, long_diffs = vcat(diff_df, ri_diff_df))
    end
end

# Top-level estimates of a results table: the aggregate ATT or the pooled ATT, and each policy's ATT
top_estimate(results, agg) = DiDInt.is_policy_agg(agg) ? results.att_pool[1] : results.agg_att[1]
policy_estimates(results) = Float64[results.att_p[findfirst(results.policy .== p)] for p in ["A", "B"]]

# The engine at one assignment, with its sub-aggregates in the order of the rows of `results`
function engine_at(engine, results, times::Dict, policies::Dict, agg, weighting, upc; policy_weighting = "equal")
    names = engine_policy_names(agg)
    code = Dict(name => i for (i, name) in enumerate(names))
    L, P = DiDInt.assignment_row(engine.regions, times, engine_policy_labels(agg, policies), code)
    return DiDInt.engine_estimates(engine, results, agg, weighting, upc, reshape(L, 1, :), reshape(P, 1, :);
                                   policy_names = names, policy_weighting = policy_weighting)
end

close_enough(a, b) = isapprox(a, b; atol = 1e-10)

const ENGINE_OBSERVED_TIMES = Dict(zip(ENGINE_TREATED, ENGINE_TIMES))

@testset "The engine reproduces every observed estimate" begin
    # At the observed assignment the engine gives every
    # sub-aggregate, the aggregate ATT, each policy's ATT and the pooled ATT, for every agg,
    # weighting, use_pre_controls and ccc
    for (ccc, covariates) in [("int", false), ("int", true), ("hom", true), ("time", true)]
        stage = engine_first_stage(ccc, covariates)
        for upc in [false, true], weighting in ["both", "att", "diff", "none"]
            cases = vcat([(agg, "equal") for agg in ENGINE_AGGS],
                         [(agg, pw) for agg in ENGINE_POLICY_AGGS for pw in ENGINE_POLICY_WEIGHTINGS])
            for (agg, policy_weighting) in cases
                observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, agg, weighting, upc;
                                        policy_weighting = policy_weighting)
                engine = DiDInt.build_engine(observed.long_diffs, DiDInt.att_rt_cells(observed.att_rt), unique(observed.long_diffs.region),
                                             weighting; integration = stage.integration)
                est = engine_at(engine, observed.results, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, agg, weighting, upc;
                                policy_weighting = policy_weighting)
                suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
                @test all(close_enough.(vec(est.sub), Float64.(observed.results[!, suffix])))
                @test close_enough(est.top[1], top_estimate(observed.results, agg))
                if DiDInt.is_policy_agg(agg)
                    @test all(close_enough.(vec(est.att_p), policy_estimates(observed.results)))
                end
            end
        end
    end
end

@testset "The engine matches a rebuilt ATT(r,t) table and the loop reference on random draws" begin
    # For 20 random assignments, the engine built from the
    # observed assignment gives (a) what the regression-based second stage gives when the
    # ATT(r,t) table is rebuilt for the drawn assignment, and (b) what the per-draw loops it
    # replaced give
    names = ["A", "B"]
    code = Dict("A" => 1, "B" => 2)
    for (ccc, covariates) in [("int", false), ("int", true)]
        stage = engine_first_stage(ccc, covariates)
        for upc in [false, true], weighting in ["both", "att", "diff", "none"]
            observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, "rgt", weighting, upc)
            cells = DiDInt.att_rt_cells(observed.att_rt)
            regions = unique(observed.long_diffs.region)
            engine = DiDInt.build_engine(observed.long_diffs, cells, regions, weighting; integration = stage.integration)
            lookup = DiDInt.long_difference_lookup(observed.long_diffs)
            L_observed, P_observed = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, code)
            L, P, exact = DiDInt.ri_assignment_draws(L_observed, P_observed, 20, Xoshiro(20260501))
            @test !exact && size(L) == (20, length(regions))

            for b in 1:20
                drawn = findall(!=(DiDInt.NEVER_TREATED), L[b, :])
                times = Dict(regions[r] => Date(Dates.UTD(L[b, r])) for r in drawn)
                policies = Dict(regions[r] => names[P[b, r]] for r in drawn)
                for agg in vcat(ENGINE_AGGS, ENGINE_POLICY_AGGS)
                    policy_weighting = agg == "policy_cohort" ? "treated_regions" : (agg == "policy_time" ? "treated_cells" : "treated_obs")
                    suffix = DiDInt.SUB_AGG_SPECS[agg].suffix

                    # (a) the regression path on the ATT(r,t) table rebuilt for this assignment
                    rebuilt = second_stage(stage, times, policies, agg, weighting, upc; policy_weighting = policy_weighting)
                    est = engine_at(engine, rebuilt.results, times, policies, agg, weighting, upc; policy_weighting = policy_weighting)
                    @test all(close_enough.(vec(est.sub), Float64.(rebuilt.results[!, suffix])))
                    @test close_enough(est.top[1], top_estimate(rebuilt.results, agg))
                    if DiDInt.is_policy_agg(agg)
                        @test all(close_enough.(vec(est.att_p), policy_estimates(rebuilt.results)))
                    end

                    # (b) the per-draw loop
                    loop = att_rt_point_estimates(cells, lookup, times, regions, weighting, upc; integration = stage.integration,
                                                  policies = engine_policy_labels(agg, policies))
                    sub = point_sub_aggregates(loop, agg, weighting)
                    @test all(close_enough(est.sub[1, i], sub[DiDInt.result_key(rebuilt.results, i, agg)].att) for i in 1:nrow(rebuilt.results))
                    if DiDInt.is_policy_agg(agg)
                        att_p, pooled = point_policy_aggregates(sub, loop, names, weighting, policy_weighting)
                        @test all(close_enough.(vec(est.att_p), att_p))
                        @test close_enough(est.top[1], pooled)
                    else
                        @test close_enough(est.top[1], point_aggregate(sub, weighting))
                    end
                end
            end
        end
    end
end

@testset "Ranking and unranking arrangements; Floyd sampling" begin
    # Counts (3, 1, 1): 5!/3! = 20 arrangements, numbered in lexicographic order
    counts = [3, 1, 1]
    @test DiDInt.n_arrangements(counts) == 20
    arrangements = [DiDInt.unrank_arrangement(k, counts) for k in 0:19]
    @test arrangements[1] == [1, 1, 1, 2, 3] && arrangements[end] == [3, 2, 1, 1, 1]
    @test issorted(arrangements) && allunique(arrangements)
    @test all(sort(a) == [1, 1, 1, 2, 3] for a in arrangements)
    @test all(DiDInt.rank_arrangement(arrangements[k + 1], counts) == k for k in 0:19)

    # Counts too large for Int64 factorials still round-trip
    big_counts = [30, 10, 6, 4]
    total = DiDInt.n_arrangements(big_counts)
    @test total == factorial(big(50)) ÷ (factorial(big(30)) * factorial(big(10)) * factorial(big(6)) * factorial(big(4)))
    for k in [big(0), total ÷ 3, total - 1]
        arrangement = DiDInt.unrank_arrangement(k, big_counts)
        @test [count(==(j), arrangement) for j in 1:4] == big_counts
        @test DiDInt.rank_arrangement(arrangement, big_counts) == k
    end

    # Floyd: distinct integers in range; drawing all of them returns every integer once
    rng = Xoshiro(7)
    sample = DiDInt.floyd_sample(big(1000), 50, rng)
    @test length(sample) == 50 && allunique(sample) && all(0 .<= sample .< 1000)
    @test sort(DiDInt.floyd_sample(big(12), 12, rng)) == collect(0:11)
    # Each of the 6 pairs from 0:3 is drawn about equally often
    pair_counts = Dict{Vector{BigInt}, Int}()
    for _ in 1:6000
        pair = sort(DiDInt.floyd_sample(big(4), 2, rng))
        pair_counts[pair] = get(pair_counts, pair, 0) + 1
    end
    @test length(pair_counts) == 6 && all(850 .<= values(pair_counts) .<= 1150)
end

@testset "RI draws: exact enumeration and distinct samples of the joint labels" begin
    # Five regions; region 1 treated in period 10 with policy 1, region 2 in
    # period 20 with policy 2: 5!/3! = 20 arrangements, 19 alternatives
    L_observed = [10, 20, 0, 0, 0]
    P_observed = [1, 2, 0, 0, 0]
    joint_counts(L_row, P_row) = sort([(label, count(==(label), collect(zip(L_row, P_row)))) for label in unique(collect(zip(L_row, P_row)))])
    L, P, exact = DiDInt.ri_assignment_draws(L_observed, P_observed, 100, Xoshiro(1))
    @test exact && size(L, 1) == 19
    rows = [(L[b, :], P[b, :]) for b in 1:19]
    @test allunique(rows) && !((L_observed, P_observed) in rows)
    @test all(joint_counts(row...) == joint_counts(L_observed, P_observed) for row in rows)
    # Exactly as many alternatives as nperm are still enumerated; one fewer is sampled
    @test DiDInt.ri_assignment_draws(L_observed, P_observed, 19, Xoshiro(1))[3]
    L, P, exact = DiDInt.ri_assignment_draws(L_observed, P_observed, 18, Xoshiro(1))
    @test !exact && size(L, 1) == 18 && allunique([(L[b, :], P[b, :]) for b in 1:18])

    # A policy never separates from its treatment time: two regions share period 10 but differ in
    # policy, so there are 4!/2! = 12 arrangements rather than 4!/(2! 2!) = 6
    L, P, exact = DiDInt.ri_assignment_draws([10, 10, 0, 0], [1, 2, 0, 0], 100, Xoshiro(1))
    @test exact && size(L, 1) == 11
    @test all(sort(collect(zip(L[b, :], P[b, :]))) == [(0, 0), (0, 0), (10, 1), (10, 2)] for b in 1:11)

    # Sampled draws from the panel's assignment: 12!/(7! 2! 2! 1!) = 23760 arrangements with
    # these policies (s05 has its own cohort), distinct and never the observed one
    regions = sort(unique(ENGINE_PANEL.region))
    L_observed, P_observed = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, Dict("A" => 1, "B" => 2))
    L, P, exact = DiDInt.ri_assignment_draws(L_observed, P_observed, 200, Xoshiro(20260116))
    rows = [(L[b, :], P[b, :]) for b in 1:200]
    @test !exact && allunique(rows) && !((L_observed, P_observed) in rows)
    @test all(joint_counts(row...) == joint_counts(L_observed, P_observed) for row in rows)
    # The same seed gives the same draws
    @test DiDInt.ri_assignment_draws(L_observed, P_observed, 200, Xoshiro(20260116))[1] == L
end

@testset "Kernel-smoothed RI p-value" begin
    # Reference numbers from didintpy's kernel_smoothed_ri_pvalue
    placebos = [-0.21, 0.05, 0.33, -0.12, 0.47, -0.38, 0.09, 0.26, -0.02, 0.15, -0.29, 0.41, -0.07]
    @test std(placebos) ≈ 0.2671 atol = 5e-5
    @test 1.575 * std(placebos) * 13^(-4 / 9) ≈ 0.1346 atol = 5e-5
    @test DiDInt.ri_pvalue_kernel(placebos, 0.44) ≈ 0.1412 atol = 5e-5
    @test DiDInt.ri_pvalue(placebos, 0.44) ≈ 2 / 14
    # The smoothed p-value moves smoothly with T, where the ordinary one jumps
    smoothed = [DiDInt.ri_pvalue_kernel(placebos, T) for T in 0.40:0.02:0.50]
    @test all(isapprox.(smoothed, [0.191, 0.165, 0.141, 0.120, 0.100, 0.083]; atol = 5e-4))
    @test DiDInt.ri_pvalue_kernel(placebos, -0.44) == DiDInt.ri_pvalue_kernel(placebos, 0.44)
    @test DiDInt.ri_pvalue_kernel([placebos; NaN], 0.44) == DiDInt.ri_pvalue_kernel(placebos, 0.44)

    # Fallbacks to the ordinary p-value, ties counted as hits: a single
    # placebo, or placebos without any spread
    @test DiDInt.ri_pvalue_kernel([0.3], 0.3) == (1 + 1) / (1 + 1)
    @test DiDInt.ri_pvalue_kernel([0.3, 0.3, 0.3], 0.1 + 0.2) == (1 + 3) / (3 + 1)
    @test DiDInt.ri_pvalue_kernel([0.3, 0.3, 0.3], 0.5) == (1 + 0) / (3 + 1)
    @test ismissing(DiDInt.ri_pvalue_kernel([NaN], 0.3))
end

@testset "Region-level RI: the engine's statistics match the loop with the same stand-ins" begin
    # On the design without covariates
    stage = engine_first_stage("int", false)
    for upc in [false, true], weighting in ["both", "none"], agg in ["region", "rgt"]
        observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, agg, weighting, upc)
        results = observed.results
        cells = DiDInt.att_rt_cells(observed.att_rt)
        regions = unique(observed.long_diffs.region)
        engine = DiDInt.build_engine(observed.long_diffs, cells, regions, weighting)
        lookup = DiDInt.long_difference_lookup(observed.long_diffs)
        L_observed, P_observed = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, Dict("A" => 1, "B" => 1))
        L, _, _ = DiDInt.ri_assignment_draws(L_observed, P_observed, 30, Xoshiro(99))

        # Stand-ins: one region per draw and treated region, among the regions the draw gives its cohort
        treated = unique(results.region)
        cohorts = [DiDInt.period_code(ENGINE_OBSERVED_TIMES[r]) for r in treated]
        picks = DiDInt.draw_stand_ins(L, trues(size(L)), cohorts, Xoshiro(5))
        @test all(L[b, picks[b, j]] == cohorts[j] for b in 1:30, j in eachindex(treated))
        @test length(unique(picks[:, 1])) > 1

        est = DiDInt.region_level_ri_estimates(engine, results, agg, weighting, upc, L, ENGINE_OBSERVED_TIMES, Xoshiro(5); picks = picks)
        result_keys = [DiDInt.result_key(results, i, agg) for i in 1:nrow(results)]
        for b in 1:30
            drawn = findall(!=(DiDInt.NEVER_TREATED), L[b, :])
            times = Dict(regions[r] => Date(Dates.UTD(L[b, r])) for r in drawn)
            loop = att_rt_point_estimates(cells, lookup, times, regions, weighting, upc)
            stand_ins = Dict{String, Union{String, Nothing}}(r => regions[picks[b, j]] for (j, r) in enumerate(treated))
            stats, aggregate = region_level_ri_draw(loop, result_keys, ENGINE_OBSERVED_TIMES, agg, weighting; picks = stand_ins)
            @test all(close_enough.(est.sub[b, :], stats))
            @test close_enough(est.top[b], aggregate)
        end

        # Drawing the stand-ins inside gives the same result as passing the same draws in
        same_draws = DiDInt.region_level_ri_estimates(engine, results, agg, weighting, upc, L, ENGINE_OBSERVED_TIMES, Xoshiro(5))
        @test isequal(same_draws.sub, est.sub) && isequal(same_draws.top, est.top)
    end
end

@testset "Region-level RI (rgt) uses one stand-in region per treated region in every period" begin
    # s01's rgt statistics in a draw are the ATT(r,t)'s of a single region that the draw treats
    # in 2004, in all of s01's periods (never a mix of the two regions treated in 2004)
    stage = engine_first_stage("int", false)
    observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, "rgt", "both", false)
    results = observed.results
    regions = unique(observed.long_diffs.region)
    engine = DiDInt.build_engine(observed.long_diffs, DiDInt.att_rt_cells(observed.att_rt), regions, "both")
    L_observed, P_observed = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, Dict("A" => 1, "B" => 1))
    L, P, _ = DiDInt.ri_assignment_draws(L_observed, P_observed, 50, Xoshiro(3))
    est = DiDInt.region_level_ri_estimates(engine, results, "rgt", "both", false, L, ENGINE_OBSERVED_TIMES, Xoshiro(11))
    own = DiDInt.engine_estimates(engine, results, "rgt", "both", false, L, P)
    s01_rows = findall(results.region .== "s01")
    g = DiDInt.period_code(Date(2004))
    for b in 1:50
        # each region the draw treats in 2004, with its own ATT(r,t)'s in s01's periods
        candidates = [regions[r] for r in findall(==(g), L[b, :])]
        candidate_stats = map(candidates) do c
            relabelled = copy(results)
            relabelled.region[s01_rows] .= c
            DiDInt.engine_estimates(engine, relabelled, "rgt", "both", false, L[b:b, :], P[b:b, :]).sub[1, s01_rows]
        end
        @test any(stats -> all(close_enough.(est.sub[b, s01_rows], stats)), candidate_stats)
    end
    @test size(own.sub) == size(est.sub)
end

@testset "Batched jackknife equals the delete-one loop" begin
    # For ccc = "int" and "region" the engine's row h is the estimate without
    # region h, as the loop over deletions computed it
    names = ["A", "B"]
    for (ccc, covariates) in [("int", true), ("region", true), ("int", false)], upc in [false, true], weighting in ["both", "none"]
        stage = engine_first_stage(ccc, covariates)
        for agg in vcat(ENGINE_AGGS, ENGINE_POLICY_AGGS)
            observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, agg, weighting, upc; policy_weighting = "treated_obs")
            results = observed.results
            cells = DiDInt.att_rt_cells(observed.att_rt)
            regions = unique(observed.diff_df.region)
            n_regions = length(regions)
            engine = DiDInt.build_engine(observed.diff_df, cells, regions, weighting; integration = stage.integration)
            policy_names = engine_policy_names(agg)
            labels = engine_policy_labels(agg, ENGINE_POLICIES)
            L, P = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, labels, Dict(name => i for (i, name) in enumerate(policy_names)))
            est = DiDInt.engine_estimates(engine, results, agg, weighting, upc, repeat(L', n_regions), repeat(P', n_regions);
                                          active = .!Matrix{Bool}(I, n_regions, n_regions), policy_names = policy_names,
                                          policy_weighting = "treated_obs")

            lookup = DiDInt.long_difference_lookup(observed.diff_df)
            for (h, without) in enumerate(regions)
                times = filter(label -> label.first != without, ENGINE_OBSERVED_TIMES)
                loop = att_rt_point_estimates(cells, lookup, times, filter(!=(without), regions), weighting, upc;
                                              integration = stage.integration, policies = labels)
                sub = point_sub_aggregates(loop, agg, weighting)
                for i in 1:nrow(results)
                    key = DiDInt.result_key(results, i, agg)
                    @test haskey(sub, key) ? close_enough(est.sub[h, i], sub[key].att) : isnan(est.sub[h, i])
                end
                if DiDInt.is_policy_agg(agg)
                    att_p, pooled = point_policy_aggregates(sub, loop, names, weighting, "treated_obs")
                    @test all(close_enough.(est.att_p[h, :], att_p))
                    @test close_enough(est.top[h], pooled)
                else
                    @test close_enough(est.top[h], point_aggregate(sub, weighting))
                end
            end
        end
    end
end

@testset "didint(): exact and sampled RI, kernel smoothing and nperm" begin
    run(data, cohorts; kwargs...) = quietly() do
        treated = sort(collect(keys(cohorts)))
        didint_table("y", "region", "year", data; treated_regions = treated, treatment_times = [cohorts[r] for r in treated],
                      seed = 1234, kwargs...)
    end

    # Six regions, one treated: 5 alternatives, all enumerated. With the default ri_kernel_cutoff
    # (99) the p-value is the kernel formula applied to the estimates obtained by treating each of
    # the other regions instead (through didint() itself). One treatment time is common
    # adoption, where the estimate is the aggregate ATT of the regression on region and period
    # effects; the draws and the p-values are those of the staggered case.
    data = small_panel(cohorts = Dict("s1" => 2004), n_regions = 6, effect = 1.0, noise = 0.6)
    for upc in [false, true]
        exact = run(data, Dict("s1" => 2004); agg = "cohort", nperm = 999, use_pre_controls = upc)
        @test exact.nperm[1] == 5
        placebos = [run(data, Dict("s$i" => 2004); agg = "cohort", nperm = 2, use_pre_controls = upc).agg_att[1] for i in 2:6]
        observed = exact.agg_att[1]
        @test exact.ri_pval_agg_att[1] ≈ DiDInt.ri_pvalue_kernel(placebos, observed) atol = 1e-10
        # Exact RI does not depend on the seed or on asking for more permutations
        other = quietly() do
            didint_table("y", "region", "year", data; treated_regions = ["s1"], treatment_times = [2004], agg = "cohort",
                          nperm = 50, seed = 99, use_pre_controls = upc)
        end
        @test other.ri_pval_agg_att[1] ≈ exact.ri_pval_agg_att[1] atol = 1e-12

        # Smoothing applies when fewer than ri_kernel_cutoff alternatives are used (here 5), and
        # nothing, false and 0 turn it off: then the ordinary p-value
        @test run(data, Dict("s1" => 2004); agg = "cohort", nperm = 999, use_pre_controls = upc,
                  ri_kernel_cutoff = 6).ri_pval_agg_att[1] ≈ DiDInt.ri_pvalue_kernel(placebos, observed) atol = 1e-10
        for off in [5, 0, nothing, false]
            @test run(data, Dict("s1" => 2004); agg = "cohort", nperm = 999, use_pre_controls = upc,
                      ri_kernel_cutoff = off).ri_pval_agg_att[1] ≈ DiDInt.ri_pvalue(placebos, observed) atol = 1e-12
        end
    end
    @test_throws r"ri_kernel_cutoff" run(data, Dict("s1" => 2004); agg = "cohort", ri_kernel_cutoff = -1)
    @test_throws r"ri_kernel_cutoff" run(data, Dict("s1" => 2004); agg = "cohort", ri_kernel_cutoff = true)

    # Fewer permutations than alternatives (a sample of 3 of the 5) are smoothed too, unless
    # smoothing is off: then the p-value is on the grid 1/(nperm + 1)
    grid = [k / 4 for k in 1:4]
    sampled = run(data, Dict("s1" => 2004); agg = "cohort", nperm = 3)
    @test sampled.nperm[1] == 3 && !any(isapprox.(sampled.ri_pval_agg_att[1], grid; atol = 1e-8))
    @test run(data, Dict("s1" => 2004); agg = "cohort", nperm = 3, ri_kernel_cutoff = false).ri_pval_agg_att[1] in grid

    # Ten regions, four treated in one period: 210 arrangements, 209 alternatives, all enumerated
    # under nperm = 999. The estimates under every assignment, by running didint() on each; the
    # first is the observed assignment (s1-s4).
    common = Dict("s1" => 2004, "s2" => 2004, "s3" => 2004, "s4" => 2004)
    data = small_panel(cohorts = common, n_regions = 10, effect = 1.0, noise = 0.6)
    all_regions = ["s$i" for i in 1:10]
    estimates = Float64[]
    for a in 1:7, b in (a + 1):8, c in (b + 1):9, d in (c + 1):10
        cohorts = Dict(all_regions[i] => 2004 for i in (a, b, c, d))
        push!(estimates, run(data, cohorts; agg = "cohort", nperm = 2).agg_att[1])
    end
    @test length(estimates) == 210
    observed, placebos = estimates[1], estimates[2:end]

    # 99 alternatives or more: the ordinary p-value, the rank of |observed| among all 210
    results = run(data, common; agg = "cohort", nperm = 999)
    @test results.nperm[1] == 209
    @test results.agg_att[1] ≈ observed atol = 1e-12
    @test results.ri_pval_agg_att[1] ≈ count(abs.(estimates) .>= abs(observed) * (1 - 1e-8)) / 210 atol = 1e-12
    # With ri_kernel_cutoff = 210 the same 209 alternatives are kernel-smoothed; with 209 they
    # are not (smoothing needs fewer alternatives than the cutoff)
    @test run(data, common; agg = "cohort", nperm = 999, ri_kernel_cutoff = 210).ri_pval_agg_att[1] ≈
          DiDInt.ri_pvalue_kernel(placebos, observed) atol = 1e-10
    @test run(data, common; agg = "cohort", nperm = 999, ri_kernel_cutoff = 209).ri_pval_agg_att[1] ≈
          results.ri_pval_agg_att[1] atol = 1e-12

    # Staggered adoption: eight regions, two treated in each of two periods, 420 arrangements
    # and 419 alternatives, all enumerated. Every level has an RI p-value, on the grid 1/420.
    staggered = Dict("s1" => 2004, "s2" => 2004, "s3" => 2005, "s4" => 2005)
    data = small_panel(cohorts = staggered, n_regions = 8, effect = 1.0, noise = 0.6)
    for agg in ["cohort", "simple", "region", "rgt", "time", "calendar", "policy_cohort"]
        results = run(data, staggered; agg = agg, nperm = 999)
        @test results.nperm[1] == 419
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        top = agg == "policy_cohort" ? results.ri_pval_att_p[1] : results.ri_pval_agg_att[1]
        for p in vcat(top, results[!, "ri_pval_" * suffix])
            @test isapprox(p * 420, round(p * 420); atol = 1e-8) && 1 / 420 <= p <= 1
        end
    end

    # The same seed gives the same results; didint() leaves the global random number stream alone
    Random.seed!(42); before = rand()
    Random.seed!(42)
    first_run = run(data, staggered; agg = "rgt", nperm = 149)
    @test rand() == before
    @test isequal(first_run, run(data, staggered; agg = "rgt", nperm = 149))
    @test !("ri_procedure" in names(first_run))
end

@testset "truejack still refits the first stage" begin
    # Under ccc = "hom" with covariates a deletion changes the
    # other regions' lambdas, so the refit jackknife differs from the fast one; under "int" the
    # argument has no effect
    run(; kwargs...) = quietly() do
        didint_table("y", "region", "year", ENGINE_PANEL; treated_regions = ENGINE_TREATED, treatment_times = [2004, 2004, 2006, 2006, 2007],
                      covariates = ["x1", "x2"], nperm = 9, seed = 1234, kwargs...)
    end
    for agg in ["cohort", "region", "policy_cohort"]
        top = agg == "policy_cohort" ? "jknifese_att_p" : "jknifese_agg_att"
        fast = run(ccc = "hom", agg = agg, truejack = false)
        refit = run(ccc = "hom", agg = agg, truejack = true)
        @test isfinite(refit[1, top]) && isfinite(fast[1, top])
        @test abs(refit[1, top] - fast[1, top]) > 1e-6
        @test isequal(run(ccc = "int", agg = agg, truejack = true)[!, top], run(ccc = "int", agg = agg, truejack = false)[!, top])
    end
end

@testset "Randomization inference with more permutations than one batch" begin
    # 620 permutations are evaluated in two batches: the p-values equal those from evaluating
    # the same 620 draws in a single engine call
    @test DiDInt.RI_BATCH_SIZE < 620
    stage = engine_first_stage("int", false)
    default_policies = Dict(r => DiDInt.DEFAULT_POLICY for r in ENGINE_TREATED)
    for agg in ["cohort", "simple"]
        observed = second_stage(stage, ENGINE_OBSERVED_TIMES, ENGINE_POLICIES, agg, "both", false)
        regions = unique(observed.long_diffs.region)
        engine = DiDInt.build_engine(observed.long_diffs, DiDInt.att_rt_cells(observed.att_rt), regions, "both")
        L_observed, P_observed = DiDInt.assignment_row(regions, ENGINE_OBSERVED_TIMES, default_policies, Dict(DiDInt.DEFAULT_POLICY => 1))
        L, P, _ = DiDInt.ri_assignment_draws(L_observed, P_observed, 620, Xoshiro(77))
        est = DiDInt.engine_estimates(engine, observed.results, agg, "both", false, L, P)

        result = quietly() do
            didint_table("y", "region", "year", ENGINE_PANEL; treated_regions = ENGINE_TREATED, treatment_times = [2004, 2004, 2006, 2006, 2007],
                         agg = agg, nperm = 620, seed = 77)
        end
        suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
        @test result.nperm[1] == 620
        @test result.ri_pval_agg_att[1] ≈ DiDInt.ri_pvalue(est.top, observed.results.agg_att[1])
        @test result[!, "ri_pval_" * suffix] ≈ [DiDInt.ri_pvalue(est.sub[:, i], observed.results[i, suffix]) for i in 1:nrow(observed.results)]
    end
end

@testset "truejack equals deleting each region from the data" begin
    # Under ccc = "hom" a deletion changes the other regions' estimates, so the jackknife
    # re-estimates the first stage: its estimates are those from the data without the region
    cohorts = Dict(zip(ENGINE_TREATED, [2004, 2004, 2006, 2006, 2007]))
    run(data, treated; kwargs...) = quietly() do
        didint_table("y", "region", "year", data; treated_regions = treated, treatment_times = [cohorts[r] for r in treated],
                     covariates = ["x1", "x2"], ccc = "hom", agg = "cohort", nperm = 2, seed = 1234, kwargs...)
    end
    full = run(ENGINE_PANEL, ENGINE_TREATED; truejack = true)
    regions = unique(ENGINE_PANEL.region)
    deleted = [run(filter(row -> row.region != r, ENGINE_PANEL), filter(!=(r), ENGINE_TREATED)).agg_att[1] for r in regions]
    n = length(regions)
    # CV3J: centered at the mean of the delete-one estimates
    @test full.jknifese_agg_att[1] ≈ sqrt((n - 1) / n * sum((deleted .- mean(deleted)) .^ 2)) rtol = 1e-10
    @test abs(full.jknifese_agg_att[1] - run(ENGINE_PANEL, ENGINE_TREATED; truejack = false).jknifese_agg_att[1]) > 1e-8
end
