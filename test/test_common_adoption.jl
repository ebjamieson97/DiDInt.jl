# Tests of the second stage under common adoption: one regression of the first-stage estimates
# on region effects, period effects and the treatment indicator (the UN-DID paper, Section 5.1).
# The reference is a brute-force implementation: a first stage from one dense regression per
# ccc, second-stage outcomes from the written-out formulas, and the second stage as a dense
# weighted regression on dummy variables.
# The panel is test/data/didintpy_panel.csv (12 regions observed 2001-2008, covariates x1 and
# x2), with regions s01 to s04 treated in 2005 here.

using Dates
using LinearAlgebra
using Random
using Statistics

const COMMON_PANEL = rename!(CSV.read(joinpath(@__DIR__, "data", "didintpy_panel.csv"), DataFrame), :state => :region)
const COMMON_TREATED = ["s01", "s02", "s03", "s04"]
const COMMON_YEAR = 2005
const COMMON_COVARIATES = ["x1", "x2"]
# Policy A: s01 and s02; policy B: s03 and s04
const COMMON_POLICIES = ["A", "A", "B", "B"]
const COMMON_AGGS = ["cohort", "simple", "region", "rgt", "time", "calendar"]

silently(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

function common_didint(data = COMMON_PANEL; treated = COMMON_TREATED, year = COMMON_YEAR, kwargs...)
    return silently() do
        DiDInt.didint("y", "region", "year", data; treated_regions = treated, treatment_times = year,
                      seed = 1234, nperm = 199, kwargs...)
    end
end

# ── Brute-force reference ─────────────────────────────────────────────────────────────

# First stage from one dense regression of y on cell dummies and the covariate terms of the
# ccc. Returns one row per cell: region, year, lambda, gamma (the cell's slopes), xbar, n.
# Under "int" the regression is run cell by cell instead, so that a covariate that does not
# vary within a cell can be left out of that cell's regression (slope zero), as didint() does.
function reference_first_stage(data, ccc, covariates)
    cells = unique(data[:, [:region, :year]])
    sort!(cells, [:region, :year])
    cell_of = Dict((cells.region[i], cells.year[i]) => i for i in 1:nrow(cells))
    row_cell = [cell_of[(row.region, row.year)] for row in eachrow(data)]
    dummies = [Float64(row_cell[i] == k) for i in 1:nrow(data), k in 1:nrow(cells)]
    X = isempty(covariates) ? zeros(nrow(data), 0) : Matrix{Float64}(data[:, covariates])
    cells.xbar = [vec(mean(X[row_cell .== k, :], dims = 1)) for k in 1:nrow(cells)]
    cells.n = [count(==(k), row_cell) for k in 1:nrow(cells)]
    if ccc == "int"
        cells.lambda = zeros(nrow(cells))
        cells.gamma = [zeros(size(X, 2)) for _ in 1:nrow(cells)]
        for k in 1:nrow(cells)
            rows = row_cell .== k
            kept = [c for c in axes(X, 2) if length(unique(X[rows, c])) > 1]
            fit = hcat(ones(count(rows)), X[rows, kept]) \ Vector{Float64}(data.y[rows])
            cells.lambda[k] = fit[1]
            cells.gamma[k][kept] = fit[2:end]
        end
        return cells
    end

    # Blocks that share slopes: (block of each observation) for each additive part of the slopes
    regions, years = sort(unique(data.region)), sort(unique(data.year))
    region_block = [findfirst(==(r), regions) for r in data.region]
    year_block = [findfirst(==(y), years) for y in data.year]
    parts = ccc == "hom" ? [ones(Int, nrow(data))] : ccc == "region" ? [region_block] : ccc == "time" ? [year_block] :
            [region_block, year_block]
    slope_columns = [X[:, c] .* (blocks .== b) for blocks in parts for b in 1:maximum(blocks) for c in axes(X, 2)]
    design = isempty(slope_columns) ? dummies : hcat(dummies, slope_columns...)
    coefficients = design \ Vector{Float64}(data.y)

    p = size(X, 2)
    slope_of(part, block) = coefficients[nrow(cells) + sum(maximum.(parts[1:part-1]); init = 0) * p + (block - 1) * p .+ (1:p)]
    cells.lambda = coefficients[1:nrow(cells)]
    cells.gamma = [sum(slope_of(part, parts[part][findfirst(==(k), row_cell)]) for part in eachindex(parts)) for k in 1:nrow(cells)]
    return cells
end

# Second-stage outcome of every cell. Under "int" the fitted outcome at covariate means of the
# treated regions' post-treatment cells (their own, by period, or pooled); otherwise lambda.
function reference_outcomes(cells, treated, year, ccc; weighted)
    ccc == "int" || return copy(cells.lambda)
    weight(rows) = weighted ? Float64.(rows.n) : ones(nrow(rows))
    average(rows) = sum(weight(rows) .* rows.xbar) / sum(weight(rows))
    treated_post = cells[in.(cells.region, Ref(treated)) .& (cells.year .>= year), :]
    return map(eachrow(cells)) do cell
        x = cell.region in treated && cell.year >= year ? cell.xbar :
            cell.region in treated ? average(treated_post[treated_post.region .== cell.region, :]) :
            cell.year >= year ? average(treated_post[treated_post.year .== cell.year, :]) : average(treated_post)
        cell.lambda + dot(cell.gamma, x)
    end
end

# The second stage as a dense weighted regression on region dummies, period dummies and D
function reference_second_stage(cells, treated, year, ccc; weighted, hc = "hc1")
    regions, years = unique(cells.region), sort(unique(cells.year))
    D = Float64.(in.(cells.region, Ref(treated)) .& (cells.year .>= year))
    X = hcat([Float64(label == r) for label in cells.region, r in regions], [Float64(t == u) for t in cells.year, u in years[2:end]], D)
    v = reference_outcomes(cells, treated, year, ccc; weighted = weighted)
    return weighted ? DiDInt.final_regression_results(X, v; W = Float64.(cells.n), hc = hc) :
                      DiDInt.final_regression_results(X, v; hc = hc)
end

reference_att(cells, treated, year, ccc; weighted) = reference_second_stage(cells, treated, year, ccc; weighted = weighted)["beta_hat"]

# CV3J standard error from delete-one estimates
cv3j(estimates) = sqrt((length(estimates) - 1) / length(estimates) * sum((estimates .- mean(estimates)) .^ 2))

# ── The estimates ─────────────────────────────────────────────────────────────────────

@testset "The ATT, its HC standard error and p-value match a dense regression" begin
    for (ccc, covariates) in [("int", String[]), ("int", COMMON_COVARIATES), ("hom", COMMON_COVARIATES),
                              ("region", COMMON_COVARIATES), ("time", COMMON_COVARIATES), ("add", COMMON_COVARIATES)]
        cells = reference_first_stage(COMMON_PANEL, ccc, covariates)
        for weighting in ["both", "att", "diff", "none"], hc in ["hc0", "hc1", "hc2", "hc3", "hc4"]
            (hc == "hc1" || weighting in ["both", "none"]) || continue
            expected = reference_second_stage(cells, COMMON_TREATED, COMMON_YEAR, ccc; weighted = weighting != "none", hc = hc)
            result = common_didint(covariates = covariates, ccc = ccc, weighting = weighting, hc = hc, nperm = 2)
            @test result.agg.att[1] ≈ expected["beta_hat"] rtol = 1e-9
            @test result.agg.se[1] ≈ expected["beta_hat_se"] rtol = 1e-8
            @test result.agg.pval[1] ≈ expected["pval_att"] rtol = 1e-7 atol = 1e-12
        end
    end

    # Every weighting other than "none" gives the regression weighted by the cells' observations
    weighted = [common_didint(covariates = COMMON_COVARIATES, weighting = w, nperm = 2).agg.att[1] for w in ["both", "att", "diff"]]
    @test weighted[1] == weighted[2] == weighted[3]
    @test weighted[1] != common_didint(covariates = COMMON_COVARIATES, weighting = "none", nperm = 2).agg.att[1]
end

@testset "An unbalanced panel matches the dense regression" begin
    # Regions that miss periods, before and after treatment, among the treated and the controls
    missing_cells = [("s01", 2002), ("s02", 2007), ("s03", 2005), ("s06", 2001), ("s06", 2008), ("s09", 2005), ("s11", 2003)]
    data = filter(row -> !((row.region, row.year) in missing_cells), COMMON_PANEL)
    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("hom", COMMON_COVARIATES), ("int", String[])], weighting in ["both", "none"]
        cells = reference_first_stage(data, ccc, covariates)
        expected = reference_second_stage(cells, COMMON_TREATED, COMMON_YEAR, ccc; weighted = weighting != "none")
        result = common_didint(data; covariates = covariates, ccc = ccc, weighting = weighting, nperm = 2)
        @test result.agg.att[1] ≈ expected["beta_hat"] rtol = 1e-9
        @test result.agg.se[1] ≈ expected["beta_hat_se"] rtol = 1e-8
    end
end

@testset "Without covariates the weighted ATT is that of the pooled regression on the observations" begin
    # With the cells weighted by their numbers of observations, the regression on the
    # first-stage estimates is algebraically the regression of the individual observations on
    # region effects, period effects and the treatment indicator (the UN-DID paper, Section
    # 5.1), whether or not every region is observed in every period
    missing_cells = [("s01", 2002), ("s02", 2007), ("s06", 2001), ("s09", 2005)]
    for data in (COMMON_PANEL, filter(row -> !((row.region, row.year) in missing_cells), COMMON_PANEL))
        regions, years = unique(data.region), sort(unique(data.year))
        D = Float64.(in.(data.region, Ref(COMMON_TREATED)) .& (data.year .>= COMMON_YEAR))
        X = hcat([Float64(label == r) for label in data.region, r in regions], [Float64(t == u) for t in data.year, u in years[2:end]], D)
        pooled = (X \ Float64.(data.y))[end]
        for weighting in ["both", "att", "diff"]
            @test common_didint(data; weighting = weighting, nperm = 2).agg.att[1] ≈ pooled rtol = 1e-9
        end
        @test !isapprox(common_didint(data; weighting = "none", nperm = 2).agg.att[1], pooled; rtol = 1e-6)
    end
end

@testset "Without weights the ATT is the mean of the ATT(r,t)'s based on the pre-treatment average" begin
    # ATT(r,t) with every fitted outcome evaluated at xbar_{r,t} and the average of the
    # pre-treatment periods as the base, for treated region r and period t
    function att_rt(cells, r, t, controls, year; region_weight = r -> 1.0, period_weight = y -> 1.0)
        x = only(cells.xbar[(cells.region .== r) .& (cells.year .== t)])
        mu(j, y) = (cell = only(eachrow(cells[(cells.region .== j) .& (cells.year .== y), :])); cell.lambda + dot(cell.gamma, x))
        pre = filter(<(year), sort(unique(cells.year)))
        base(j) = sum(period_weight(q) * mu(j, q) for q in pre) / sum(period_weight.(pre))
        change(j) = mu(j, t) - base(j)
        return change(r) - sum(region_weight(c) * change(c) for c in controls) / sum(region_weight.(controls))
    end

    controls = setdiff(unique(COMMON_PANEL.region), COMMON_TREATED)
    post = filter(>=(COMMON_YEAR), sort(unique(COMMON_PANEL.year)))
    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("int", String[]), ("time", COMMON_COVARIATES)]
        cells = reference_first_stage(COMMON_PANEL, ccc, covariates)
        expected = mean(att_rt(cells, r, t, controls, COMMON_YEAR) for r in COMMON_TREATED, t in post)
        @test common_didint(covariates = covariates, ccc = ccc, weighting = "none", nperm = 2).agg.att[1] ≈ expected rtol = 1e-9
    end

    # With one pre-treatment period that base is the period before treatment, the base of the
    # staggered case
    one_pre = filter(row -> row.year >= COMMON_YEAR - 1, COMMON_PANEL)
    cells = reference_first_stage(one_pre, "int", COMMON_COVARIATES)
    expected = mean(att_rt(cells, r, t, controls, COMMON_YEAR) for r in COMMON_TREATED, t in post)
    @test common_didint(one_pre; covariates = COMMON_COVARIATES, weighting = "none", nperm = 2).agg.att[1] ≈ expected rtol = 1e-9

    # Weights that are a region factor times a period factor: the weighted regression is the
    # weighted mean of ATT(r,t)'s whose bases and control means carry the same weights
    rng = Xoshiro(20261207)
    region_factor = Dict("r$j" => [1, 2, 3, 2, 1, 3][j] for j in 1:6)
    period_factor = Dict(2001 => 2, 2002 => 4, 2003 => 3, 2004 => 2, 2005 => 5)
    rows = [(region = r, year = y, x1 = randn(rng) + 0.3 * a, y_base = randn(rng)) for (r, a) in region_factor for (y, b) in period_factor for _ in 1:(3 * a * b)]
    data = DataFrame(rows)
    data.y = data.y_base .+ (0.2 .+ 0.1 .* (data.year .- 2000)) .* data.x1 .+ 0.5 .* (in.(data.region, Ref(["r1", "r2"])) .& (data.year .>= 2004))
    treated, controls = ["r1", "r2"], ["r3", "r4", "r5", "r6"]
    cells = reference_first_stage(data, "int", ["x1"])
    weights = [region_factor[r] * period_factor[t] for r in treated, t in [2004, 2005]]
    atts = [att_rt(cells, r, t, controls, 2004; region_weight = c -> region_factor[c], period_weight = q -> period_factor[q])
            for r in treated, t in [2004, 2005]]
    result = common_didint(data; treated = treated, year = 2004, covariates = ["x1"], weighting = "both", nperm = 2)
    @test result.agg.att[1] ≈ sum(weights .* atts) / sum(weights) rtol = 1e-9
end

@testset "The agg argument is ignored except for the policy aggregations" begin
    reference = DataFrame(common_didint(covariates = COMMON_COVARIATES, agg = "cohort"))
    @test names(reference) == ["agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att", "jknifepval_agg_att", "ri_pval_agg_att",
                               "nperm", "adoption", "period", "start_date", "end_date"]
    @test reference.adoption == ["common"]
    @test nrow(reference) == 1
    for agg in COMMON_AGGS
        @test isequal(DataFrame(common_didint(covariates = COMMON_COVARIATES, agg = agg)), reference)
    end
    # notyet has nothing to add: no region is treated later
    @test isequal(DataFrame(common_didint(covariates = COMMON_COVARIATES, notyet = true)), reference)

    # Policies are ignored by the other aggregations
    @test isequal(DataFrame(common_didint(covariates = COMMON_COVARIATES, treated_policies = COMMON_POLICIES)), reference)

    # A single treated region is common adoption too
    single = common_didint(treated = ["s02"], covariates = COMMON_COVARIATES)
    cells = reference_first_stage(COMMON_PANEL, "int", COMMON_COVARIATES)
    @test single.agg.att[1] ≈ reference_att(cells, ["s02"], COMMON_YEAR, "int"; weighted = true) rtol = 1e-9
    @test single.specs.adoption == "common"

    # Treatment times given per region, or through gvar, are common adoption when they are equal
    per_region = silently() do
        DiDInt.didint("y", "region", "year", COMMON_PANEL; treated_regions = COMMON_TREATED, treatment_times = fill(COMMON_YEAR, 4),
                      covariates = COMMON_COVARIATES, seed = 1234, nperm = 199)
    end
    @test isequal(DataFrame(per_region), reference)
    with_gvar = transform(COMMON_PANEL, :region => ByRow(r -> r in COMMON_TREATED ? COMMON_YEAR : 0) => :g)
    from_gvar = silently() do
        DiDInt.didint("y", "region", "year", with_gvar; gvar = "g", covariates = COMMON_COVARIATES, seed = 1234, nperm = 199)
    end
    @test isequal(DataFrame(from_gvar), reference)

    # Two treatment times are staggered adoption, with sub-aggregates as before
    staggered = silently() do
        DiDInt.didint("y", "region", "year", COMMON_PANEL; treated_regions = COMMON_TREATED, treatment_times = [2005, 2005, 2006, 2006],
                      covariates = COMMON_COVARIATES, seed = 1234, nperm = 199)
    end
    @test staggered.specs.adoption == "staggered"
    @test nrow(staggered.sub) == 2
end

@testset "The result object under common adoption" begin
    result = common_didint(covariates = COMMON_COVARIATES)
    @test result.specs.adoption == "common"
    @test result.specs.agg == "none"
    @test result.specs.notyet == false
    @test result.agg.estimate == ["Aggregate ATT"]
    @test nrow(result.sub) == 0
    @test names(result.sub) == ["att", "se", "pval", "jknife_se", "jknife_pval", "ri_pval", "weight"]
    @test isempty(result.att_rt)
    @test coef(result) == [result.agg.att[1]]
    @test stderror(result) == [result.agg.se[1]]
    @test stderror(result; type = :jackknife) == [result.agg.jknife_se[1]]
    @test coefnames(result) == ["Aggregate ATT"]
    @test isempty(coef(result; level = :sub))
    @test isempty(coefnames(result; level = :sub))
    @test all(isfinite, Vector{Float64}(result.agg[1, 2:end]))

    summary = sprint(show, MIME("text/plain"), result)
    @test occursin("Adoption:         common", summary)
    @test !occursin("Aggregation:", summary)
    @test !occursin("Sub-aggregate", summary)
    @test occursin("common adoption", sprint(show, result))

    # The wrappers receive the one-row table
    table = silently() do
        DiDInt.didint("y", "region", "year", COMMON_PANEL; treated_regions = COMMON_TREATED, treatment_times = COMMON_YEAR,
                      covariates = COMMON_COVARIATES, seed = 1234, nperm = 199, wrapper = "stata")
    end
    @test table isa DataFrame
    @test isequal(table, DataFrame(result))
end

# ── Jackknife ─────────────────────────────────────────────────────────────────────────

@testset "The jackknife deletes one region at a time" begin
    regions = sort(unique(COMMON_PANEL.region))
    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("region", COMMON_COVARIATES), ("hom", COMMON_COVARIATES)], weighting in ["both", "none"]
        cells = reference_first_stage(COMMON_PANEL, ccc, covariates)
        delete_one = [reference_att(cells[cells.region .!= h, :], filter(!=(h), COMMON_TREATED), COMMON_YEAR, ccc; weighted = weighting != "none")
                      for h in regions]
        result = common_didint(covariates = covariates, ccc = ccc, weighting = weighting, nperm = 2)
        @test result.agg.jknife_se[1] ≈ cv3j(delete_one) rtol = 1e-8
    end

    # truejack re-estimates the first stage without the deleted region
    for ccc in ["hom", "time"]
        delete_one = map(regions) do h
            cells = reference_first_stage(COMMON_PANEL[COMMON_PANEL.region .!= h, :], ccc, COMMON_COVARIATES)
            reference_att(cells, filter(!=(h), COMMON_TREATED), COMMON_YEAR, ccc; weighted = true)
        end
        result = common_didint(covariates = COMMON_COVARIATES, ccc = ccc, truejack = true, nperm = 2)
        @test result.agg.jknife_se[1] ≈ cv3j(delete_one) rtol = 1e-8
        @test result.agg.jknife_se[1] != common_didint(covariates = COMMON_COVARIATES, ccc = ccc, nperm = 2).agg.jknife_se[1]
        @test result.agg.att[1] == common_didint(covariates = COMMON_COVARIATES, ccc = ccc, nperm = 2).agg.att[1]
    end

    # Fewer than two treated or two control regions: no jackknife, with a warning
    few_treated = @test_logs (:warn, r"Need at least 2 treated regions and 2 control regions") match_mode = :any DiDInt.didint(
        "y", "region", "year", COMMON_PANEL; treated_regions = "s01", treatment_times = COMMON_YEAR, seed = 1, nperm = 399)
    @test ismissing(few_treated.agg.jknife_se[1]) && ismissing(few_treated.agg.jknife_pval[1])
    one_control = filter(row -> row.region in vcat(COMMON_TREATED, "s05"), COMMON_PANEL)
    @test ismissing(common_didint(one_control; nperm = 2).agg.jknife_se[1])
end

# ── Randomization inference ───────────────────────────────────────────────────────────

@testset "Randomization inference re-estimates the regression for every assignment" begin
    regions = sort(unique(COMMON_PANEL.region))
    code = Int.(in.(regions, Ref(COMMON_TREATED)))
    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("hom", COMMON_COVARIATES)], weighting in ["both", "none"]
        cells = reference_first_stage(COMMON_PANEL, ccc, covariates)
        L, _, _ = DiDInt.ri_assignment_draws(code, code, 199, Xoshiro(1234))
        placebos = [reference_att(cells, regions[L[b, :] .== 1], COMMON_YEAR, ccc; weighted = weighting != "none") for b in axes(L, 1)]
        result = common_didint(covariates = covariates, ccc = ccc, weighting = weighting)
        @test result.agg.ri_pval[1] ≈ DiDInt.ri_pvalue(placebos, result.agg.att[1])
        @test result.specs.nperm == 199
    end

    # All 494 alternative assignments of four treated regions among twelve are enumerated
    exact = common_didint(covariates = COMMON_COVARIATES, nperm = 999)
    @test exact.specs.nperm == binomial(12, 4) - 1
    @test isequal(DataFrame(exact), DataFrame(common_didint(covariates = COMMON_COVARIATES, nperm = 999, seed = 99)))

    # Few permutations: the kernel-smoothed p-value
    cells = reference_first_stage(COMMON_PANEL, "int", COMMON_COVARIATES)
    L, _, _ = DiDInt.ri_assignment_draws(code, code, 50, Xoshiro(1234))
    placebos = [reference_att(cells, regions[L[b, :] .== 1], COMMON_YEAR, "int"; weighted = true) for b in axes(L, 1)]
    smoothed = common_didint(covariates = COMMON_COVARIATES, nperm = 50)
    @test smoothed.agg.ri_pval[1] ≈ DiDInt.ri_pvalue_kernel(placebos, smoothed.agg.att[1])
    @test common_didint(covariates = COMMON_COVARIATES, nperm = 50, ri_kernel_cutoff = 0).agg.ri_pval[1] ≈
          DiDInt.ri_pvalue(placebos, smoothed.agg.att[1])

    # A region without data before the treatment time could not be treated: no randomization inference
    no_pre = filter(row -> !(row.region == "s07" && row.year < COMMON_YEAR), COMMON_PANEL)
    result = @test_logs (:warn, r"Randomization inference cannot be performed") match_mode = :any DiDInt.didint(
        "y", "region", "year", no_pre; treated_regions = COMMON_TREATED, treatment_times = COMMON_YEAR, seed = 1, nperm = 399)
    @test ismissing(result.agg.ri_pval[1])
    @test ismissing(result.specs.nperm)
    @test isfinite(result.agg.att[1]) && isfinite(result.agg.jknife_se[1])
end

# ── Policies ──────────────────────────────────────────────────────────────────────────

@testset "Policy aggregations: one regression per policy" begin
    regions = sort(unique(COMMON_PANEL.region))
    policy_of = Dict(zip(COMMON_TREATED, COMMON_POLICIES))
    treated_of(p) = [r for r in COMMON_TREATED if policy_of[r] == p]
    # The cells of a policy's regression: its treated regions and the controls
    policy_cells(cells, p) = cells[.!in.(cells.region, Ref(setdiff(COMMON_TREATED, treated_of(p)))), :]

    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("hom", COMMON_COVARIATES)], weighting in ["both", "none"]
        cells = reference_first_stage(COMMON_PANEL, ccc, covariates)
        weighted = weighting != "none"
        expected = Dict(p => reference_second_stage(policy_cells(cells, p), treated_of(p), COMMON_YEAR, ccc; weighted = weighted) for p in ["A", "B"])
        result = common_didint(covariates = covariates, ccc = ccc, weighting = weighting, agg = "policy", treated_policies = COMMON_POLICIES)
        @test result.specs.agg == "policy" && result.specs.adoption == "common"
        @test result.agg.estimate == ["Policy A", "Policy B"]
        @test isempty(result.att_rt)
        for (i, p) in enumerate(["A", "B"])
            @test result.agg.att[i] ≈ expected[p]["beta_hat"] rtol = 1e-9
            @test result.agg.se[i] ≈ expected[p]["beta_hat_se"] rtol = 1e-8
            @test result.agg.pval[i] ≈ expected[p]["pval_att"] rtol = 1e-7 atol = 1e-12

            # Jackknife: every region is deleted in turn; deleting a treated region of the other
            # policy leaves the estimate unchanged
            delete_one = [reference_att(policy_cells(cells, p)[policy_cells(cells, p).region .!= h, :], filter(!=(h), treated_of(p)),
                                        COMMON_YEAR, ccc; weighted = weighted) for h in regions]
            @test result.agg.jknife_se[i] ≈ cv3j(delete_one) rtol = 1e-8
        end
    end

    # Every policy aggregation gives the layout of agg = "policy"
    by_policy = DataFrame(common_didint(covariates = COMMON_COVARIATES, agg = "policy", treated_policies = COMMON_POLICIES))
    @test by_policy.policy == ["A", "B"]
    @test "att_p" in names(by_policy) && !("agg_att" in names(by_policy))
    for agg in ["policy_gt", "policy_cohort", "policy_calendar", "policy_time"]
        @test isequal(DataFrame(common_didint(covariates = COMMON_COVARIATES, agg = agg, treated_policies = COMMON_POLICIES)), by_policy)
    end

    # The pooled ATT is the weighted mean of the policies' ATTs
    cells = reference_first_stage(COMMON_PANEL, "int", COMMON_COVARIATES)
    treated_post(p) = cells[in.(cells.region, Ref(treated_of(p))) .& (cells.year .>= COMMON_YEAR), :]
    omegas = Dict("equal" => p -> 1.0, "treated_obs" => p -> sum(treated_post(p).n), "treated_cells" => p -> nrow(treated_post(p)),
                  "treated_regions" => p -> length(treated_of(p)))
    for (policy_weighting, omega) in omegas
        result = common_didint(covariates = COMMON_COVARIATES, agg = "policy", treated_policies = COMMON_POLICIES,
                               combine_policies = true, policy_weighting = policy_weighting)
        @test result.agg.estimate == ["Pooled ATT", "Policy A", "Policy B"]
        w = [omega("A"), omega("B")]
        @test result.agg.att[1] ≈ sum(w .* result.agg.att[2:3]) / sum(w) rtol = 1e-10
        @test result.agg.policy_weight[2:3] ≈ w ./ sum(w)
        @test all(isfinite, result.agg.jknife_se) && all(isfinite, result.agg.ri_pval)
    end

    # Randomization inference moves a region's policy with its treatment
    code = [get(Dict("A" => 1, "B" => 2), get(policy_of, r, ""), 0) for r in regions]
    _, P, _ = DiDInt.ri_assignment_draws(Int.(code .> 0), code, 199, Xoshiro(1234))
    placebo(b, p) = reference_att(cells[.!in.(cells.region, Ref(regions[(P[b, :] .!= p) .& (P[b, :] .> 0)])), :], regions[P[b, :] .== p],
                                  COMMON_YEAR, "int"; weighted = true)
    result = common_didint(covariates = COMMON_COVARIATES, agg = "policy", treated_policies = COMMON_POLICIES, combine_policies = true)
    for p in 1:2
        @test result.agg.ri_pval[p + 1] ≈ DiDInt.ri_pvalue([placebo(b, p) for b in axes(P, 1)], result.agg.att[p + 1])
    end
    pooled = [(placebo(b, 1) + placebo(b, 2)) / 2 for b in axes(P, 1)]
    @test result.agg.ri_pval[1] ≈ DiDInt.ri_pvalue(pooled, result.agg.att[1])

    # A policy with a single treated region has no jackknife standard error; the pooled ATT does
    lone = common_didint(covariates = COMMON_COVARIATES, agg = "policy", treated_policies = ["A", "A", "A", "B"], combine_policies = true)
    @test lone.agg.estimate == ["Pooled ATT", "Policy A", "Policy B"]
    @test isfinite(lone.agg.jknife_se[2]) && ismissing(lone.agg.jknife_se[3]) && isfinite(lone.agg.jknife_se[1])
end

# ── Edge case and warnings ────────────────────────────────────────────────────────────

@testset "Two regions and two periods: the edge-case standard error" begin
    # One treated region, one control, one period before treatment and one after: the regression
    # fits its four cells exactly, and its ATT is the difference in differences of the lambdas
    data = filter(row -> row.region in ["s01", "s05"] && row.year in [2004, 2005], COMMON_PANEL)
    for (ccc, covariates) in [("int", COMMON_COVARIATES), ("hom", COMMON_COVARIATES), ("int", String[])], weighting in ["both", "none"]
        plain = common_didint(data; treated = ["s01"], covariates = covariates, ccc = ccc, weighting = weighting, nperm = 2)
        edge = common_didint(data; treated = ["s01"], covariates = covariates, ccc = ccc, weighting = weighting, nperm = 2, edgecase = true)
        cells = reference_first_stage(data, ccc, covariates)
        v = reference_outcomes(cells, ["s01"], COMMON_YEAR, ccc; weighted = true)
        value(region, year) = only(v[(cells.region .== region) .& (cells.year .== year)])
        expected = (value("s01", 2005) - value("s01", 2004)) - (value("s05", 2005) - value("s05", 2004))
        @test plain.agg.att[1] ≈ expected rtol = 1e-9
        @test edge.agg.att[1] ≈ plain.agg.att[1] rtol = 1e-12
        @test ismissing(plain.agg.se[1])
        @test isfinite(edge.agg.se[1]) && edge.agg.se[1] > 0
        @test ismissing(edge.agg.pval[1])
    end

    # The standard error is the one that the same four cells give as an ATT(r,t)
    stage = silently() do
        prepared, dates, time_to_index = first_stage_inputs(data)
        lambda_df, vcov_lambda, fit = DiDInt.first_stage(prepared, "hom", COMMON_COVARIATES, "hc1", true; treated_regions = ["s01"], common_adoption = true)
        diff_df, _ = DiDInt.construct_diff_df(lambda_df, ["s01"], [Date(2005)], time_to_index, dates, false, prepared)
        DiDInt.build_att_rt(diff_df, "both", "hc1", vcov_lambda)
    end
    edge = common_didint(data; treated = ["s01"], covariates = COMMON_COVARIATES, ccc = "hom", nperm = 2, edgecase = true)
    @test edge.agg.se[1] ≈ only(stage.se) rtol = 1e-10

    # With more periods the regression has residuals and edgecase changes nothing
    more = filter(row -> row.region in ["s01", "s05"], COMMON_PANEL)
    @test isequal(DataFrame(common_didint(more; treated = ["s01"], covariates = COMMON_COVARIATES, nperm = 2, edgecase = true)),
                  DataFrame(common_didint(more; treated = ["s01"], covariates = COMMON_COVARIATES, nperm = 2)))
end

@testset "Warnings under common adoption" begin
    # In the panel itself x2 does not vary in two control cells, (s05, 2008) and (s12, 2006)
    warns(pattern, data; kwargs...) = @test_logs (:warn, pattern) match_mode = :any DiDInt.didint(
        "y", "region", "year", data; treated_regions = COMMON_TREATED, treatment_times = COMMON_YEAR, seed = 1, nperm = 399, kwargs...)
    silent(data; kwargs...) = @test_logs DiDInt.didint(
        "y", "region", "year", data; treated_regions = COMMON_TREATED, treatment_times = COMMON_YEAR, seed = 1, nperm = 399, kwargs...)
    warns(r"Under ccc = \"int\", the ATT estimate rests on the assumption that some covariates have no effect in 2 region-period cells: x2\.",
          COMMON_PANEL; covariates = COMMON_COVARIATES)

    # A panel without such cells says nothing
    panel = copy(COMMON_PANEL)
    for (region, year) in [("s05", 2008), ("s12", 2006)]
        first_row = findfirst((panel.region .== region) .& (panel.year .== year))
        panel.x2[first_row] = 1 - panel.x2[first_row]
    end
    silent(panel; covariates = COMMON_COVARIATES)

    # ccc = "int": a covariate that does not vary within one control cell
    data = copy(panel)
    data.x2[(data.region .== "s08") .& (data.year .== 2003)] .= 1.0
    message = r"Under ccc = \"int\", the ATT estimate rests on the assumption that some covariates have no effect in 1 region-period cell: x2\. These covariates do not vary within those cells"
    warns(message, data; covariates = COMMON_COVARIATES)
    # The same in a treated cell from the treatment time on affects nothing: it is evaluated at its own means
    data = copy(panel)
    data.x2[(data.region .== "s02") .& (data.year .== 2006)] .= 1.0
    silent(data; covariates = COMMON_COVARIATES)
    # ... but before the treatment time it is evaluated at the region's later means
    data = copy(panel)
    data.x2[(data.region .== "s02") .& (data.year .== 2002)] .= 1.0
    warns(message, data; covariates = COMMON_COVARIATES)


    # ccc = "add": a covariate that only varies between the cells of one region leaves that
    # region's slope undetermined, and the ATT with it
    data = copy(COMMON_PANEL)
    data.z = [row.region == "s01" ? (row.year - 2000.0)^2 : row.x1 for row in eachrow(data)]
    warns(r"Under ccc = \"add\".*The ATT estimate is affected: it depends on the solution used\. Covariates involved: z\.", data;
          covariates = ["z"], ccc = "add")
    # A covariate that is constant within a region and over time shifts all of its lambdas
    # alike, which the region effect absorbs: nothing is said
    data.z = [row.region == "s01" ? 3.0 : row.x1 for row in eachrow(data)]
    silent(data; covariates = ["z"], ccc = "add")
end

# ── The regression on region and period effects ───────────────────────────────────────

@testset "The projection on region and period effects" begin
    rng = Xoshiro(7)
    R, T = 9, 6
    W = rand(rng, R, T) .+ 0.5
    W[2, 3] = 0; W[5, 1] = 0; W[5, 6] = 0; W[8, 2] = 0
    Y = randn(rng, R, T)
    treated = [true, true, true, false, false, false, false, false, false]
    D = Float64.(treated .* ((1:T)' .>= 4))
    projection = DiDInt.two_way_projection(W)

    # Dense counterpart: one row per cell with weight
    used = findall(>(0), W)
    Z = hcat([Float64(cell[1] == j) for cell in used, j in 1:R], [Float64(cell[2] == t) for cell in used, t in 2:T])
    sw = sqrt.(W[used])
    fitted = Z * ((sw .* Z) \ (sw .* Y[used]))
    @test DiDInt.fixed_effects_fit(projection, Y)[used] ≈ fitted
    @test projection.n_effects == rank(Z)
    leverage = [dot(sw[i] .* Z[i, :], inv((sw .* Z)' * (sw .* Z)), sw[i] .* Z[i, :]) for i in eachindex(used)]
    @test DiDInt.fixed_effects_leverage(projection)[used] ≈ leverage
    X = hcat(Z, D[used])
    @test DiDInt.second_stage_coefficient(projection, Y, D) ≈ ((sw .* X) \ (sw .* Y[used]))[end]

    # Two groups of regions and periods that share no cell: each has its own reference period
    W2 = zeros(6, 6)
    W2[1:3, 1:3] .= 1; W2[4:6, 4:6] .= 1
    split = DiDInt.two_way_projection(W2)
    @test split.n_effects == 6 + 6 - 2
    Y2 = randn(rng, 6, 6)
    block_fit(block) = (m = Y2[block, block]; mean(m, dims = 2) .+ mean(m, dims = 1) .- mean(m))
    @test DiDInt.fixed_effects_fit(split, Y2)[1:3, 1:3] ≈ block_fit(1:3)
    @test DiDInt.fixed_effects_fit(split, Y2)[4:6, 4:6] ≈ block_fit(4:6)

    # Not identified: no control region, no cell before treatment, or no treated cell
    all_treated = Float64.(trues(R) .* ((1:T)' .>= 4))
    @test isnan(DiDInt.second_stage_coefficient(projection, Y, all_treated))
    @test isnan(DiDInt.second_stage_coefficient(projection, Y, Float64.(treated .* trues(T)')))
    @test isnan(DiDInt.second_stage_coefficient(projection, Y, zeros(R, T)))

    # The share of the treatment indicator that the region and period effects leave unexplained
    # is far from the tolerance on both sides: rounding error where it is not identified, and
    # still large when the weights differ by a factor of a million
    unexplained(projection, D) = (res = D .- DiDInt.fixed_effects_fit(projection, D); sum(projection.W .* res .* D) / sum(projection.W .* D))
    @test abs(unexplained(projection, all_treated)) < DiDInt.TREATMENT_IDENTIFICATION_RTOL / 100
    @test abs(unexplained(projection, Float64.(treated .* trues(T)'))) < DiDInt.TREATMENT_IDENTIFICATION_RTOL / 100
    uneven = copy(W)
    uneven[1:3, 1:3] .*= 1e-6
    @test unexplained(DiDInt.two_way_projection(uneven), D) > DiDInt.TREATMENT_IDENTIFICATION_RTOL * 100
    uneven = copy(W)
    uneven[4:9, 4:6] .*= 1e-6
    @test unexplained(DiDInt.two_way_projection(uneven), D) > DiDInt.TREATMENT_IDENTIFICATION_RTOL * 100
end

# ── Plot data ─────────────────────────────────────────────────────────────────────────

@testset "didint_plot() under common adoption" begin
    plot_data(; treatment_times = COMMON_YEAR, kwargs...) = silently() do
        DiDInt.didint_plot("y", "region", "year", COMMON_PANEL; treated_regions = COMMON_TREATED, treatment_times = treatment_times,
                           covariates = COMMON_COVARIATES, kwargs...)
    end

    # The changes since the period before treatment are not the differences behind the ATT of
    # common adoption: "all" leaves them out, and asking for one by name is an error
    everything = plot_data()
    @test Set(everything.specs.plot_types) == Set(["event", "conditional", "integrated"])
    @test isempty(everything.conditional2) && isempty(everything.integrated2)
    @test !isempty(everything.conditional) && !isempty(everything.integrated) && !isempty(everything.event)
    @test_throws r"plot_type = \"conditional2\" is not available under common adoption" plot_data(plot_type = "conditional2")
    @test_throws r"plot_type = \"integrated2\" is not available under common adoption" plot_data(plot_type = ["integrated", "integrated2"])
    @test same_plot(plot_data(plot_type = ["event", "conditional", "integrated"]), everything)

    # With two treatment times every kind is prepared
    staggered = plot_data(treatment_times = [2005, 2005, 2006, 2006])
    @test length(staggered.specs.plot_types) == 5
    @test !isempty(staggered.conditional2) && !isempty(staggered.integrated2)
end
