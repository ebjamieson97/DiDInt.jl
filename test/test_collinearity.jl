# Tests of how collinear covariates are handled in the first stage.
# Under ccc = "hom", "region", "time" and "int", a covariate that is a linear combination of
# covariates listed before it is dropped wherever the slopes are estimated, and the regular
# and the edge-case procedure use the same covariates. Under "hom", "region" and "time" a
# warning names the dropped covariates. Under "int" a warning is given only for the ATT(r,t)'s
# that depend on a dropped covariate. Under ccc = "add" no covariate is dropped, and a warning
# is given if the ATTs depend on which least-squares solution of the first stage is used.
# The panel is INTEGRATION_PANEL (see test_integration.jl): 12 regions observed 2001-2008.

using Dates
using LinearAlgebra
using Statistics

# The warnings that a call raises, as strings
function warnings_of(f)
    logger = Test.TestLogger(min_level = Base.CoreLogging.Warn)
    Base.CoreLogging.with_logger(f, logger)
    return String[string(record.message) for record in logger.logs]
end
dropped_warnings(f) = filter(w -> occursin("were dropped", w) || occursin("ccc = \"int\"", w), warnings_of(f))
rank_warnings(f) = filter(w -> occursin("has rank", w), warnings_of(f))
atts_affected(warning) = occursin("ATT estimates are affected", warning)

# 2 regions x 2 periods with 20 observations per cell, region A treated in 2002 (common
# adoption, where the ATT is the difference in differences of the four lambdas), and
# x2 = 2 x1 + c_{r,t} with c = (0, 1, 3, -2): after demeaning within cells x2 is exactly
# 2 x1, but the two covariates differ by constants that are not additive in region and period.
function two_by_two_panel(; scale = 1)
    shift = Dict(("A", 2001) => 0.0, ("A", 2002) => 1.0, ("B", 2001) => 3.0, ("B", 2002) => -2.0)
    panel = DataFrame(region = String[], year = Int[], x1 = Float64[], x2 = Float64[], y = Float64[])
    i = 0
    for region in ["A", "B"], year in [2001, 2002], _ in 1:20
        i += 1
        x1 = 2 * sin(12.9898 * i) + (region == "A") + 0.5 * (year == 2002)
        y = 1 + (region == "A") + 0.4 * (year == 2002) + 0.7 * x1 + 0.5 * (region == "A" && year == 2002) + 0.3 * sin(78.233 * i)
        push!(panel, (region, year, x1, scale * (2 * x1 + shift[(region, year)]), y))
    end
    return panel
end

two_by_two_didint(panel; kwargs...) = quiet_call() do
    didint_table("y", "region", "year", panel; treated_regions = "A", treatment_times = 2002,
                 nperm = 9, seed = 1234, kwargs...)
end

# The lambdas and covariate slopes of the first stage, called as didint() calls it
function first_stage_of(panel, ccc, covariates; edgecase = false, treated_regions = ["A"], treatment_times = [2002])
    data = DataFrame(region_71X9yTx = String.(panel.region), time_71X9yTx = string.(Date.(panel.year)),
                     time_dmG5fpM = Date.(panel.year), outcome_71X9yTx = Float64.(panel.y))
    for cov in covariates
        data[!, cov] = Float64.(panel[!, cov])
    end
    dates = Date.(sort(unique(panel.year)))
    lambda_df, _, fit = DiDInt.first_stage(data, ccc, covariates, "hc1", edgecase;
                                           time_to_index = Dict(d => i for (i, d) in enumerate(dates)),
                                           treatment_times = Date.(treatment_times), match_to_these_dates = dates,
                                           treated_regions = treated_regions, use_pre_controls = false)
    return sort(lambda_df, [:region, :time]), fit
end

# Under ccc = "int": the ATT(r,t)'s that depend on a covariate dropped from a cell's regression,
# as tuples (treated region, year of t, region of the cell, year of the cell, covariates)
function dropped_effects(panel, covariates; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES)
    data = DataFrame(region_71X9yTx = String.(panel.region), time_71X9yTx = string.(Date.(panel.year)),
                     time_dmG5fpM = Date.(panel.year), outcome_71X9yTx = Float64.(panel.y))
    for cov in covariates
        data[!, cov] = Float64.(panel[!, cov])
    end
    dates = Date.(sort(unique(panel.year)))
    time_to_index = Dict(d => i for (i, d) in enumerate(dates))
    lambda_df, _, fit = DiDInt.first_stage(data, "int", covariates, "hc1", false)
    diff_df, _ = DiDInt.construct_diff_df(lambda_df, treated_regions, Date.(treatment_times), time_to_index, dates, false, data)
    return [(e.region, year(e.t), e.cell[1], year(e.cell[2]), e.covariates) for e in DiDInt.dropped_covariate_effects(fit, diff_df)]
end

@testset "2 x 2 example: a covariate collinear with another up to cell-specific constants" begin
    for ccc in ["hom", "region", "time", "int"]
        base = two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x1", "x2"])
        @test isfinite(base.agg_att[1])

        # x2 is dropped: the estimates are those with x1 alone, whatever the units of x2
        @test base.agg_att ≈ two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x1"]).agg_att rtol = 1e-9 atol = 1e-10
        for scale in [10, 100]
            rescaled = two_by_two_didint(two_by_two_panel(scale = scale); ccc = ccc, covariates = ["x1", "x2"])
            @test rescaled.agg_att ≈ base.agg_att rtol = 1e-9 atol = 1e-10
        end

        # The order of the covariates decides which one is dropped, and the estimate differs
        reversed = two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x2", "x1"])
        @test reversed.agg_att ≈ two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x2"]).agg_att rtol = 1e-9 atol = 1e-10
        @test abs(reversed.agg_att[1] - base.agg_att[1]) > 1e-3

        # One warning, which names the dropped covariate
        warnings = dropped_warnings() do
            didint("y", "region", "year", two_by_two_panel(); treated_regions = "A", treatment_times = 2002, ccc = ccc,
                   covariates = ["x1", "x2"], nperm = 9, seed = 1234)
        end
        @test length(warnings) == 1
        @test occursin("x2", warnings[1]) && !occursin("x1", warnings[1])
        @test occursin("order in which they are entered in 'covariates'", warnings[1])

        # The edge-case procedure uses the same covariates: same lambdas and ATT, and its
        # standard error is computed, equal to the one with x1 alone
        edge = two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x1", "x2"], edgecase = true)
        @test edge.agg_att ≈ base.agg_att rtol = 1e-9 atol = 1e-10
        @test !ismissing(edge.se_agg_att[1]) && isfinite(edge.se_agg_att[1]) && edge.se_agg_att[1] > 0
        @test edge.se_agg_att ≈ two_by_two_didint(two_by_two_panel(); ccc = ccc, covariates = ["x1"], edgecase = true).se_agg_att rtol = 1e-8
        for scale in [1, 10, 100]
            regular, regular_fit = quiet_call(() -> first_stage_of(two_by_two_panel(scale = scale), ccc, ["x1", "x2"]))
            edgecase, edgecase_fit = quiet_call(() -> first_stage_of(two_by_two_panel(scale = scale), ccc, ["x1", "x2"]; edgecase = true))
            @test edgecase.lambda ≈ regular.lambda rtol = 1e-9 atol = 1e-10
            for cell in keys(regular_fit.slopes)
                @test edgecase_fit.slopes[cell] ≈ regular_fit.slopes[cell] rtol = 1e-8 atol = 1e-10
                @test regular_fit.slopes[cell][2] == 0
            end
        end
    end
end

@testset "Without collinear covariates the estimates are those of version 0.10.0" begin
    # Aggregate ATT, cohort ATTs and the standard error of the aggregate ATT from version 0.10.0
    reference = Dict(
        "hom" => (0.32255093073673835, [0.4064516769203454, 0.3608603795575715, -0.1861596066093344], 0.08964016312937668),
        "region" => (0.32434005687427997, [0.4118183131818078, 0.35860275841851486, -0.18725819074089992], 0.09095480699246158),
        "time" => (0.34692742156698286, [0.40656155496421037, 0.3534909673855189, 0.05376169718720666], 0.055297047869979285),
        "add" => (0.3455123412203705, [0.40744108833446363, 0.34248610921914313, 0.07364763960166432], 0.05414024433071098),
        "int" => (0.30545835353863815, [0.3437628706680567, 0.3432756093706496, 0.005918601091867316], 0.05092743240024002))
    for (ccc, (agg_att, att_cohort, se_agg_att)) in reference
        call() = didint_table("y", "region", "year", INTEGRATION_PANEL; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                              ccc = ccc, agg = "cohort", covariates = ["x1", "x2"], nperm = 9, seed = 1234)
        result = quiet_call(call)
        @test result.agg_att[1] ≈ agg_att rtol = 1e-9
        @test result.att_cohort ≈ att_cohort rtol = 1e-9
        @test result.se_agg_att[1] ≈ se_agg_att rtol = 1e-9
        # No covariate is dropped as collinear, and "add" finds no rank deficiency beyond the
        # expected one. Under "int" one cell cannot use x2, which is binary and takes a single
        # value there, and the ATT(r,t)'s that use that cell are reported.
        warnings = filter(w -> occursin("were dropped", w) || occursin("ccc = \"int\"", w) || occursin("has rank", w), warnings_of(call))
        if ccc == "int"
            @test length(warnings) == 1
            # x2 does not vary in that cell: only that reason is given, without the sentence on order
            @test occursin("6 ATT(r,t) estimates rest on the assumption", warnings[1])
            @test occursin("certain region-period cells: x2.", warnings[1]) && !occursin("x1", warnings[1])
            @test occursin("These covariates do not vary within those cells, so", warnings[1])
            @test !occursin("collinear", warnings[1]) && !occursin("order", warnings[1])
        else
            @test isempty(warnings)
        end

        # A covariate may have any name, also one that looks like an internal column
        renamed = rename(INTEGRATION_PANEL, :x2 => :x1_demeaned)
        result = quiet_call() do
            didint_table("y", "region", "year", renamed; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                         ccc = ccc, agg = "cohort", covariates = ["x1", "x1_demeaned"], nperm = 9, seed = 1234)
        end
        @test result.att_cohort ≈ att_cohort rtol = 1e-9
    end
end

@testset "ccc = int: the covariate listed last is the one dropped in a cell" begin
    in_cell = (INTEGRATION_PANEL.region .== "s06") .& (INTEGRATION_PANEL.year .== 2005)
    cell = ("s06", Date(2005))
    run(panel, covariates; kwargs...) = input_didint(panel; ccc = "int", agg = "cohort", covariates = covariates, kwargs...)

    # x2 is an exact linear function of x1 in one cell, with a much smaller scale than x1.
    # Version 0.10.0 chose the covariate to drop by its norm, which also dropped x2 here, so
    # the estimates are unchanged (aggregate and cohort ATTs from version 0.10.0).
    small = copy(INTEGRATION_PANEL)
    small.x2 = Float64.(small.x2)
    small.x2[in_cell] = 2 .+ 0.01 .* small.x1[in_cell]
    result = run(small, ["x1", "x2"])
    @test result.agg_att[1] ≈ 0.3055077428073193 rtol = 1e-9
    @test result.att_cohort ≈ [0.343887425165474, 0.3432365661247329, 0.005918601091867316] rtol = 1e-9

    # With a larger scale than x1 it is still x2 that is dropped in that cell (version 0.10.0
    # dropped x1), and with the covariates listed the other way round it is x1. Elsewhere
    # both covariates are kept.
    large = copy(INTEGRATION_PANEL)
    large.x2 = Float64.(large.x2)
    large.x2[in_cell] = 2 .+ 3 .* large.x1[in_cell]
    _, fit = quiet_call(() -> first_stage_of(large, "int", ["x1", "x2"]))
    _, unchanged_fit = quiet_call(() -> first_stage_of(INTEGRATION_PANEL, "int", ["x1", "x2"]))
    @test fit.slopes[cell][1] != 0 && fit.slopes[cell][2] == 0
    @test unchanged_fit.slopes[cell][2] != 0
    @test all(slopes == unchanged_fit.slopes[key] for (key, slopes) in fit.slopes if key != cell)
    _, fit_reversed = quiet_call(() -> first_stage_of(large, "int", ["x2", "x1"]))
    @test fit_reversed.slopes[cell][1] != 0 && fit_reversed.slopes[cell][2] == 0
    # The first stage itself does not warn. The ATT(r,t)'s that depend on the dropped covariate
    # are those that use the cell: s06 is a control, in period 2005 for the 2004 cohort and in
    # the base period 2005 of the 2006 cohort
    @test isempty(warnings_of(() -> first_stage_of(large, "int", ["x1", "x2"])))
    in_cell_effects(effects) = filter(e -> (e[3], e[4]) == ("s06", 2005), effects)
    effects = in_cell_effects(dropped_effects(large, ["x1", "x2"]))
    @test Set((e[1], e[2]) for e in effects) ==
          Set(vcat([(r, 2005) for r in ["s01", "s02"]], [(r, yr) for r in ["s03", "s04"] for yr in 2006:2008]))
    @test all(e -> e[5] == ["x2"], effects)
    @test all(e -> e[5] == ["x1"], in_cell_effects(dropped_effects(large, ["x2", "x1"])))
    @test isempty(in_cell_effects(dropped_effects(INTEGRATION_PANEL, ["x1", "x2"])))
    # Rescaling x2 changes nothing
    rescaled = copy(large)
    rescaled.x2 = 1000 .* rescaled.x2
    @test run(rescaled, ["x1", "x2"]).att_cohort ≈ run(large, ["x1", "x2"]).att_cohort rtol = 1e-9 atol = 1e-10

    # A factor whose reference category "u" does not occur in one cell: the dummies of "v" and
    # "w" add up to one there, and the dummy listed last ("w") is dropped in that cell only
    factor = copy(INTEGRATION_PANEL)
    factor.cat = [["u", "v", "w"][1 + mod(i, 3)] for i in 1:nrow(factor)]
    factor.cat[in_cell] = [["v", "w", "w"][1 + mod(i, 3)] for i in 1:count(in_cell)]
    factor.cat_v = Float64.(factor.cat .== "v")
    factor.cat_w = Float64.(factor.cat .== "w")
    _, fit = quiet_call(() -> first_stage_of(factor, "int", ["cat_v", "cat_w"]))
    @test fit.slopes[cell][1] != 0 && fit.slopes[cell][2] == 0
    @test all(all(!iszero, slopes) for (key, slopes) in fit.slopes if key != cell)
    warnings = dropped_warnings() do
        didint("y", "region", "year", factor; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, ccc = "int",
               covariates = ["cat"], ref = Dict("cat" => "u"), nperm = 9, seed = 1234)
    end
    @test length(warnings) == 1
    @test occursin("cells: cat_w.", warnings[1]) && !occursin("cat_v", warnings[1])
    @test occursin("are collinear with other covariates within those cells, so", warnings[1])
    @test occursin("order in which they are entered in 'covariates'", warnings[1])

    # A cell with fewer observations than covariates plus one keeps at most (observations - 1)
    # covariates, the ones listed first
    tiny = INTEGRATION_PANEL[.!in_cell .| (cumsum(in_cell) .<= 2), :]
    tiny.x2 = Float64.(tiny.x2)
    tiny.x3 = tiny.x1 .^ 2
    _, fit = quiet_call(() -> first_stage_of(tiny, "int", ["x1", "x2", "x3"]))
    @test fit.slopes[cell][1] != 0 && fit.slopes[cell][2:3] == [0, 0]
end

@testset "Covariates without within-cell variation are dropped" begin
    # A covariate measured at the region-period level, and one that only varies within the
    # cells of some regions: neither is collinear with another covariate
    panel = copy(INTEGRATION_PANEL)
    cells = Dict(cell => i for (i, cell) in enumerate(unique(zip(panel.region, panel.year))))
    panel.unemp = [round(3 + 6 * abs(sin(12.9898 * cells[cell])), digits = 1) for cell in zip(panel.region, panel.year)]
    for ccc in ["hom", "region", "time", "int"]
        # unemp has slope 0 everywhere, and the other slopes are those without it
        _, fit = quiet_call(() -> first_stage_of(panel, ccc, ["x1", "unemp", "x2"]))
        _, without_fit = quiet_call(() -> first_stage_of(panel, ccc, ["x1", "x2"]))
        @test all(slopes[2] == 0 && slopes[[1, 3]] ≈ without_fit.slopes[key] for (key, slopes) in fit.slopes)
    end
    # Under "hom", "region" and "time" the cell dummies absorb it: no warning
    for ccc in ["hom", "region", "time"]
        call() = didint("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, ccc = ccc,
                        covariates = ["x1", "unemp", "x2"], nperm = 9, seed = 1234)
        @test isempty(dropped_warnings(call))
    end
    # Under "int" every cell other than the treated one is evaluated at the treated cell's
    # covariate means, where unemp takes another value: the ATT(r,t)'s depend on it
    effects = dropped_effects(panel, ["x1", "unemp", "x2"])
    @test any(e -> "unemp" in e[5], effects)
    @test !any(e -> "x1" in e[5], effects)

    # The pruning rule itself: a column of zeros is neither kept nor reported as collinear
    X = hcat([1.0, -1.0, 2.0, -2.0], zeros(4), [2.0, -2.0, 4.0, -4.0], [1.0, 1.0, -1.0, -1.0])
    @test DiDInt.prune_covariate_columns(X) == ([1, 4], [3])
    # ... and it does not depend on the units of the columns
    @test DiDInt.prune_covariate_columns(X .* [1e-6 1.0 1e6 1e3]) == ([1, 4], [3])
    # A column that is nearly, but not within the tolerance, a combination of others is kept
    @test DiDInt.prune_covariate_columns(hcat(X[:, 1], X[:, 1] .+ 1e-5 .* X[:, 4])) == ([1, 2], Int[])
    @test DiDInt.prune_covariate_columns(hcat(X[:, 1], X[:, 1] .+ 1e-9 .* X[:, 4])) == ([1], [2])
end

@testset "ccc = int: a warning only when a dropped covariate changes an ATT(r,t)" begin
    # A cell's slopes are evaluated at the covariate means of the treated cell. A covariate
    # dropped from the cell's regression matters only if those means lie outside what the
    # cell's own data determine. x1 varies in every cell; z is added to it.
    int_warnings(panel, covariates) = filter(w -> occursin("ccc = \"int\"", w), warnings_of() do
        didint("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, ccc = "int",
               covariates = covariates, nperm = 9, seed = 1234)
    end)
    n_att = nrow(input_didint(; ccc = "int", agg = "rgt", covariates = ["x1"]))
    region_number(r) = parse(Int, r[2:end])

    # No covariate is dropped: no warning
    @test isempty(dropped_effects(INTEGRATION_PANEL, ["x1"]))
    @test isempty(int_warnings(INTEGRATION_PANEL, ["x1"]))

    # A covariate that is constant in every cell and equal to the treated cell's mean everywhere:
    # dropped in every cell, but no ATT(r,t) depends on it
    same = copy(INTEGRATION_PANEL)
    same.z .= 4.0
    @test isempty(dropped_effects(same, ["x1", "z"]))
    @test isempty(int_warnings(same, ["x1", "z"]))
    @test input_didint(same; ccc = "int", agg = "rgt", covariates = ["x1", "z"]).att_rgt ≈
          input_didint(; ccc = "int", agg = "rgt", covariates = ["x1"]).att_rgt rtol = 1e-10 atol = 1e-12

    # ... and one that takes a different value in every cell: every ATT(r,t) depends on it
    differ = copy(INTEGRATION_PANEL)
    differ.z = Float64.(differ.year .- 2000) .+ region_number.(differ.region)
    effects = dropped_effects(differ, ["x1", "z"])
    @test length(unique((e[1], e[2]) for e in effects)) == n_att
    @test all(e -> e[5] == ["z"], effects)
    # the treated cell itself is evaluated at its own means and is never listed
    @test !any(e -> (e[1], e[2]) == (e[3], e[4]), effects)
    warnings = int_warnings(differ, ["x1", "z"])
    @test length(warnings) == 1
    @test occursin("$n_att ATT(r,t) estimates rest on the assumption", warnings[1])
    @test occursin("cells: z.", warnings[1]) && occursin("do not vary within those cells, so", warnings[1]) && !occursin("x1", warnings[1])
    @test endswith(warnings[1], " ATT(r,t)'s affected, by region and period: s01 (2004 to 2008); s02 (2004 to 2008); " *
                                "s03 (2006 to 2008); s04 (2006 to 2008); s05 (2007 to 2008).")
    # A range stops at a period whose ATT(r,t) is not affected
    affected = [(region = r, t = Date(y)) for (r, y) in [("b", 2004), ("a", 2005), ("a", 2003), ("a", 2002), ("a", 2003)]]
    cells = DataFrame(region = ["a", "a", "a", "a", "b", "c"], t = Date.([2002, 2003, 2004, 2005, 2004, 2004]), treat = [1, 1, 1, 1, 1, 0])
    @test DiDInt.affected_att_list(affected, cells, string ∘ year) == "a (2002 to 2003, 2005); b (2004)"

    # A covariate that only depends on the period: the cells of period t share the treated
    # cell's value, the cells of the base period do not
    by_period = copy(INTEGRATION_PANEL)
    by_period.z = Float64.(by_period.year)
    effects = dropped_effects(by_period, ["x1", "z"])
    @test !isempty(effects)
    @test all(e -> e[4] != e[2], effects)

    # Collinear covariates whose relation also holds at the treated cell's means: no warning,
    # whatever the units and however large the constant
    for (slope, constant) in [(2.0, 3.0), (2000.0, 3.0), (2.0, 1e6)]
        holds = copy(INTEGRATION_PANEL)
        holds.z = slope .* holds.x1 .+ constant
        @test isempty(dropped_effects(holds, ["x1", "z"]))
        @test isempty(int_warnings(holds, ["x1", "z"]))
    end

    # Collinear within every cell, but with a constant that differs from cell to cell: the
    # relation does not hold at the treated cell's means, and the covariate listed last is named
    breaks = copy(INTEGRATION_PANEL)
    breaks.z = 2 .* breaks.x1 .+ [sin(yr + 3 * region_number(r)) for (r, yr) in zip(breaks.region, breaks.year)]
    effects = dropped_effects(breaks, ["x1", "z"])
    @test length(unique((e[1], e[2]) for e in effects)) == n_att
    @test all(e -> e[5] == ["z"], effects)
    @test all(e -> e[5] == ["x1"], dropped_effects(breaks, ["z", "x1"]))
    warnings = int_warnings(breaks, ["x1", "z"])
    @test length(warnings) == 1
    @test occursin("$n_att ATT(r,t) estimates rest on the assumption", warnings[1])
    @test occursin("cells: z.", warnings[1]) && occursin("are collinear with other covariates within those cells", warnings[1])
    @test occursin("order in which they are entered in 'covariates'", warnings[1])
    # With both reasons (x2 does not vary in one cell of the panel), both are given and the
    # covariates are listed in the order of 'covariates'
    warnings = int_warnings(breaks, ["x1", "x2", "z"])
    @test length(warnings) == 1
    @test occursin("cells: x2, z.", warnings[1])
    @test occursin("do not vary within those cells or are collinear with other covariates there", warnings[1])
    @test occursin("order in which they are entered in 'covariates'", warnings[1])

    # The basis of what a cell leaves undetermined: a unit vector for a column of zeros, and
    # the coefficients of the linear combination for a collinear column
    X = hcat([1.0, -1.0, 2.0, -2.0], zeros(4), [2.0, -2.0, 4.0, -4.0], [1.0, 1.0, -1.0, -1.0])
    kept, _ = DiDInt.prune_covariate_columns(X)
    basis = DiDInt.null_space_basis(X, kept)
    @test basis ≈ [0.0 -2.0; 1.0 0.0; 0.0 1.0; 0.0 0.0] atol = 1e-12
    @test maximum(abs, X * basis) < 1e-12
end

@testset "ccc = add: rank deficiency beyond the split between regions and periods" begin
    add_call(panel, covariates) = () -> didint("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                                               ccc = "add", covariates = covariates, nperm = 9, seed = 1234)
    add_att(panel, covariates) = input_didint(panel; ccc = "add", agg = "rgt", covariates = covariates).att_rgt
    # A covariate that varies within every cell and is not related to x1
    noise = [2 * sin(12.9898 * i) for i in 1:nrow(INTEGRATION_PANEL)]
    with_z(z) = (panel = copy(INTEGRATION_PANEL); panel.z = Float64.(z); panel)

    # The ATT(r,t)'s of another least-squares solution of the first stage: the package's
    # solution with `move[region]` added to the slopes of that region. The move must leave every
    # fitted value unchanged (checked here), so both solutions fit equally well.
    function att_of_moved_solution(panel, covariates, move = Dict{String, Vector{Float64}}())
        data = DataFrame(region_71X9yTx = String.(panel.region), time_71X9yTx = string.(Date.(panel.year)),
                         time_dmG5fpM = Date.(panel.year), outcome_71X9yTx = Float64.(panel.y))
        for cov in covariates
            data[!, cov] = Float64.(panel[!, cov])
        end
        demeaned = DiDInt.with_demeaned_columns(data, covariates)
        additive = DiDInt.estimate_additive_slopes(demeaned, DiDInt.demeaned_name.(covariates); null_space = false)
        moved(region) = get(move, region, zeros(length(covariates)))
        X = Matrix{Float64}(demeaned[:, DiDInt.demeaned_name.(covariates)])
        @test maximum(abs(dot(moved(data.region_71X9yTx[i]), X[i, :])) for i in 1:nrow(data)) < 1e-8
        lambdas = combine(groupby(data, [:region_71X9yTx, :time_71X9yTx, :time_dmG5fpM])) do cell
            region = cell.region_71X9yTx[1]
            slopes = additive.gamma_regions[:, additive.region_idx[region]] .+ moved(region) .+
                     additive.gamma_times[:, additive.time_idx[cell.time_71X9yTx[1]]]
            DataFrame(lambda = mean(cell.outcome_71X9yTx) - dot(slopes, [mean(cell[!, cov]) for cov in covariates]))
        end
        lambda_df = DataFrame(region = lambdas.region_71X9yTx, time = lambdas.time_dmG5fpM, lambda = lambdas.lambda,
                              lambda_index = 1:nrow(lambdas))
        dates = sort(unique(data.time_dmG5fpM))
        diff_df, _ = DiDInt.construct_diff_df(lambda_df, INTEGRATION_TREATED, Date.(INPUT_TIMES),
                                              Dict(d => i for (i, d) in enumerate(dates)), dates, false, data)
        return Float64.(DiDInt.build_att_rt(diff_df, "both", "hc1", nothing).att)
    end
    # Without a move it is the package's estimate
    @test att_of_moved_solution(INTEGRATION_PANEL, ["x1", "x2"]) ≈ add_att(INTEGRATION_PANEL, ["x1", "x2"]) rtol = 1e-8 atol = 1e-10

    # Well-behaved covariates: no warning (the estimates are checked against version 0.10.0 above)
    @test isempty(rank_warnings(add_call(INTEGRATION_PANEL, ["x1", "x2"])))
    @test isempty(rank_warnings(add_call(with_z(noise), ["x1", "z"])))

    # A covariate that is constant within the cells of one region and over time. That region's
    # slope is not determined, and any value of it shifts all of the region's lambdas by the
    # same amount, which cancels in its long differences: the lambdas are not unique, the ATTs
    # are, and nothing is said. This holds for a treated region and for a control region.
    for region in ["s01", "s07"]
        flat = with_z([r == region ? 5.0 : z for (r, z) in zip(INTEGRATION_PANEL.region, noise)])
        _, flat_fit = quiet_call(() -> first_stage_of(flat, "add", ["x1", "z"]))
        @test !isempty(flat_fit.lambda_shifts)
        @test isempty(rank_warnings(add_call(flat, ["x1", "z"])))
        @test isempty(dropped_warnings(add_call(flat, ["x1", "z"])))
        # another solution, with any slope of z in that region, gives the same ATTs
        @test att_of_moved_solution(flat, ["x1", "z"], Dict(region => [0.0, 1.0])) ≈ add_att(flat, ["x1", "z"]) rtol = 1e-8 atol = 1e-10
    end

    # A covariate that is constant within each cell of one region but changes over time: the
    # lambdas of that region shift by different amounts, and the ATTs depend on the solution.
    # For a control region, every ATT(r,t) that uses it is affected.
    moving = with_z([r == "s07" ? Float64(yr - 2000)^2 : z for (r, yr, z) in zip(INTEGRATION_PANEL.region, INTEGRATION_PANEL.year, noise)])
    warnings = rank_warnings(add_call(moving, ["x1", "z"]))
    @test length(warnings) == 1
    @test atts_affected(warnings[1])
    @test occursin("Covariates involved: z.", warnings[1])
    @test maximum(abs, att_of_moved_solution(moving, ["x1", "z"], Dict("s07" => [0.0, 1.0])) .- add_att(moving, ["x1", "z"])) > 1e-3

    # A covariate without any within-cell variation that differs across periods
    cell_level = with_z(Float64.(INTEGRATION_PANEL.year))
    warnings = rank_warnings(add_call(cell_level, ["x1", "z"]))
    @test length(warnings) == 1 && atts_affected(warnings[1])
    # ... and one that is the same in every cell: it shifts the lambdas by amounts that are
    # additive in region and period, so the ATTs are unaffected
    constant = with_z(fill(4.0, nrow(INTEGRATION_PANEL)))
    @test isempty(rank_warnings(add_call(constant, ["x1", "z"])))
    @test add_att(constant, ["x1", "z"]) ≈ add_att(INTEGRATION_PANEL, ["x1"]) rtol = 1e-8 atol = 1e-10

    # Covariates that are collinear within cells: unaffected if the relation is the same
    # everywhere, affected if its constant differs from cell to cell
    same_relation = with_z(2 .* INTEGRATION_PANEL.x1 .+ 3)
    @test isempty(rank_warnings(add_call(same_relation, ["x1", "z"])))
    # moving a region's slopes along the collinear direction: z = 2 x1 + 3, so (-2, 1) fits equally well
    @test att_of_moved_solution(same_relation, ["x1", "z"], Dict("s07" => [-2.0, 1.0])) ≈ add_att(same_relation, ["x1", "z"]) rtol = 1e-8 atol = 1e-10
    # ... also when the covariate has a large mean, so that demeaning leaves rounding error of
    # about 1e-10 of its size: the rank is decided by the same relative tolerance as the
    # pruning rule, the covariate counts as collinear, and the estimates do not depend on the
    # order of the rows (which changes the rounding, as another platform would)
    large_mean = with_z(2 .* INTEGRATION_PANEL.x1 .+ 1e6)
    @test isempty(rank_warnings(add_call(large_mean, ["x1", "z"])))
    @test add_att(large_mean, ["x1", "z"]) ≈ add_att(INTEGRATION_PANEL, ["x1"]) rtol = 1e-7 atol = 1e-9
    reordered = large_mean[[isodd(i) ? (i + 1) ÷ 2 : nrow(large_mean) - i ÷ 2 + 1 for i in 1:nrow(large_mean)], :]
    @test add_att(reordered, ["x1", "z"]) ≈ add_att(large_mean, ["x1", "z"]) rtol = 1e-7 atol = 1e-9
    cell_constants = with_z(2 .* INTEGRATION_PANEL.x1 .+ [sin(yr + 3 * parse(Int, r[2:end])) for (r, yr) in zip(INTEGRATION_PANEL.region, INTEGRATION_PANEL.year)])
    warnings = rank_warnings(add_call(cell_constants, ["x1", "z"]))
    @test length(warnings) == 1 && atts_affected(warnings[1])
    @test maximum(abs, att_of_moved_solution(cell_constants, ["x1", "z"], Dict("s07" => [-2.0, 1.0])) .- add_att(cell_constants, ["x1", "z"])) > 1e-3

    # The warning is given once, and not again by the true jackknife's re-estimations
    truejack_call() = didint("y", "region", "year", cell_level; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                             ccc = "add", covariates = ["x1", "z"], truejack = true, nperm = 9, seed = 1234)
    @test length(rank_warnings(truejack_call)) == 1

    # didint_plot() shows the lambdas themselves and says when they are not uniquely determined
    plot_call(panel) = () -> didint_plot("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                                         ccc = "add", covariates = ["x1", "z"])
    @test isempty(rank_warnings(plot_call(with_z(noise))))
    warnings = rank_warnings(plot_call(cell_level))
    @test length(warnings) == 1 && occursin("not uniquely determined", warnings[1])

    # The change in the ATT(r,t)'s when the lambdas move: a shift that is the same in every
    # period of a region cancels, and a shift of a control's lambda in period t moves the ATTs
    # of that period by its share of the control weights
    lambda_df, fit = quiet_call(() -> first_stage_of(INTEGRATION_PANEL, "add", ["x1"]; treated_regions = INTEGRATION_TREATED,
                                                     treatment_times = INPUT_TIMES))
    data = DataFrame(region_71X9yTx = String.(INTEGRATION_PANEL.region), time_dmG5fpM = Date.(INTEGRATION_PANEL.year))
    dates = Date.(sort(unique(INTEGRATION_PANEL.year)))
    diff_df, _ = DiDInt.construct_diff_df(lambda_df, INTEGRATION_TREATED, Date.(INPUT_TIMES), Dict(d => i for (i, d) in enumerate(dates)),
                                          dates, false, data)
    cells = collect(zip(lambda_df.region, lambda_df.time))
    by_region = Dict(cell => (cell[1] == "s07" ? 3.0 : cell[1] == "s01" ? -2.0 : 0.0) for cell in cells)
    @test maximum(abs, DiDInt.additive_att_shifts(by_region, diff_df, "both")) < 1e-12
    one_cell = Dict(cell => (cell == ("s07", Date(2006)) ? 1.0 : 0.0) for cell in cells)
    changes = DiDInt.additive_att_shifts(one_cell, diff_df, "none")
    treated_rows = diff_df[diff_df.treat .== 1, :]
    n_controls = length(setdiff(unique(INTEGRATION_PANEL.region), INTEGRATION_TREATED))
    # s07 is a control: period 2006 is t for the ATT(r,2006)'s and the base period of the 2007 cohort
    expected = [row.t == Date(2006) ? -1 / n_controls : row.g1 == Date(2006) ? 1 / n_controls : 0.0 for row in eachrow(treated_rows)]
    @test changes ≈ expected atol = 1e-12

    # The null space read from the sparse QR decomposition: Z N = 0, with as many columns as
    # the design lacks in rank
    Z = DiDInt.sparse([1.0 2.0 0.0 1.0; 2.0 4.0 0.0 0.5; 3.0 6.0 0.0 -1.0; 1.0 2.0 0.0 2.0])
    Zqr = qr(Z)
    N = DiDInt.sparse_qr_null_space(Zqr, 4)
    @test size(N) == (4, 2) && rank(N) == 2
    @test maximum(abs, Z * N) < 1e-12

    # Whatever order the sparse solver takes the columns in, a rank deficient design gives the
    # solution of taking them from left to right (regions first, then periods), with and
    # without the null space
    function left_to_right(panel, covariates; atol = 1e-8)
        data = DataFrame(region_71X9yTx = String.(panel.region), time_71X9yTx = string.(Date.(panel.year)),
                         outcome_71X9yTx = Float64.(panel.y))
        for cov in covariates; data[!, cov] = Float64.(panel[!, cov]); end
        demeaned = DiDInt.with_demeaned_columns(data, covariates)
        regions, times = sort(unique(data.region_71X9yTx)), sort(unique(data.time_71X9yTx))
        X = Matrix{Float64}(demeaned[:, DiDInt.demeaned_name.(covariates)])
        Z = hcat([X .* (data.region_71X9yTx .== r) for r in regions]..., [X .* (data.time_71X9yTx .== t) for t in times]...)
        Z_unit = Z ./ [norm(column) > 0 ? norm(column) : 1.0 for column in eachcol(Z)]'
        kept = Int[]
        for j in axes(Z, 2)
            left = isempty(kept) ? Z_unit[:, j] : Z_unit[:, j] - Z_unit[:, kept] * (Z_unit[:, kept] \ Z_unit[:, j])
            norm(left) > 1e-7 && push!(kept, j)
        end
        expected = zeros(size(Z, 2))
        expected[kept] = Z[:, kept] \ demeaned.demeaned_outcome_71X9yTx
        for null_space in (true, false)
            additive = DiDInt.estimate_additive_slopes(demeaned, DiDInt.demeaned_name.(covariates); null_space = null_space)
            @test additive.rank == length(kept) < additive.expected_rank
            @test [vec(additive.gamma_regions); vec(additive.gamma_times)] ≈ expected atol = atol
        end
        N = DiDInt.estimate_additive_slopes(demeaned, DiDInt.demeaned_name.(covariates)).null_space
        @test maximum(abs, Z * N) < 1e-8 && size(N, 2) == size(Z, 2) - length(kept)
    end
    left_to_right(with_z(INTEGRATION_PANEL.year), ["x1", "z"])
    left_to_right(with_z(2 .* INTEGRATION_PANEL.x1 .+ sin.(INTEGRATION_PANEL.year)), ["x1", "z", "x2"])
    left_to_right(with_z(ifelse.(INTEGRATION_PANEL.region .== "s07", 5.0, noise)), ["z", "x1"])
    small = INTEGRATION_PANEL[[i for g in groupby(INTEGRATION_PANEL, [:region, :year]) for i in parentindices(g)[1][1:2]], :]
    small = small[(small.region .<= "s05") .& (small.year .<= 2004), :]
    small.z, small.w = [2 * sin(12.9898 * i) for i in 1:nrow(small)], [cos(4.1 * i) for i in 1:nrow(small)]
    left_to_right(small, ["x1", "z", "w"])
    # ... also when two covariates are nearly collinear and there are few observations: the slopes
    # are then large, but the conversion must not make them any larger
    few = INTEGRATION_PANEL[[i for g in groupby(INTEGRATION_PANEL, [:region, :year]) for i in parentindices(g)[1][1:2]], :]
    few = few[few.year .<= 2003, :]
    few.z, few.w = [2 * sin(12.9898 * i) for i in 1:nrow(few)], few.x1 .+ [1e-4 * cos(4.1 * i) for i in 1:nrow(few)]
    left_to_right(few, ["w", "x1", "x2", "z"]; atol = 1e-2)

    # The expected rank allows for a panel that falls apart into groups of regions observed in
    # disjoint sets of periods: one rank less per covariate and group
    @test DiDInt.count_panel_components(["A", "A", "B", "B"], ["1", "2", "1", "2"]) == 1
    @test DiDInt.count_panel_components(["A", "A", "B", "C", "C"], ["1", "2", "2", "3", "4"]) == 2
    @test DiDInt.count_panel_components(["A", "B", "C"], ["1", "2", "3"]) == 3
    split_panel = filter(row -> (row.region <= "s06") == (row.year <= 2004), INTEGRATION_PANEL)
    @test isempty(rank_warnings(() -> first_stage_of(split_panel, "add", ["x1", "x2"])))
    _, split_fit = quiet_call(() -> first_stage_of(split_panel, "add", ["x1", "x2"]))
    @test isempty(split_fit.lambda_shifts)
end

@testset "The true jackknife re-estimates with its own pruning, without repeating warnings" begin
    # x3 is collinear with x1 within cells; each jackknife replicate drops it as the full
    # sample does, so the jackknife standard error is the one with x1 alone
    panel = copy(INTEGRATION_PANEL)
    panel.x3 = 2 .* panel.x1 .+ [sin(year + length(region)) for (region, year) in zip(panel.region, panel.year)]
    for ccc in ["hom", "time"]
        call(covariates) = () -> didint_table("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                                              ccc = ccc, agg = "cohort", covariates = covariates, truejack = true, nperm = 9, seed = 1234)
        @test length(dropped_warnings(call(["x1", "x3"]))) == 1
        with_x3 = quiet_call(call(["x1", "x3"]))
        only_x1 = quiet_call(call(["x1"]))
        @test with_x3.agg_att[1] ≈ only_x1.agg_att[1] rtol = 1e-9
        @test with_x3.jknifese_agg_att[1] ≈ only_x1.jknifese_agg_att[1] rtol = 1e-8
    end
end
