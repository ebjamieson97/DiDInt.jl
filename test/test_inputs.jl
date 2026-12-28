# Tests of input handling and of degenerate data: covariates without within-cell variation or
# collinear within a cell, treatment times outside the sample, period detection, duplicated
# treated regions, gvar columns, float-valued arguments, date formats and the argument shapes
# that didint_plot() accepts.
# The panel is test/data/didintpy_panel.csv (see test_integration.jl): 12 regions observed
# 2001-2008, s01 and s02 treated in 2004, s03 and s04 in 2006, s05 in 2007.

using Dates
using Statistics

const INPUT_TIMES = [INTEGRATION_COHORTS[r] for r in INTEGRATION_TREATED]

quiet_call(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

input_didint(data = INTEGRATION_PANEL; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, kwargs...) = quiet_call() do
    didint_table("y", "region", "year", data; treated_regions = treated_regions, treatment_times = treatment_times,
                 nperm = 9, seed = 1234, kwargs...)
end

@testset "A covariate that is constant within every cell changes nothing" begin
    # A covariate measured at the region-period level is absorbed by the cell dummies. Its
    # values here are ones whose within-cell demeaning is not exact in floating point, which
    # used to leave rounding noise for the slope regressions to fit.
    panel = copy(INTEGRATION_PANEL)
    cells = collect(enumerate(unique(zip(panel.region, panel.year))))
    unemp = Dict(cell => round(3 + 6 * abs(sin(12.9898 * i)), digits = 1) for (i, cell) in cells)
    income = Dict(cell => round(30000 + 30000 * abs(sin(78.233 * i)), digits = 2) for (i, cell) in cells)
    panel.unemp = [unemp[cell] for cell in zip(panel.region, panel.year)]
    panel.income = [income[cell] for cell in zip(panel.region, panel.year)]
    inexact(col) = any(any(!iszero, cell[!, col] .- mean(cell[!, col])) for cell in groupby(panel, [:region, :year]))
    @test inexact(:unemp) || inexact(:income)

    for ccc in ["hom", "region", "time", "add", "int"]
        without = input_didint(panel; ccc = ccc, agg = "rgt")
        @test input_didint(panel; ccc = ccc, agg = "rgt", covariates = ["unemp"]).att_rgt ≈ without.att_rgt atol = 1e-10
        @test input_didint(panel; ccc = ccc, agg = "rgt", covariates = ["unemp", "income"]).att_rgt ≈ without.att_rgt atol = 1e-10
        base = input_didint(panel; ccc = ccc, agg = "rgt", covariates = ["x1", "x2"])
        both = input_didint(panel; ccc = ccc, agg = "rgt", covariates = ["x1", "x2", "unemp", "income"])
        @test both.att_rgt ≈ base.att_rgt atol = 1e-10
        @test both.agg_att[1] ≈ base.agg_att[1] atol = 1e-10
    end

    # The estimates do not depend on edgecase either (two treated regions with different
    # treatment times and one control, so that every ATT(r,t) has a single control)
    trio = filter(row -> row.region in ["s01", "s03", "s06"], panel)
    for ccc in ["hom", "region", "time"]
        run(edgecase) = input_didint(trio; treated_regions = ["s01", "s03"], treatment_times = [2004, 2006], ccc = ccc, agg = "rgt",
                                     covariates = ["x1", "unemp"], edgecase = edgecase)
        @test run(true).att_rgt ≈ run(false).att_rgt atol = 1e-10
        @test all(!ismissing, run(true).se_att_rgt) && all(ismissing, run(false).se_att_rgt)
    end

    # Region-period level data (one observation per cell): no covariate has within-cell
    # variation, so every ccc gives the estimates without covariates
    aggregated = combine(groupby(INTEGRATION_PANEL, [:region, :year]), :y => mean => :y, :x1 => mean => :x1, :x2 => mean => :x2)
    without = input_didint(aggregated; agg = "cohort")
    for ccc in ["hom", "region", "time", "add", "int"]
        @test input_didint(aggregated; ccc = ccc, agg = "cohort", covariates = ["x1", "x2"]).att_cohort ≈ without.att_cohort atol = 1e-10
    end
end

@testset "ccc = int: covariates that are collinear with the intercept within a cell" begin
    # A factor covariate whose reference category does not occur in one cell: that cell's
    # dummies add up to one. One of them must be dropped there, so that adding a constant to
    # every outcome changes no estimate.
    panel = copy(INTEGRATION_PANEL)
    panel.cat = [["u", "v", "w"][1 + mod(i, 3)] for i in 1:nrow(panel)]
    in_cell = (panel.region .== "s06") .& (panel.year .== 2005)
    panel.cat[in_cell] = [["v", "w"][1 + mod(i, 2)] for i in 1:count(in_cell)]
    # The covariates kept in a cell: the pruning rule applied to the cell's centered covariates
    kept_in_cell(W) = DiDInt.prune_covariate_columns(W .- mean(W, dims = 1))[1]
    cell_dummies = Float64.(hcat(panel.cat[in_cell] .== "v", panel.cat[in_cell] .== "w"))
    @test kept_in_cell(cell_dummies) == [1]

    # Collinearity is recognized through the rounding error that centering leaves behind, with a
    # tolerance wide enough not to depend on the processor: three dummies that add up to one,
    # and a covariate that is another one plus a large constant. The covariate listed last is
    # the one dropped. Covariates that are not collinear are all kept.
    n_cell = count(in_cell)
    three_dummies = Float64.(hcat([mod(i, 3) == 0 for i in 1:n_cell], [mod(i, 3) == 1 for i in 1:n_cell], [mod(i, 3) == 2 for i in 1:n_cell]))
    @test kept_in_cell(three_dummies) == [1, 2]
    x1_cell = panel.x1[in_cell]
    @test kept_in_cell(hcat(x1_cell, 1000 .+ 3 .* x1_cell)) == [1]
    @test kept_in_cell(hcat(x1_cell, 1e6 .+ x1_cell ./ 7)) == [1]
    @test kept_in_cell(hcat(x1_cell, Float64.(panel.x2[in_cell]))) == [1, 2]
    @test kept_in_cell(hcat(x1_cell, x1_cell .^ 2)) == [1, 2]

    run(data) = input_didint(data; ccc = "int", agg = "rgt", covariates = ["cat"], ref = Dict("cat" => "u"))
    shifted = copy(panel)
    shifted.y = shifted.y .+ 100
    @test run(shifted).att_rgt ≈ run(panel).att_rgt atol = 1e-8

    # Numeric covariates with x2 an exact linear function of x1 plus a constant in one cell
    numeric = copy(INTEGRATION_PANEL)
    numeric.x2 = Float64.(numeric.x2)
    numeric.x2[in_cell] = 2 .+ 3 .* numeric.x1[in_cell]
    shifted = copy(numeric)
    shifted.y = shifted.y .+ 100
    run_numeric(data) = input_didint(data; ccc = "int", agg = "rgt", covariates = ["x1", "x2"])
    @test run_numeric(shifted).att_rgt ≈ run_numeric(numeric).att_rgt atol = 1e-8

    # A cell with as many observations as coefficients before the collinear dummy is dropped
    small = panel[.!in_cell .| (cumsum(in_cell) .<= 3), :]
    @test all(isfinite, run(small).att_rgt)
end

@testset "hc4 with weighted regressions and few controls" begin
    # The single treated row of an ATT(r,t) regression has leverage 1, which rounding can put
    # just above 1. Its HC4 standard error is NaN, as for HC2 and HC3, and nothing errors.
    controls = ["s06", "s07", "s08", "s09", "s10", "s11", "s12"]
    for n_controls in 2:7, weighting in ["both", "none"]
        data = filter(row -> row.region in vcat(INTEGRATION_TREATED, controls[1:n_controls]), INTEGRATION_PANEL)
        rgt = input_didint(data; hc = "hc4", weighting = weighting, agg = "rgt")
        @test all(isnan, rgt.se_att_rgt)
        @test isfinite(rgt.se_agg_att[1])
        @test isfinite(input_didint(data; hc = "hc4", weighting = weighting, agg = "cohort").se_agg_att[1])
    end
end

@testset "Treatment times outside the sample" begin
    # A region treated at or before the first period is treated throughout: it is neither a
    # treated region of the analysis nor a valid control, and its observations are dropped
    times = [2004, 2004, 2006, 2006, 2001]
    always_treated = input_didint(; treatment_times = times, agg = "rgt")
    without_s05 = input_didint(filter(row -> row.region != "s05", INTEGRATION_PANEL); treated_regions = INTEGRATION_TREATED[1:4],
                               treatment_times = times[1:4], agg = "rgt")
    @test isequal(always_treated, without_s05)
    as_control = input_didint(; treated_regions = INTEGRATION_TREATED[1:4], treatment_times = times[1:4], agg = "rgt")
    @test maximum(abs.(always_treated.att_rgt .- as_control.att_rgt)) > 1e-6
    @test_logs (:warn, r"treated at or before the first date") match_mode = :any didint("y", "region", "year", INTEGRATION_PANEL;
        treated_regions = INTEGRATION_TREATED, treatment_times = times, nperm = 9, seed = 1234)
    # The same through start_date
    windowed = input_didint(; start_date = 2005, agg = "rgt")
    @test Set(windowed.region) == Set(["s03", "s04", "s05"])
    @test isequal(windowed, input_didint(filter(row -> !(row.region in ["s01", "s02"]) && row.year >= 2005, INTEGRATION_PANEL);
                                         treated_regions = ["s03", "s04", "s05"], treatment_times = [2006, 2006, 2007], agg = "rgt"))

    # A region treated after the last date is untreated throughout and serves as a control
    dated = copy(INTEGRATION_PANEL)
    dated.date = Date.(dated.year)
    run_dated(regions, dates; kwargs...) = quiet_call() do
        didint_table("y", "region", "date", dated; treated_regions = regions, treatment_times = dates, nperm = 9, seed = 1234,
                     agg = "rgt", kwargs...)
    end
    dates = Date.(INPUT_TIMES)
    later = run_dated(INTEGRATION_TREATED, vcat(dates[1:4], Date(2008, 6, 1)))
    @test isequal(later, run_dated(INTEGRATION_TREATED[1:4], dates[1:4]))
    @test !("s05" in later.region)
    @test_logs (:warn, r"treated after the last date") match_mode = :any didint("y", "region", "date", dated;
        treated_regions = INTEGRATION_TREATED, treatment_times = vcat(dates[1:4], Date(2008, 6, 1)), nperm = 9, seed = 1234)

    # No treated region within the sample
    @test_throws r"None of the treated regions" input_didint(; treated_regions = ["s01"], treatment_times = [2001])
end

@testset "Treatment times inside the last period" begin
    # Monthly data in yearly periods: observations from a treatment time inside the last year on
    # are in a period of their own, for every region, as if they were from the next year
    monthly = DataFrame([(region = r, date = Date(year, month), y = sin(37.0 * i + 5 * year + month) / 10, x = cos(11.0 * i * month + year))
                         for (i, r) in enumerate(["a", "b", "c", "d", "e", "f"]) for year in 2001:2004 for month in 1:12])
    monthly.y .+= (monthly.region .== "a") .& (monthly.date .>= Date(2004, 10))
    yearly = copy(monthly)
    yearly.date = [date >= Date(2004, 10) ? 2005 : year(date) for date in monthly.date]
    for ccc in ["hom", "int"], kwargs in [(agg = "rgt",), (agg = "cohort", notyet = true)]
        run(data, times; freq = nothing) = quiet_call() do
            didint_table("y", "region", "date", data; treated_regions = ["a", "b"], treatment_times = times, covariates = ["x"],
                         ccc = ccc, freq = freq, nperm = 9, seed = 1, kwargs...)
        end
        # (apart from the last date of the data)
        dated, relabelled = run(monthly, [Date(2004, 10), Date(2003, 1)]; freq = "year"), run(yearly, [2005, 2003])
        @test isequal(select(dated, Not(:end_date)), select(relabelled, Not(:end_date)))
        @test dated.end_date[1] == "2004" && relabelled.end_date[1] == "2005"
    end
    effect = quiet_call(() -> didint("y", "region", "date", monthly; treated_regions = "a", treatment_times = Date(2004, 10), freq = "year", nperm = 5))
    @test 0.8 < effect.agg.att[1] < 1.2

    # Two dates that the automatic period length puts in one period
    two = DataFrame(region = repeat(["a", "b", "c"], inner = 4), date = repeat([Date(2020, 1, 1), Date(2020, 1, 11)], 6),
                    y = [1.0, 5, 2, 6, 0, 1, 1, 2, 3, 3, 4, 4])
    result = quiet_call(() -> didint("y", "region", "date", two; treated_regions = "a", treatment_times = Date(2020, 1, 11), nperm = 5))
    @test result.agg.att[1] ≈ 3.5
end

@testset "Categories do not depend on the order of the rows" begin
    # Four categories, not all of them in every cell, so that under "int" cells drop some
    panel = copy(INTEGRATION_PANEL)
    panel.cat = [["w", "a", "m", "e"][1 + mod(i * i + div(i, 7), 4)] for i in 1:nrow(panel)]
    for ccc in ["hom", "int"], ref in [nothing, Dict("cat" => "m")]
        run(data) = input_didint(data; ccc = ccc, agg = "rgt", covariates = ["cat", "x1"], ref = ref).att_rgt
        original = run(panel)
        for first_category in ["w", "a", "m", "e"]
            @test run(sort(panel, order(:cat, by = c -> c != first_category))) ≈ original atol = 1e-9
        end
        reversed = run(reverse(panel))
        @test reversed ≈ original atol = 1e-9
    end
    _, names = DiDInt.process_covariates(["cat"], copy(panel), nothing, nothing)
    @test names == ["cat_e", "cat_m", "cat_w"]
    _, names = DiDInt.process_covariates(["cat"], copy(panel), Dict("cat" => "m"), nothing)
    @test names == ["cat_a", "cat_e", "cat_w"]
end

@testset "Automatic period length" begin
    years(values) = Date.(values)
    @test DiDInt.get_max_period(years(2001:2008)) == Year(1)
    @test DiDInt.get_max_period(years([2001, 2003, 2005, 2007])) == Year(2)
    @test DiDInt.get_max_period(years([1995, 2000, 2005, 2010])) == Year(5)      # gaps of 1826, 1827, 1826 days
    @test DiDInt.get_max_period(years([1990, 2000, 2010, 2020])) == Year(10)
    @test DiDInt.get_max_period(years([2001, 2007, 2013])) == Year(6)
    @test DiDInt.get_max_period(years([1999, 2006, 2013])) == Year(7)
    @test DiDInt.get_max_period(years([1896, 1900, 1904])) == Year(4)            # 1900 is not a leap year
    @test DiDInt.get_max_period([Date(2001, 1, 1), Date(2002, 2, 5)]) == Year(2)  # 400 days: rounded up
    @test DiDInt.get_max_period([Date(2001, 1, 1), Date(2001, 2, 1), Date(2001, 3, 1)]) == Month(1)
    @test DiDInt.get_max_period([Date(2001, 1, 1), Date(2001, 1, 8)]) == Week(1)

    # Five-yearly data gives the estimates of the yearly data it was relabelled from
    relabel(year) = 2001 + 5 * (year - 2001)
    spaced = transform(INTEGRATION_PANEL, :year => ByRow(relabel) => :year)
    yearly = input_didint(; agg = "rgt")
    five_yearly = quiet_call() do
        didint("y", "region", "year", spaced; treated_regions = INTEGRATION_TREATED, treatment_times = relabel.(INPUT_TIMES),
               agg = "rgt", nperm = 9, seed = 1234)
    end
    @test five_yearly.specs.period == "5 years"
    @test five_yearly.sub.att ≈ yearly.att_rgt atol = 1e-10
end

@testset "A treated region can only be listed once" begin
    @test_throws r"listed more than once" input_didint(; treated_regions = vcat(INTEGRATION_TREATED, "s01"), treatment_times = vcat(INPUT_TIMES, 2004))
    @test_throws r"listed more than once" input_didint(; treated_regions = vcat(INTEGRATION_TREATED, "s01"), treatment_times = vcat(INPUT_TIMES, 2005))
    @test_throws r"same length" input_didint(; treated_regions = INTEGRATION_TREATED, treatment_times = [2004, 2006])

    # A gvar column that is not constant within a region
    panel = copy(INTEGRATION_PANEL)
    panel.gvar = [get(INTEGRATION_COHORTS, r, 0) for r in panel.region]
    panel.gvar[findfirst(panel.region .== "s01")] = 2005
    @test_throws r"more than one value in the 'gvar' column" input_didint(panel; gvar = "gvar", treated_regions = nothing, treatment_times = nothing)
end

@testset "gvar columns: dates, and rows with a missing region" begin
    reference = input_didint(; agg = "rgt")

    # A Date time column with a Date gvar column that is missing for never-treated regions
    panel = copy(INTEGRATION_PANEL)
    panel.date = Date.(panel.year)
    panel.gdate = [haskey(INTEGRATION_COHORTS, r) ? Date(INTEGRATION_COHORTS[r]) : missing for r in panel.region]
    dated = quiet_call() do
        didint_table("y", "region", "date", panel; gvar = "gdate", agg = "rgt", nperm = 9, seed = 1234)
    end
    @test dated.att_rgt ≈ reference.att_rgt atol = 1e-10

    # Rows with a missing region are dropped, with gvar as with treated_regions
    panel = allowmissing(copy(INTEGRATION_PANEL))
    panel.gvar = [get(INTEGRATION_COHORTS, r, 0) for r in panel.region]
    kept = trues(nrow(panel))
    kept[1:17:end] .= false
    panel.region[.!kept] .= missing
    with_gvar = input_didint(panel; gvar = "gvar", treated_regions = nothing, treatment_times = nothing, agg = "rgt")
    @test with_gvar.att_rgt ≈ input_didint(INTEGRATION_PANEL[kept, :]; agg = "rgt").att_rgt atol = 1e-10
end

@testset "Numbers given as floats, and date formats" begin
    reference = input_didint(; agg = "cohort", hc = "hc1")
    @test isequal(input_didint(; agg = "cohort", hc = 1.0), reference)
    @test isequal(input_didint(; agg = "cohort", hc = 1), reference)
    @test isequal(input_didint(; agg = "cohort", freq = "year", freq_multiplier = 1.0), reference)
    @test isequal(input_didint(; agg = "cohort", start_date = 2001.0, end_date = 2008.0), reference)
    @test_throws r"freq_multiplier" input_didint(; agg = "cohort", freq = "year", freq_multiplier = 0)
    @test_throws r"'hc' must be one of" input_didint(; agg = "cohort", hc = 7)

    # Date formats are not case sensitive, and an unrecognized one is an error
    panel = copy(INTEGRATION_PANEL)
    panel.date = Date.(panel.year)
    run_dated(date_format) = quiet_call() do
        didint("y", "region", "date", panel; treated_regions = INTEGRATION_TREATED, treatment_times = Date.(INPUT_TIMES),
               agg = "cohort", nperm = 9, seed = 1234, freq = "year", date_format = date_format)
    end
    lower = run_dated("yyyy-mm-dd")
    @test lower.specs.start_date == "2001-01-01" && lower.specs.end_date == "2008-01-01"
    @test isequal(run_dated("YYYY-MM-DD").table, lower.table)
    @test_throws r"date_format" run_dated("garbage")

    # String dates in the data and in treatment_times
    panel.text = string.(panel.year) .* "/06/15"
    text = quiet_call() do
        didint_table("y", "region", "text", panel; treated_regions = INTEGRATION_TREATED, treatment_times = string.(INPUT_TIMES) .* "/01/01",
                     date_format = "yyyy/mm/dd", freq = "year", agg = "cohort", nperm = 9, seed = 1234)
    end
    @test text.att_cohort ≈ reference.att_cohort atol = 1e-10
end

@testset "didint_plot() accepts the argument shapes that didint() accepts" begin
    plot(; kwargs...) = quiet_call() do
        DiDInt.didint_plot("y", "region", "year", INTEGRATION_PANEL; kwargs...)
    end
    covariates = ["x1", "x2"]
    for plot_type in ["all", "event"]
        vectors = plot(treated_regions = ["s01", "s02"], treatment_times = [2004, 2004], plot_type = plot_type, covariates = covariates)

        # A single treatment time for several treated regions, and a single treated region
        @test same_plot(plot(treated_regions = ["s01", "s02"], treatment_times = 2004, plot_type = plot_type, covariates = covariates), vectors)
        single = plot(treated_regions = "s01", treatment_times = 2004, plot_type = plot_type, covariates = covariates)
        @test same_plot(single, plot(treated_regions = ["s01"], treatment_times = [2004], plot_type = plot_type, covariates = covariates))

        # Covariates as symbols, or as a single name
        @test same_plot(plot(treated_regions = ["s01", "s02"], treatment_times = 2004, plot_type = plot_type, covariates = [:x1, :x2]), vectors)
        @test same_plot(plot(treated_regions = "s01", treatment_times = 2004, plot_type = plot_type, covariates = :x1),
                        plot(treated_regions = "s01", treatment_times = 2004, plot_type = plot_type, covariates = "x1"))

        @test_throws r"same length" plot(treated_regions = ["s01", "s02", "s03"], treatment_times = [2004, 2006], plot_type = plot_type)
        @test_throws r"listed more than once" plot(treated_regions = ["s01", "s01"], treatment_times = [2004, 2004], plot_type = plot_type)
    end
    @test_throws r"not a valid 'ccc' option" plot(treated_regions = ["s01"], treatment_times = 2004, ccc = "homm")

    # The caller's data is left as it was
    data = copy(INTEGRATION_PANEL)
    plot_data = quiet_call() do
        DiDInt.didint_plot("y", "region", "year", data; treated_regions = ["s01", "s02"], treatment_times = 2004, covariates = covariates)
    end
    result = input_didint(data; covariates = covariates)
    @test isequal(data, INTEGRATION_PANEL) && names(data) == names(INTEGRATION_PANEL)
end

@testset "Randomization inference needs every region's long difference; jackknife with a single-region cohort" begin
    # s1 is the only region treated in 2003 and is not observed in 2006. That period only
    # matters for the 2005 cohort, where s1 could not stand in as a treated region: the
    # randomization inference is not performed.
    cohorts = Dict("s1" => 2003, "s3" => 2005)
    data = small_panel(cohorts = cohorts, effect = 1.0, noise = 0.3)
    gap = filter(row -> !(row.region == "s1" && row.year == 2006), data)
    @test !ismissing(quiet_didint(data, cohorts; agg = "cohort").ri_pval_agg_att[1])
    with_gap = quiet_didint(gap, cohorts; agg = "cohort")
    @test all(ismissing, with_gap.ri_pval_att_cohort) && ismissing(with_gap.ri_pval_agg_att[1]) && ismissing(with_gap.nperm[1])

    # The kernel p-value falls back to the ordinary one when the placebo estimates do not vary,
    # also when their standard deviation is only zero up to rounding
    @test DiDInt.ri_pvalue_kernel([0.2, 0.2, 0.2], 0.5) == (1 + 0) / (3 + 1)
    @test DiDInt.ri_pvalue_kernel(fill(0.1 + 0.2, 10), 0.3) == 1.0
    # A p-value needs a finite estimate
    @test ismissing(DiDInt.ri_pvalue([0.1, -0.2], NaN)) && ismissing(DiDInt.ri_pvalue_kernel([0.1, -0.2, 0.3], NaN))

    # Deleting the only treated region of a cohort leaves that cohort's ATT undefined, so it has
    # no jackknife SE, and the aggregate is defined over the other cohorts: its jackknife SE is
    # reported. Neither gives a warning.
    cohorts = Dict("s1" => 2003, "s2" => 2003, "s3" => 2005)
    data = small_panel(cohorts = cohorts, effect = 1.0, noise = 0.3)
    # Messages of the warnings that a call raises
    function warning_messages(f)
        logger = Test.TestLogger(min_level = Base.CoreLogging.Warn)
        Base.CoreLogging.with_logger(f, logger)
        return [string(record.message) for record in logger.logs]
    end
    mentions_jackknife(messages) = any(m -> occursin("jackknife", lowercase(m)), messages)
    for agg in ["cohort", "simple", "time", "calendar"]
        messages = warning_messages(() -> didint("y", "region", "year", data; treated_regions = ["s1", "s2", "s3"],
                                                 treatment_times = [2003, 2003, 2005], agg = agg, nperm = 399, seed = 1234))
        @test !mentions_jackknife(messages)
    end
    result = quiet_didint(data, cohorts; agg = "cohort")
    @test !ismissing(result.jknifese_att_cohort[1]) && ismissing(result.jknifese_att_cohort[2])
    @test !ismissing(result.jknifese_agg_att[1]) && !ismissing(result.jknifepval_agg_att[1])

    # The same for a policy with a single treated region and the pooled ATT across policies
    policies = ["A", "A", "B"]
    messages = warning_messages(() -> didint("y", "region", "year", data; treated_regions = ["s1", "s2", "s3"],
                                             treatment_times = [2003, 2003, 2005], treated_policies = policies, agg = "policy",
                                             combine_policies = true, nperm = 399, seed = 1234))
    @test !mentions_jackknife(messages)
    pooled = quiet_didint(data, cohorts; treated_policies = policies, agg = "policy", combine_policies = true)
    @test !ismissing(pooled.jknifese_att_p[1]) && ismissing(pooled.jknifese_att_p[2])
    @test !ismissing(pooled.jknifese_att_pool[1])
end

@testset "a date range with a single period of the length asked for is a clear error" begin
    panel = DataFrame(region = repeat(["A", "B", "C"], inner = 12), year = repeat(2001:2004, 9), y = sin.(1:36))
    for command in (didint, didint_plot)
        @test_throws "only one period between 2002 and 2003" command("y", "region", "year", panel;
            treated_regions = "A", treatment_times = 2003, start_date = 2002, end_date = 2003, freq = "year", freq_multiplier = 5)
        @test_throws "at least two different dates" command("y", "region", "year", panel;
            treated_regions = "A", treatment_times = 2003, start_date = 2002, end_date = 2002, freq = "year")
        @test_throws "at least two different dates" command("y", "region", "year", panel[panel.year .== 2002, :];
            treated_regions = "A", treatment_times = 2003, freq = "year")
    end
end

@testset "Dates outside the range used, regions not in the data and regions treated late" begin
    rng = Xoshiro(1)
    yearly = DataFrame([(region = r, year = t, y = randn(rng)) for r in ["A", "B", "C", "D"] for t in vcat(1990, 2000:2006) for _ in 1:3])
    recent = yearly[yearly.year .>= 2000, :]
    run(data, regions, times; kwargs...) = quiet_call() do
        didint("y", "region", "year", data; treated_regions = regions, treatment_times = times, nperm = 9, seed = 1, kwargs...)
    end
    reference = run(recent, ["A", "B"], [2002, 2004])

    # A date before start_date does not change the automatic period length
    result = run(yearly, ["A", "B"], [2002, 2004]; start_date = 2000)
    @test isequal(DataFrame(result), DataFrame(reference))
    plotted = quiet_call(() -> didint_plot("y", "region", "year", yearly; treated_regions = ["A", "B"], treatment_times = [2002, 2004], start_date = 2000))
    @test plotted.specs.period_labels == string.(2000:2006)

    # Regions treated after the last date are controls, whatever notyet and end_date
    for notyet in [false, true]
        only_a_b = run(recent, ["A", "B"], [2002, 2004]; notyet = notyet)
        all_listed = run(recent, ["A", "B", "C", "D"], [2002, 2004, 2010, 2011]; notyet = notyet)
        @test all_listed.agg.att == only_a_b.agg.att
        @test run(recent, ["A", "B", "C"], [2002, 2004, 2008]; notyet = notyet, end_date = 2010).agg.att == only_a_b.agg.att
    end
    @test_throws "No control regions were found" run(recent, ["A", "B", "C", "D"], [2002, 2004, 2005, 2006])
    # and one treated before the first date is dropped, also with an earlier start_date
    @test run(recent, ["A", "B"], [1997, 2003]; start_date = 1995).agg.att ≈ run(recent[recent.region .!= "A", :], "B", 2003).agg.att

    # A listed region that is not in the data does not move the observations of the others
    monthly = DataFrame([(region = r, year = Date(y, m), y = randn(rng)) for r in ["A", "B", "C", "D"] for y in 2000:2005 for m in 1:12])
    monthly.policy = ifelse.(monthly.region .== "A", "p", "q")
    times = [Date(2002), Date(2004), Date(2003, 7)]
    expected = run(monthly, ["A", "B"], times[1:2]; freq = "year")
    @test run(monthly, ["A", "B", "ZZ"], times; freq = "year").agg.att == expected.agg.att
    @test run(monthly, ["A", "B", "ZZ"], times; freq = "year", agg = "policy", pvar = "policy").agg.att ==
          run(monthly, ["A", "B"], times[1:2]; freq = "year", agg = "policy", pvar = "policy").agg.att

    # The dates of the results are those of the data, not of the extra period or the grid
    late = run(monthly, ["A", "B"], [Date(2002), Date(2005, 7)]; freq = "year")
    @test (late.specs.start_date, late.specs.end_date) == ("2000", "2005")
    late = run(monthly, ["A", "B"], [Date(2002), Date(2005, 7)]; freq = "year", date_format = "yyyy-mm-dd")
    @test (late.specs.start_date, late.specs.end_date) == ("2000-01-01", "2005-12-01")
end

@testset "Treated regions that enter no estimate" begin
    # s05 (treated in 2007) is not observed in 2006, the period before its treatment
    panel = filter(row -> !(row.region == "s05" && row.year == 2006), INTEGRATION_PANEL)
    without = filter(row -> row.region != "s05", INTEGRATION_PANEL)
    keep = INTEGRATION_TREATED .!= "s05"
    for ccc in ["hom", "int"]
        run(data, regions, times; kwargs...) = input_didint(data; treated_regions = regions, treatment_times = times, ccc = ccc,
                                                           covariates = ["x1"], kwargs...)
        # left out of everything, the first stage and the randomization inference included
        @test isequal(run(panel, INTEGRATION_TREATED, INPUT_TIMES), run(without, INTEGRATION_TREATED[keep], INPUT_TIMES[keep]))
        # a control for the earlier cohorts: it stays, and randomization inference is not possible
        notyet = run(panel, INTEGRATION_TREATED, INPUT_TIMES; notyet = true)
        @test !ismissing(notyet.agg_att[1]) && ismissing(notyet.ri_pval_agg_att[1])
    end
    # Without never-treated regions the last cohort has no ATT(r,t) for lack of controls: it is
    # still a control for the others, and randomization inference is possible
    all_treated = filter(row -> row.region in INTEGRATION_TREATED, INTEGRATION_PANEL)
    @test !ismissing(input_didint(all_treated; notyet = true).ri_pval_agg_att[1])
    @test_logs (:warn, r"left out of the analysis: s05") match_mode = :any didint("y", "region", "year", panel;
        treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, nperm = 5)
    plotted(data, regions, times) = quiet_call(() -> didint_plot("y", "region", "year", data; treated_regions = regions, treatment_times = times, covariates = ["x1"]))
    @test same_plot(plotted(panel, INTEGRATION_TREATED, INPUT_TIMES), plotted(without, INTEGRATION_TREATED[keep], INPUT_TIMES[keep]))
end

@testset "Infinite values, fractional years, reference categories and names" begin
    panel = copy(INTEGRATION_PANEL)
    panel.year = Float64.(panel.year)
    for column in ["y", "x1", "year"]
        infinite, missing_value = copy(panel), allowmissing(panel)
        infinite[3, column] = -Inf
        missing_value[3, column] = missing
        @test isequal(input_didint(infinite; covariates = ["x1"]), input_didint(missing_value; covariates = ["x1"]))
    end
    infinite = copy(panel)
    infinite.y[3] = Inf
    @test_logs (:warn, r"infinite values in the 'outcome' column") match_mode = :any didint("y", "region", "year", infinite;
        treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, nperm = 5)
    @test infinite.y[3] == Inf    # the user's data are not changed

    # Never-treated regions coded as infinite in gvar
    panel.g = [Float64(get(INTEGRATION_COHORTS, r, Inf)) for r in panel.region]
    by_gvar = quiet_call(() -> didint("y", "region", "year", panel; gvar = "g", nperm = 5, seed = 1))
    @test by_gvar.agg.att ≈ quiet_call(() -> didint("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, nperm = 5)).agg.att
    panel.g .= 0.0
    @test_throws "No treated regions were found" didint("y", "region", "year", panel; gvar = "g")

    # Fractional years
    fractional = copy(panel)
    fractional.year[1] += 0.75
    @test_throws "fractional years in the 'time' column" input_didint(fractional)
    @test_throws "fractional years in the treatment times" input_didint(panel; treatment_times = INPUT_TIMES .+ 0.5)
    @test_throws "fractional years in 'start_date'" input_didint(panel; start_date = 2001.5)
    @test_throws "cannot contain missing or infinite" input_didint(panel; treatment_times = [fill(Inf, 1); INPUT_TIMES[2:end]])

    # ref
    panel.cat = [["a", "b", "c"][1 + mod(i * i, 3)] for i in 1:nrow(panel)]
    @test_throws "not one of the 'covariates'" input_didint(panel; covariates = ["cat"], ref = Dict("Cat" => "b"))
    @test_throws "not a categorical covariate" input_didint(panel; covariates = ["cat", "x1"], ref = Dict("x1" => "b"))

    # A dummy with the name of another covariate
    panel.cat_b, panel.other = panel.x2, panel.x2
    for covariates in [["cat_b", "cat"], ["cat", "cat_b"]]
        renamed = replace(covariates, "cat_b" => "other")
        @test input_didint(panel; covariates = covariates).agg_att[1] ≈ input_didint(panel; covariates = renamed).agg_att[1]
    end

    # Regions stored as 1.0, 2.0, ... and given as integers
    panel.region = [Float64(parse(Int, r[2:end])) for r in panel.region]
    treated = parse.(Int, chop.(INTEGRATION_TREATED, head = 1, tail = 0))
    @test input_didint(panel; treated_regions = treated).agg_att[1] ≈ input_didint(panel; treated_regions = Float64.(treated)).agg_att[1]
    @test input_didint(panel; treated_regions = treated, agg = "policy", treated_policies = "p").att_p ==
          input_didint(panel; treated_regions = Float64.(treated), agg = "policy", treated_policies = "p").att_p

    @test_throws "The data have no rows" input_didint(panel[1:0, :])
    empty = allowmissing(panel)
    empty.y .= missing
    @test_throws "No observations are left" input_didint(empty)
end

@testset "Categorical covariates: factor, order of the levels, blank text, a single category" begin
    panel = copy(INTEGRATION_PANEL)
    code = [mod(i * i + i ÷ 7, 4) for i in 1:nrow(panel)]
    panel.code = [2, 10, 1, 3][1 .+ code]                        # sorted as numbers: 1, 2, 3, 10
    panel.letter = ["b", "d", "a", "c"][1 .+ code]               # the same categories in the same order
    panel.code_float, panel.flag, panel.flag_text = Float64.(panel.code), code .== 1, string.(code .== 1)
    names_of(covariates, ref, factor) = DiDInt.process_covariates(covariates, copy(panel), ref, factor)[2]
    @test names_of(["code"], nothing, ["code"]) == ["code_2", "code_3", "code_10"]
    @test names_of(["code_float"], Dict("code_float" => 3), "code_float") == ["code_float_1", "code_float_2", "code_float_10"]
    @test names_of(["flag"], nothing, ["flag"]) == ["flag_not_0"]
    @test names_of(["code"], nothing, nothing) == ["code"]
    for ccc in ["hom", "int", "add"]
        run(data; kwargs...) = input_didint(data; ccc = ccc, agg = "rgt", kwargs...)
        expected = run(panel; covariates = ["letter", "x1"])
        @test isequal(run(panel; covariates = ["code", "x1"], factor = "code"), expected)
        @test isequal(run(panel; covariates = [:code_float, :x1], factor = [:code_float]), expected)
        @test isequal(run(panel; covariates = ["code", "x1"], factor = ["code"], ref = Dict("code" => "3")),
                      run(panel; covariates = ["letter", "x1"], ref = Dict("letter" => "c")))
        @test isequal(run(panel; covariates = "flag", factor = "flag"), run(panel; covariates = "flag_text"))
    end
    plotted(; kwargs...) = quiet_call(() -> didint_plot("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED,
                                                        treatment_times = INPUT_TIMES, kwargs...))
    @test isequal(plotted(covariates = "code", factor = "code").integrated2, plotted(covariates = "letter").integrated2)
    @test_logs (:warn, r"'factor' contains 'cod', which is not one of the 'covariates'. It is ignored") match_mode = :any didint("y", "region", "year", panel;
        treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, covariates = "code", factor = "cod", nperm = 5)
    @test isequal(input_didint(panel; covariates = "code", factor = "cod"), input_didint(panel; covariates = "code"))
    @test_throws "Reference category '7' not found" input_didint(panel; covariates = "code", factor = "code", ref = Dict("code" => 7))

    # The levels of a categorical array decide the order
    panel.levels = DiDInt.CategoricalArrays.categorical(panel.letter; levels = ["c", "a", "d", "b", "unused"])
    @test names_of(["levels"], nothing, nothing) == ["levels_a", "levels_d", "levels_b"]
    panel.renamed = [Dict("c" => "p", "a" => "q", "d" => "r", "b" => "s")[letter] for letter in panel.letter]
    @test isequal(input_didint(panel; covariates = "levels"), input_didint(panel; covariates = "renamed"))

    # Blank text is missing, in strings and in categorical arrays; the user's data are not changed
    without = allowmissing(panel)
    without.letter[[3, 8]] .= missing
    blank = allowmissing(panel)
    blank.letter[[3, 8]] = ["", "  "]
    blank.levels = DiDInt.CategoricalArrays.categorical(blank.letter)
    expected = input_didint(without; covariates = "letter")
    @test isequal(input_didint(blank; covariates = "letter"), expected)
    @test isequal(input_didint(blank; covariates = "levels"), expected)
    @test blank.letter[3] == "" && blank.levels[8] == "  "
    call(data; kwargs...) = didint("y", "region", "year", data; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, nperm = 5, seed = 1, kwargs...)
    @test_logs (:warn, r"blank text in the 'letter' column") (:warn, r"missing values in the 'letter' column") match_mode = :any call(blank; covariates = "letter")

    # A covariate with a single category is left out
    panel.one, panel.number_one = fill("a", nrow(panel)), fill(1, nrow(panel))
    @test_logs (:warn, r"only one category and are left out: one, number_one") match_mode = :any call(panel; covariates = ["one", "x1", "number_one"], factor = "number_one")
    result = quiet_call(() -> call(panel; covariates = ["one", "x1"]))
    @test result.specs.covariates == ["x1"]
    @test isequal(DataFrame(result), DataFrame(quiet_call(() -> call(panel; covariates = "x1"))))
    result = quiet_call(() -> call(panel; covariates = "one", ref = Dict("one" => "a")))
    @test isempty(result.specs.covariates) && isequal(DataFrame(result), DataFrame(quiet_call(() -> call(panel))))
end

@testset "Edge case standard errors where a covariate fits a cell exactly" begin
    x = [0, 1, 0, 1, 1, 0]
    data = DataFrame(region = repeat(["A", "B"], inner = 12), year = repeat([2000, 2001], inner = 6, outer = 2), x = repeat(x, 4),
                     y = Float64.([0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0]))    # y = 1 - x in (B, 2000)
    run(data, ccc) = input_didint(data; treated_regions = "A", treatment_times = 2001, covariates = "x", ccc = ccc, edgecase = true).se_agg_att[1]
    @test ismissing(run(data, "int"))
    data.x[(data.region .== "B") .& (data.year .== 2001)] .= 0
    for constant in [1.0, 0.3, 1 / 3]
        data.y[(data.region .== "B") .& (data.year .== 2000)] .= constant
        @test ismissing(run(data, "region"))
    end
    # A small but genuine variance still counts
    data.y[(data.region .== "B") .& (data.year .== 2000)] = 1 .+ 1e-6 .* [1, 2, 0, 4, 1, 3]
    @test run(data, "region") > 0
end

@testset "Covariates with the names of internal columns, and repeated names" begin
    panel = copy(INTEGRATION_PANEL)
    for name in ["outcome", "demeaned_outcome", "date", "outcome_mean", "lambda", "n", "slope"]
        panel[!, name] = panel.x1
    end
    renamed = rename(select(panel, [:region, :year, :y, :x1]), :y => :response, :x1 => :y)
    call(data, outcome, covariates, ccc; kwargs...) = quiet_call(() -> didint(outcome, "region", "year", data; treated_regions = INTEGRATION_TREATED,
        treatment_times = INPUT_TIMES, covariates = covariates, ccc = ccc, nperm = 5, seed = 1, kwargs...))
    for ccc in ["hom", "time", "region", "add", "int"]
        expected = DataFrame(call(panel, "y", "x1", ccc))
        for name in ["outcome", "demeaned_outcome", "date", "outcome_mean", "lambda", "n", "slope"]
            @test isequal(DataFrame(call(panel, "y", name, ccc)), expected)
        end
        @test isequal(DataFrame(call(renamed, "response", "y", ccc)), expected)
        twice = call(panel, "y", ["x1", "x1"], ccc)
        @test isequal(DataFrame(twice), expected) && twice.specs.covariates == ["x1"]
    end
    lambdas(name) = quiet_call(() -> didint_plot("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED,
                                                 treatment_times = INPUT_TIMES, covariates = name, plot_type = "conditional")).conditional
    @test isequal(lambdas("outcome"), lambdas("x1"))
end

@testset "A ccc option given twice is used once" begin
    plotted(ccc) = quiet_call(() -> didint_plot("y", "region", "year", INTEGRATION_PANEL; treated_regions = INTEGRATION_TREATED,
                                                treatment_times = INPUT_TIMES, covariates = "x1", ccc = ccc))
    @test same_plot(plotted(["hom", "HOM", "int", "hom"]), plotted(["hom", "int"]))
    @test same_plot(plotted(["all", "all"]), plotted("all"))
end

@testset "Date strings: other string types, and months with one or two digits" begin
    panel = copy(INTEGRATION_PANEL)
    call(data, times; kwargs...) = quiet_call(() -> didint("y", "region", "when", data; treated_regions = INTEGRATION_TREATED,
                                                           treatment_times = times, nperm = 5, seed = 1, kwargs...))
    # A string type other than String, as CSV.jl uses for short strings
    dates = ["01/01/$year" for year in panel.year]
    panel.when = dates
    expected = DataFrame(call(panel, ["01/01/$t" for t in INPUT_TIMES]; date_format = "dd/mm/yyyy"))
    panel.when = [SubString(date) for date in dates]
    @test isequal(DataFrame(call(panel, [SubString("01/01/$t") for t in INPUT_TIMES]; date_format = "dd/mm/yyyy")), expected)

    # Years as the months from August 2001 on: 2001m8, 2001m9, 2001m10, ...
    month(year) = Date(2001, 8, 1) + Month(year - 2001)
    text(year) = "$(Dates.year(month(year)))m$(Dates.month(month(year)))"
    panel.when = month.(panel.year)
    expected = call(panel, month.(INPUT_TIMES))
    panel.when = text.(panel.year)
    @test length(unique(length.(panel.when))) == 2
    result = call(panel, text.(INPUT_TIMES); date_format = "yyyym00")
    @test isequal(result.agg, expected.agg) && result.sub.att == expected.sub.att
    panel.when[1] = "2001"
    @test_throws "every date must look like 2001m9 or 2001m12, but found 2001 in the 'time' column" call(panel, text.(INPUT_TIMES); date_format = "yyyym00")
end

@testset "Month-end dates give periods that end with the month" begin
    panel = copy(INTEGRATION_PANEL)
    for (first_month, step) in [(Date(2001, 6, 1), 3), (Date(2001, 2, 1), 1), (Date(2001, 4, 1), 1), (Date(2001, 2, 1), 12), (Date(2000, 11, 1), 6)]
        starts(year) = first_month + Month(step * (year - 2001))
        ends(year) = lastdayofmonth(starts(year))
        for (freq, freq_multiplier) in [(nothing, 1), ("month", step)], use in [identity, date -> date - Day(9)]
            call(date, use) = quiet_call(() -> didint("y", "region", "when", transform(panel, :year => ByRow(date) => :when);
                treated_regions = INTEGRATION_TREATED, treatment_times = use.(date.(INPUT_TIMES)), covariates = "x1", freq = freq,
                freq_multiplier = freq_multiplier, agg = "rgt", nperm = 5, seed = 1))
            by_start, by_end = call(starts, identity), call(ends, use)
            @test isequal(by_end.agg, by_start.agg)
            @test isequal(by_end.sub.att, by_start.sub.att)
            @test by_end.specs.period == by_start.specs.period || isnothing(freq)
        end
        # The period dates are the dates in the data
        plotted = quiet_call(() -> didint_plot("y", "region", "when", transform(panel, :year => ByRow(ends) => :when);
            treated_regions = INTEGRATION_TREATED, treatment_times = ends.(INPUT_TIMES), freq = "month", freq_multiplier = step, plot_type = "conditional"))
        @test sort(unique(plotted.conditional.time)) == sort(unique(Dates.format.(ends.(panel.year), "yyyy/mm/dd")))
    end
    # Other dates keep the day of the first date
    grid, _ = DiDInt.period_grid([Date(2001, 6, 30), Date(2001, 7, 30)], Month(1), Date(2001, 6, 30), Date(2001, 8, 31))
    @test grid == [Date(2001, 6, 30), Date(2001, 7, 30), Date(2001, 8, 30)]
end

@testset "Two treatment times within one period" begin
    monthly = DataFrame([(region = r, date = date) for r in ["a", "b", "c", "d"] for date in Date(2001, 1, 1):Month(1):Date(2008, 12, 1) for _ in 1:2])
    monthly.y = [sin(i) for i in 1:nrow(monthly)]
    call(times; freq = "year", regions = ["a", "b"]) = didint("y", "region", "date", monthly; treated_regions = regions, treatment_times = times, freq = freq, nperm = 5)
    shared = r"THE ESTIMATES MAY BE BIASED: .* count as treated: b\. Use a shorter"
    @test_logs (:warn, shared) match_mode = :any call([Date(2004, 3, 1), Date(2004, 10, 1)])
    @test_logs (:warn, shared) match_mode = :any call([Date(2008, 3, 1), Date(2008, 10, 1)])
    @test_logs (:warn, shared) match_mode = :any didint_plot("y", "region", "date", monthly; treated_regions = ["a", "b"],
                                                             treatment_times = [Date(2004, 3, 1), Date(2004, 10, 1)], freq = "year")
    function warned(args...; kwargs...)
        logs, _ = Test.collect_test_logs(() -> call(args...; kwargs...))
        return any(log -> occursin("MAY BE BIASED", string(log.message)), logs)
    end
    @test !warned([Date(2004, 3, 1), Date(2004, 10, 1)]; freq = "month")
    @test !warned([Date(2004, 3, 1), Date(2004, 3, 1)])
    @test !warned([Date(2004, 3, 1), Date(2005, 10, 1)])
end

@testset "Treated regions not observed before, or from, their treatment time" begin
    panel = copy(INTEGRATION_PANEL)
    first_region, first_time = INTEGRATION_TREATED[1], INPUT_TIMES[1]
    others = INTEGRATION_TREATED[2:end]
    for keep in [>=(first_time), <(first_time)]
        partial = filter(row -> row.region != first_region || keep(row.year), panel)
        without = filter(row -> row.region != first_region, panel)
        call(data, regions, times) = didint("y", "region", "year", data; treated_regions = regions, treatment_times = times, nperm = 5, seed = 1, ccc = "hom", covariates = "x1")
        # Staggered adoption
        @test_logs (:warn, Regex("No ATT can be computed .* left out of the analysis: $first_region")) match_mode = :any call(partial, INTEGRATION_TREATED, INPUT_TIMES)
        @test isequal(DataFrame(quiet_call(() -> call(partial, INTEGRATION_TREATED, INPUT_TIMES))), DataFrame(quiet_call(() -> call(without, others, INPUT_TIMES[2:end]))))
        # Common adoption
        @test_logs (:warn, Regex("not observed both before and from their treatment time.* left out of the analysis: $first_region")) match_mode = :any call(partial, INTEGRATION_TREATED, first_time)
        @test isequal(DataFrame(quiet_call(() -> call(partial, INTEGRATION_TREATED, first_time))), DataFrame(quiet_call(() -> call(without, others, first_time))))
        @test_throws "None of the treated regions is observed both before and from its treatment time" quiet_call(() -> call(partial, [first_region], [first_time]))
        plotted(data, regions) = quiet_call(() -> didint_plot("y", "region", "year", data; treated_regions = regions, treatment_times = first_time, ccc = "hom", covariates = "x1"))
        @test same_plot(plotted(partial, INTEGRATION_TREATED), plotted(without, others))
    end
end

@testset "Blank text in gvar marks a never-treated region" begin
    panel = copy(INTEGRATION_PANEL)
    panel.text = string.(panel.year)
    call(gvar) = quiet_call(() -> didint("y", "region", "text", insertcols(panel, :g => gvar); gvar = "g", date_format = "yyyy", nperm = 5, seed = 1))
    cohort(never) = [haskey(INTEGRATION_COHORTS, r) ? string(INTEGRATION_COHORTS[r]) : never for r in panel.region]
    reference = DataFrame(call(cohort("0")))
    for never in ("", "  ", missing)
        @test isequal(DataFrame(call(cohort(never))), reference)
    end
    @test_throws "No treated regions were found" call(fill("", nrow(panel)))
end

@testset "Region names: categorical columns and spaces around the names" begin
    panel = copy(INTEGRATION_PANEL)
    call(data; kwargs...) = quiet_call(() -> didint("y", "region", "year", data; nperm = 5, seed = 1, covariates = "x1", kwargs...))
    plotted(data; kwargs...) = quiet_call(() -> didint_plot("y", "region", "year", data; covariates = "x1", kwargs...))
    panel.g = [get(INTEGRATION_COHORTS, r, 0) for r in panel.region]
    listed = (treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES)
    reference, reference_plot = DataFrame(call(panel; listed...)), plotted(panel; listed...)

    categorical_regions = transform(panel, :region => DiDInt.CategoricalArrays.categorical => :region)
    spaces = copy(panel)
    spaces.region = [isodd(i) ? r * " " : " " * r for (i, r) in enumerate(panel.region)]
    before = copy(spaces.region)
    for data in (categorical_regions, spaces), regions in (listed, (gvar = "g",))
        @test isequal(DataFrame(call(data; regions...)), reference)
        @test same_plot(plotted(data; regions...), reference_plot)
    end
    @test spaces.region == before    # the user's data are not changed
    categories = DiDInt.CategoricalArrays.categorical(INTEGRATION_TREATED)
    for treated in (INTEGRATION_TREATED .* " ", categories)
        given = merge(listed, (treated_regions = treated,))
        @test isequal(DataFrame(call(panel; given...)), reference)
        @test same_plot(plotted(panel; given...), reference_plot)
    end
    one(region) = DataFrame(call(panel; treated_regions = region, treatment_times = 2004))
    @test isequal(one(categories[1]), one("s01"))
end

@testset "Blank dates, freq_multiplier without freq, and the hint about start_date" begin
    # Blank text in the time column is missing
    panel = allowmissing(INTEGRATION_PANEL)
    panel.text = allowmissing(string.(panel.year))
    blank = copy(panel)
    blank.text[1:3] .= ["", "  ", ""]
    panel.text[1:3] .= missing
    call(data; kwargs...) = didint("y", "region", "text", data; treated_regions = INTEGRATION_TREATED, treatment_times = string.(INPUT_TIMES),
                                   date_format = "yyyy", nperm = 5, seed = 1, kwargs...)
    @test_logs (:warn, r"blank text in the 'time' column") match_mode = :any call(blank)
    @test isequal(DataFrame(quiet_call(() -> call(blank))), DataFrame(quiet_call(() -> call(panel))))

    # freq_multiplier has no effect without freq
    @test_logs (:warn, r"'freq_multiplier' is only used together with 'freq'") match_mode = :any call(panel; freq_multiplier = 2)
    @test isequal(DataFrame(quiet_call(() -> call(panel; freq_multiplier = 2))), DataFrame(quiet_call(() -> call(panel))))

    # Dates on 1 July with periods from 1 January on: the period before a treatment in May is empty
    panel = copy(INTEGRATION_PANEL)
    panel.date = Date.(panel.year, 7, 1)
    dated(times; kwargs...) = didint("y", "region", "date", panel; treated_regions = ["s01", "s03"], treatment_times = times, nperm = 5, seed = 1, kwargs...)
    may = [Date(2004, 5, 1), Date(2006, 5, 1)]
    hint = r"because of 'start_date': the periods start on 2001-01-01, but the first date in the data used is 2001-07-01"
    @test_throws hint quiet_call(() -> dated(may; start_date = 2001))
    @test_logs (:warn, hint) match_mode = :any dated([may[1], Date(2006, 1, 1)]; start_date = 2001)
    @test quiet_call(() -> dated(may; start_date = Date(2000, 7, 1))).agg.att == quiet_call(() -> dated(may)).agg.att
    # also when the treatment is on the date of the data
    @test_logs (:warn, hint) match_mode = :any dated([Date(2004, 7, 1), Date(2005, 7, 1)]; start_date = 2001)

    # The messages write dates as the user does
    for (format, write, start, first_date) in [("mm/dd/yyyy", d -> Dates.format(d, "mm/dd/yyyy"), "01/01/2001", "07/01/2001"),
                                               ("ddmonyyyy", d -> lowercase(Dates.format(d, "dduuuyyyy")), "01jan2001", "01jul2001"),
                                               ("yyyym00", d -> "$(year(d))m$(month(d))", "2001m1", "2001m7")]
        panel.written = write.(panel.date)
        message = "the periods start on $start, but the first date in the data used is $first_date"
        @test_throws message quiet_call(() -> didint("y", "region", "written", panel; treated_regions = ["s01", "s03"], treatment_times = write.(may),
                                                     date_format = format, start_date = start, nperm = 5))
    end
    late(time, times) = didint("y", "region", time, panel; treated_regions = ["s01", "s03", "s04"], treatment_times = times, nperm = 5)
    @test_logs (:warn, r"last date of the data used \(2008\)") match_mode = :any late("year", [2004, 2006, 2010])
    @test_logs (:warn, r"last date of the data used \(2008-07-01\)") match_mode = :any late("date", Date.([2004, 2006, 2010]))
end

@testset "A blank region name is missing" begin
    panel = allowmissing(INTEGRATION_PANEL)
    blank, without = copy(panel), copy(panel)
    rows = findall(isequal("s01"), panel.region)[1:7]
    blank.region[rows] .= ["", " ", "", "", "", "", ""]
    without.region[rows] .= missing
    call(data; kwargs...) = didint("y", "region", "year", data; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES, nperm = 5, seed = 1, kwargs...)
    @test_logs (:warn, r"blank text in the 'region' column") (:warn, r"missing values in the 'region' column") match_mode = :any call(blank)
    @test isequal(DataFrame(quiet_call(() -> call(blank))), DataFrame(quiet_call(() -> call(without))))
    @test blank.region[rows[1]] == ""    # the user's data are not changed
    blank.g = [r in ("", " ") ? 2004 : get(INTEGRATION_COHORTS, r, 0) for r in blank.region]
    @test quiet_call(() -> didint("y", "region", "year", blank; gvar = "g", nperm = 5, seed = 1)).agg.att ≈ quiet_call(() -> call(without)).agg.att
end
