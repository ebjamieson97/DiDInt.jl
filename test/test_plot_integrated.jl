# Tests of the integrated parallel trends data of didint_plot() (the `integrated` table, ccc =
# "int") against a direct computation, and of how the data handle gaps, gvar and regions treated
# throughout. The panel is INTEGRATION_PANEL (see test_integration.jl): 12 regions observed
# 2001-2008, with s01, s02 treated in 2004, s03, s04 in 2006 and s05 in 2007.

using Dates
using LinearAlgebra
using Statistics

@testset "Integrated parallel trends data (ccc = int)" begin
    integrated_data(panel = INTEGRATION_PANEL; kwargs...) = quiet_call() do
        DiDInt.didint_plot("y", "region", "year", panel; treated_regions = INTEGRATION_TREATED, treatment_times = INPUT_TIMES,
                           covariates = INTEGRATION_COVARIATES, ccc = "int", plot_type = "integrated", kwargs...).integrated
    end
    never_treated = setdiff(sort(unique(INTEGRATION_PANEL.region)), INTEGRATION_TREATED)
    treatment_year = Dict(zip(INTEGRATION_TREATED, INPUT_TIMES))
    # Regression of the outcome on the covariates in one cell, evaluated at covariate values x
    predicted(region, yr, x) = (fit = cell_ols(INTEGRATION_PANEL, region, yr).beta; fit[1] + dot(fit[2:end], x))
    delta(region, target, yr) = (x = cell_xbar(INTEGRATION_PANEL, target, yr); predicted(region, yr, x) - predicted(region, yr - 1, x))
    cell_n(region, yr) = nrow(cell_rows(INTEGRATION_PANEL, region, yr))

    integrated = integrated_data()
    @test names(integrated) == ["region", "time", "period", "delta", "n", "treated_region_covars", "treat_period"]
    # One row per treated region, region (itself and the never-treated regions) and period from the second on
    @test nrow(integrated) == length(INTEGRATION_TREATED) * (1 + length(never_treated)) * 7
    @test sort(unique(integrated.treated_region_covars)) == INTEGRATION_TREATED
    for target in INTEGRATION_TREATED
        rows = integrated[integrated.treated_region_covars .== target, :]
        @test sort(unique(rows.region)) == sort(vcat(target, never_treated))
        @test sort(unique(rows.time)) == string.(2002:2008)
        # periods are numbered from 0, and the treated region's treatment period is on every row
        @test all(rows.period .== parse.(Int, rows.time) .- 2001)
        @test all(rows.treat_period .== treatment_year[target] - 2001)
    end
    # Every value is the change in the cell regressions' predictions at the covariate means of
    # the treated region, and n counts the region's observations in the two periods
    @test all(isapprox(row.delta, delta(row.region, row.treated_region_covars, parse(Int, row.time)); atol = 1e-8) for row in eachrow(integrated))
    @test all(row.n == cell_n(row.region, parse(Int, row.time)) + cell_n(row.region, parse(Int, row.time) - 1) for row in eachrow(integrated))

    # Relation to didint(): in the first treated period the change is the integrated long
    # difference itself, so ATT(r, g) is the treated region's change minus the mean of its
    # controls' changes: equally weighted under weighting = "none", weighted by n under "both"
    for (weighting, weight) in [("none", rows -> ones(nrow(rows))), ("both", rows -> Float64.(rows.n))]
        rgt = integration_didint(ccc = "int", agg = "rgt", weighting = weighting)
        for target in INTEGRATION_TREATED
            g = treatment_year[target]
            rows = integrated[(integrated.treated_region_covars .== target) .& (integrated.time .== string(g)), :]
            own = only(rows.delta[rows.region .== target])
            controls = rows[rows.region .!= target, :]
            w = weight(controls)
            att = only(rgt.att_rgt[(rgt.region .== target) .& (year.(rgt.t) .== g)])
            @test own - sum(w .* controls.delta) / sum(w) ≈ att atol = 1e-8
        end
    end

    # notyet = true adds the regions of later cohorts while they are not yet treated, as in
    # didint(): for s01 (treated 2004), s03 and s04 until 2005 and s05 until 2006, but not the
    # other region of its own cohort (s02)
    with_notyet = integrated_data(notyet = true)
    rows = with_notyet[with_notyet.treated_region_covars .== "s01", :]
    @test sort(unique(rows.time[rows.region .== "s03"])) == string.(2002:2005)
    @test sort(unique(rows.time[rows.region .== "s05"])) == string.(2002:2006)
    @test !("s02" in rows.region[rows.region .!= "s01"])
    # ... and for s03 (treated 2006) only s05, not the regions treated earlier
    rows = with_notyet[with_notyet.treated_region_covars .== "s03", :]
    @test sort(unique(rows.region)) == sort(vcat("s03", "s05", never_treated))
    @test all(isapprox(row.delta, delta(row.region, row.treated_region_covars, parse(Int, row.time)); atol = 1e-8) for row in eachrow(with_notyet))
    # the rows without notyet are unchanged
    in_default = in.(with_notyet.region, Ref(never_treated)) .| (with_notyet.region .== with_notyet.treated_region_covars)
    @test isequal(with_notyet[in_default, :], integrated)

    # Without covariates the changes are those of the cell means, whatever the treated region
    no_covariates = integrated_data(covariates = nothing)
    cell_mean(region, yr) = mean(cell_rows(INTEGRATION_PANEL, region, yr).y)
    @test all(isapprox(row.delta, cell_mean(row.region, parse(Int, row.time)) - cell_mean(row.region, parse(Int, row.time) - 1); atol = 1e-10)
              for row in eachrow(no_covariates))

    # gvar gives the treated regions as well
    treated_gvar = copy(INTEGRATION_PANEL)
    treated_gvar.gvar = [get(treatment_year, r, 0) for r in treated_gvar.region]
    from_gvar = DiDInt.didint_plot("y", "region", "year", treated_gvar; gvar = "gvar", covariates = INTEGRATION_COVARIATES)
    from_vectors = quiet_call(() -> DiDInt.didint_plot("y", "region", "year", INTEGRATION_PANEL; treated_regions = INTEGRATION_TREATED,
                                                       treatment_times = INPUT_TIMES, covariates = INTEGRATION_COVARIATES))
    @test same_plot(from_gvar, from_vectors)
    @test isequal(from_gvar.integrated, integrated)

    # A region that is not observed in a period has no change into or out of that period, and a
    # treated region that is not observed in a period has no rows for it
    gap = filter(row -> !(row.region == "s07" && row.year == 2004) && !(row.region == "s01" && row.year == 2006), INTEGRATION_PANEL)
    with_gap = integrated_data(gap)
    s07 = with_gap[(with_gap.treated_region_covars .== "s02") .& (with_gap.region .== "s07"), :]
    @test sort(s07.time) == string.([2002, 2003, 2006, 2007, 2008])
    s01 = with_gap[with_gap.treated_region_covars .== "s01", :]
    @test !("2006" in s01.time)
    @test sort(unique(s01.time[s01.region .== "s01"])) == string.([2002, 2003, 2004, 2005, 2008])
    @test "2007" in s01.time[s01.region .== "s06"]

    # A region treated at or before the first date is neither a treated region nor a control region
    early = quiet_call() do
        DiDInt.didint_plot("y", "region", "year", INTEGRATION_PANEL; treated_regions = vcat(INTEGRATION_TREATED, "s06"),
                           treatment_times = vcat(INPUT_TIMES, 2001), covariates = INTEGRATION_COVARIATES, ccc = "int",
                           plot_type = "integrated").integrated
    end
    @test !("s06" in early.region) && !("s06" in early.treated_region_covars)
    @test isequal(early, integrated[integrated.region .!= "s06", :])
end

@testset "The conditional data do not depend on the other kinds of plot data" begin
    plot_data(; kwargs...) = quiet_call() do
        DiDInt.didint_plot("y", "region", "year", INTEGRATION_PANEL; treatment_times = INPUT_TIMES, covariates = INTEGRATION_COVARIATES,
                           kwargs...)
    end
    everything = plot_data(treated_regions = INTEGRATION_TREATED)
    # the same with only some ccc options, only some kinds of data, or without the treated regions
    for x in [plot_data(treated_regions = INTEGRATION_TREATED, ccc = ["hom", "time", "region", "add", "none"]),
              plot_data(treated_regions = INTEGRATION_TREATED, plot_type = "conditional"),
              plot_data(ccc = ["hom", "time", "region", "add", "none"])]
        @test isequal(x.conditional, everything.conditional)
    end
    @test sort(unique(everything.conditional.ccc)) == ["add", "hom", "none", "region", "time"]
    # ... and the integrated data do not depend on the other ccc options
    @test isequal(plot_data(treated_regions = INTEGRATION_TREATED, ccc = "int").integrated, everything.integrated)
end
