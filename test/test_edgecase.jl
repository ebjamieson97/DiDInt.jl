# The edgecase procedure: an ATT(r,t) whose regression has exactly two rows
# (the treated region and a single control) gets its SE from the lambdas' covariance matrix
# instead of leaving it missing. Estimates must not depend on edgecase.
@testset "edgecase returns finite SEs for two-row ATT(r,t) regressions, with identical estimates" begin
    for ccc in ["int", "region", "time", "hom"]
        # Staggered: two treated regions in different cohorts and one control, so every ATT(r,t)
        # regression has two rows. Sub-aggregates with a single ATT(r,t) report its SE;
        # those with several get their SE from the spread of their ATT(r,t)'s either way.
        for agg in ["cohort", "region", "simple", "rgt", "time", "calendar"]
            suffix = DiDInt.SUB_AGG_SPECS[agg].suffix
            sub_att = Symbol(suffix)
            sub_se = Symbol("se_" * suffix)
            edge = didint_table("coll", "region", "year", TEST_DATA_EC_STAG;
                                 treated_regions = EC_REGIONS_STAG, treatment_times = EC_TIMES_STAG, edgecase = true,
                                 covariates = [:male, :asian, :black], ccc = ccc, agg = agg, nperm = 1)
            no_edge = didint_table("coll", "region", "year", TEST_DATA_EC_STAG;
                                    treated_regions = EC_REGIONS_STAG, treatment_times = EC_TIMES_STAG, edgecase = false,
                                    covariates = [:male, :asian, :black], ccc = ccc, agg = agg, nperm = 1)

            # The edgecase run never leaves a sub-aggregate SE missing; the normal run does
            @test all(x -> !ismissing(x) && isfinite(x), edge[:, sub_se])
            @test any(ismissing, no_edge[:, sub_se])

            # Sub-aggregate and aggregate ATTs are the same
            @test all(isapprox.(edge[:, sub_att], no_edge[:, sub_att]; atol = 1e-10))
            @test isapprox(edge.agg_att[1], no_edge.agg_att[1]; atol = 1e-10)

            # Where both report an SE, they agree
            both = .!ismissing.(no_edge[:, sub_se])
            @test all(isapprox.(edge[both, sub_se], no_edge[both, sub_se]; atol = 1e-10))
        end

        # Common adoption with one control and many periods: the regression on region and period
        # effects has residuals to build its standard error from, so edgecase changes nothing.
        # (The edge case of common adoption, two regions and two periods, is tested in
        # test_common_adoption.jl.)
        for treated_regions in [["71"], ["71", "34"]]
            data = filter(row -> row.region ∈ [treated_regions..., EC_CONTROL], TEST_DATA_FULL)
            edge = didint_table("coll", "region", "year", data;
                                 treated_regions = treated_regions, treatment_times = 1991, edgecase = true,
                                 covariates = [:male, :asian, :black], ccc = ccc, nperm = 1)
            no_edge = didint_table("coll", "region", "year", data;
                                    treated_regions = treated_regions, treatment_times = 1991, edgecase = false,
                                    covariates = [:male, :asian, :black], ccc = ccc, nperm = 1)
            @test isfinite(edge.se_agg_att[1])
            @test isapprox(edge.agg_att[1], no_edge.agg_att[1]; atol = 1e-10)
            @test isapprox(edge.se_agg_att[1], no_edge.se_agg_att[1]; rtol = 1e-8)
        end
    end
end

# Two regions and two periods, with n observations in the treated region's first cell
function edgecase_panel(n; constant = false)
    panel = DataFrame(region = String[], year = Int[], x = Float64[], y = Float64[])
    for (r, t, n_cell) in (("A", 2001, n), ("A", 2002, 4), ("B", 2001, 5), ("B", 2002, 6)), i in 1:n_cell
        x = sin(3i + t)
        y = constant && r == "A" && t == 2001 ? 0.7 : 1 + 0.1 * sin(7i + t + 3 * (r == "A"))
        push!(panel, (r, t, x, y))
    end
    return panel
end

# A cell in which the outcome does not vary has an estimated variance of zero, and the SE cannot be
# computed. Rounding error in its residuals must not count as a variance, whatever the scale of the outcome.
@testset "the edge-case SE is missing when a cell has one observation or a constant outcome" begin
    edge_se(panel; kwargs...) = didint("y", "region", "year", panel; treated_regions = "A", treatment_times = 2002,
                                       edgecase = true, nperm = 1, kwargs...).agg.se[1]
    for ccc in ["hom", "region", "time", "int"], scale in [1.0, 0.1, 12345.678, 1e6 / 3]
        for panel in [edgecase_panel(1), edgecase_panel(3; constant = true)]
            panel.y .*= scale
            @test ismissing(edge_se(panel; ccc = ccc))
        end
        enough = edgecase_panel(3)
        enough.y .*= scale
        @test isapprox(edge_se(enough; ccc = ccc), scale * edge_se(edgecase_panel(3); ccc = ccc); rtol = 1e-8)
    end
    # With a covariate that varies in the cell the cell's residuals are not zero, and the SE is reported,
    # except under "int", where the cell has slopes of its own (which are zero)
    @test edge_se(edgecase_panel(5; constant = true); ccc = "hom", covariates = "x") > 0
    @test edge_se(edgecase_panel(5); ccc = "int", covariates = "x") > 0
    for scale in [1.0, 0.1, 12345.678, 1e6 / 3]
        panel = edgecase_panel(5; constant = true)
        panel.y .*= scale
        @test ismissing(edge_se(panel; ccc = "int", covariates = "x"))
    end
end
