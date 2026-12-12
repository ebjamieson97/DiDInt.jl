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
