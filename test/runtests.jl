using DiDInt
using Test
using DataFrames
using CSV
using Random

# didint() returns a DiDIntResult; most tests check the columns of its wide table of results
didint_table(args...; kwargs...) = DataFrame(DiDInt.didint(args...; kwargs...))

# didint_plot() returns a DiDIntPlot with a table per kind of plot (see test_plots.jl);
# same_plot tells whether two of them hold the same data
same_plot(a, b) = all(isequal(getfield(a, field), getfield(b, field)) for field in fieldnames(DiDIntPlot))

# Regenerate the snapshot files instead of testing (see test/update_snapshots.jl)
if "--update-snapshots" in ARGS
    include("update_snapshots.jl")
    exit()
end

Random.seed!(1234)

# Load merit data for testing and build treated_regions and treated_times
test_data = rename!(CSV.read(joinpath(@__DIR__, "data", "merit.csv"), DataFrame), :state => :region)
test_data.region = string.(test_data.region)
treated_regions = ["34", "57", "58", "59", "61", "64", "71", "72", "85", "88"]
control_regions = ["11", "12", "13", "14", "15", "16", "21", "22", "23", "31", 
                  "32", "33", "35", "41", "42", "43", "44", "45", "46", "47",
                  "51", "52", "53", "54", "55", "56", "62", "63", "73", "74",
                  "81", "82", "83", "84", "86", "87", "91", "92", "93", "94", "95"]
const CONTROL_REGIONS = control_regions
selected_controls = shuffle(control_regions)[1:10]
selected_regions = vcat(selected_controls, treated_regions)
const TEST_DATA_FULL = test_data
TEST_DATA_FULL[(TEST_DATA_FULL.region .== "95") .& (TEST_DATA_FULL.year .== 2000), :asian] .= 1
TEST_DATA_FULL[(TEST_DATA_FULL.region .== "95") .& (TEST_DATA_FULL.year .== 2000), :male] .= 1
TEST_DATA_FULL[(TEST_DATA_FULL.region .== "95") .& (TEST_DATA_FULL.year .== 2000), :black] .= 1
test_data_selected = filter(row -> row.region ∈ selected_regions, test_data)
const TEST_DATA = test_data_selected
const TREATED_REGIONS = unique(TEST_DATA[TEST_DATA.merit .== 1, "region"])
treated_times = Vector{Number}(undef, length(TREATED_REGIONS))
for i in eachindex(TREATED_REGIONS)
    year_values = TEST_DATA[(string.(TEST_DATA.region) .== TREATED_REGIONS[i]) .& (TEST_DATA.merit .== 1), "year"]
    treated_times[i] = minimum(year_values)
end
const TREATED_TIMES = treated_times
# Also build test data that has a bunch of missing entries for robustness checks
test_data_missing = allowmissing(copy(TEST_DATA))
cols_to_randomize = ["asian", "black", "male", "merit", "coll", "year", "region"]
for col in cols_to_randomize
    test_data_missing[:, col] = ifelse.(rand(nrow(test_data_missing)) .< 0.15, missing, test_data_missing[:, col])
end
const TEST_DATA_MISSING = test_data_missing

# Make a copy of TEST_DATA that uses a gvar column 
const TEST_DATA_GVAR = transform(groupby(TEST_DATA, :region), [:year, :merit] => ((y, m) -> isempty(y[m .== 1]) ? missing : minimum(y[m .== 1])) => :gvar)

# Make a copy of TEST_DATA that has string columns for time 
const TEST_DATA_STR = transform(TEST_DATA, :year => ByRow(string) => :year)

# ── Edgecase test data ──────────────────────────────────────────────
# two treated regions in different cohorts and one control: every ATT(r,t) has a single control
_t1 = "88"
_t2 = "71"

const EC_CONTROL    = CONTROL_REGIONS[1]
const EC_REGIONS_STAG = [_t1, _t2]
const EC_TIMES_STAG  = [2000, 1991]
const TEST_DATA_EC_STAG = filter(row -> row.region ∈ [_t1, _t2, EC_CONTROL], TEST_DATA_FULL)

# Run tests
@testset "DiDInt.jl" begin
    @testset "didint()" begin
        include("test_didint.jl")
    end
    @testset "didint_plot()" begin
        include("test_didint_plot.jl")
    end
    @testset "test_edgecase.jl" begin
        include("test_edgecase.jl")
    end
    @testset "construct_diff_df and edge_case_se" begin
        include("test_construct_diff_df.jl")
    end
    @testset "ATT(r,t)-first second stage" begin
        include("test_second_stage.jl")
    end
    @testset "Integrated estimator" begin
        include("test_integration.jl")
    end
    @testset "Policies" begin
        include("test_policies.jl")
    end
    @testset "DiDIntResult" begin
        include("test_results.jl")
    end
    @testset "Input handling and degenerate data" begin
        include("test_inputs.jl")
    end
    @testset "Collinear covariates" begin
        include("test_collinearity.jl")
    end
    @testset "didint_plot(): parallel trends data" begin
        include("test_plot_integrated.jl")
    end
    @testset "DiDIntPlot and its plots" begin
        include("test_plots.jl")
    end
    @testset "Batched engine, RI draws and p-values" begin
        include("test_engine.jl")
    end
    @testset "Common adoption" begin
        include("test_common_adoption.jl")
    end
    @testset "snapshots" begin
        include("test_snapshots.jl")
    end
end