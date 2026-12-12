# Snapshot test cases.
#
# Defines the datasets, the grid of didint() calls whose full outputs are recorded in
# test/snapshots/*.csv, and the helpers that flatten a results DataFrame into
# (case, row, column, value) rows and compare two such sets.
#
# Everything here is deterministic and independent of the global RNG and of the
# globals built in runtests.jl: the merit subset is hard-coded, and the synthetic
# panels use their own SplitMix64 generator so they are identical on every Julia version.
#
# Regenerate snapshots with
#   julia --project -e 'using Pkg; Pkg.test(test_args=["--update-snapshots"])'
# or only the cases whose id contains a substring with
#   julia --project -e 'using Pkg; Pkg.test(test_args=["--update-snapshots", "--only=merit_stag"])'

using DataFrames
using CSV

const SNAPSHOT_DIR = joinpath(@__DIR__, "snapshots")
const SNAPSHOT_NPERM = 49
const SNAPSHOT_SEED = 1234
const SNAPSHOT_RTOL = 1e-8
const SNAPSHOT_ATOL = 1e-10

# Columns that depend on Julia's RNG stream (the RI draws and stand-ins come from Xoshiro(seed)). Their
# values are only compared on the Julia minor version that recorded the snapshots.
is_ri_column(col::AbstractString) = startswith(col, "ri_pval")

# ── Deterministic random numbers (SplitMix64) ─────────────────────────────────────────

mutable struct SplitMix64
    state::UInt64
end

function next_u64!(gen::SplitMix64)
    gen.state += 0x9e3779b97f4a7c15
    z = gen.state
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

# Uniform on [0, 1) from the top 53 bits
unif!(gen::SplitMix64) = (next_u64!(gen) >> 11) * 2.0^-53

# Standard normal via Box-Muller (1 - u keeps the log argument in (0, 1])
normal!(gen::SplitMix64) = sqrt(-2 * log(1 - unif!(gen))) * cos(2π * unif!(gen))

# ── Synthetic panel generator ─────────────────────────────────────────────────────────

"""
    make_synthetic_panel(; n_regions, years, cohorts, seed)

Individual-level panel with `n_regions` regions (labelled "s01", "s02", ...) observed in
every year of `years`. `cohorts` maps a region label to its treatment year; all other
regions are never treated. Features:
- cell sizes n_{r,t} that vary by region and period,
- region and year fixed effects plus a region-by-period shock (region-level noise),
- covariates `x1` (continuous) and `x2` (binary) whose distributions drift over time at
  region-specific rates, with a time-varying coefficient on `x1` so `ccc` matters,
- effect path 0.2 + 0.1 e in event time e = t - g ≥ 0.
"""
function make_synthetic_panel(; n_regions::Int, years::AbstractVector{Int},
                              cohorts::Dict{String, Int}, seed::Integer)
    rng = SplitMix64(UInt64(seed))
    region_col = String[]; year_col = Int[]; y_col = Float64[]; x1_col = Float64[]; x2_col = Float64[]
    for r in 1:n_regions
        label = "s" * lpad(string(r), 2, '0')
        alpha_r = 0.5 * normal!(rng)
        x1_drift = 0.15 * ((r % 4) - 1.5) / 1.5
        x2_drift = 0.04 * (r % 3)
        g = get(cohorts, label, nothing)
        for (k, yr) in enumerate(years)
            n_rt = 6 + mod(3 * r + 5 * k, 11) + floor(Int, 8 * unif!(rng))
            shock_rt = 0.05 * normal!(rng)
            beta_t = 0.1 * k
            effect = (isnothing(g) || yr < g) ? 0.0 : 0.2 + 0.1 * (yr - g)
            p_x2 = clamp(0.3 + x2_drift * (k - 1), 0.05, 0.95)
            for _ in 1:n_rt
                x1 = 0.2 * r / n_regions + x1_drift * (k - 1) + normal!(rng)
                x2 = unif!(rng) < p_x2 ? 1.0 : 0.0
                y = alpha_r + beta_t + (0.5 + 0.1 * k) * x1 + 0.3 * x2 + effect + shock_rt + 0.5 * normal!(rng)
                push!(region_col, label); push!(year_col, yr); push!(y_col, y)
                push!(x1_col, x1); push!(x2_col, x2)
            end
        end
    end
    return DataFrame(region = region_col, year = year_col, y = y_col, x1 = x1_col, x2 = x2_col)
end

# ── Datasets ──────────────────────────────────────────────────────────────────────────

# The merit subset used by the existing tests (runtests.jl), hard-coded so it does not
# depend on the global RNG: the 10 controls drawn there by shuffle() under seed 1234,
# with the same edit to region 95 in 2000.
const MERIT_SNAPSHOT_CONTROLS = ["31", "12", "92", "91", "95", "73", "83", "33", "62", "74"]
const MERIT_SNAPSHOT_TREATED = ["34", "57", "58", "59", "61", "64", "71", "72", "85", "88"]
# Each treated region's first year with merit == 1 (TREATED_TIMES in runtests.jl)
const MERIT_SNAPSHOT_TIMES = [2000, 1998, 1993, 1997, 1999, 1996, 1991, 1998, 1997, 2000]
# Common-adoption tests pass TREATED_TIMES[1] (region 34's year) for every treated region
const MERIT_SNAPSHOT_COMMON_TIME = 2000

function load_merit_snapshot_data()
    data = rename!(CSV.read(joinpath(@__DIR__, "data", "merit.csv"), DataFrame), :state => :region)
    data.region = string.(data.region)
    sel = (data.region .== "95") .& (data.year .== 2000)
    data[sel, :asian] .= 1
    data[sel, :male] .= 1
    data[sel, :black] .= 1
    keep = vcat(MERIT_SNAPSHOT_CONTROLS, MERIT_SNAPSHOT_TREATED)
    return filter(row -> row.region ∈ keep, data)
end

const SYNTH_YEARS = collect(2001:2008)
# Three cohorts (2004, 2006, 2007) and seven never-treated regions
const SYNTH_STAG_COHORTS = Dict("s01" => 2004, "s02" => 2004, "s03" => 2006,
                                "s04" => 2006, "s05" => 2007)
# One cohort (2005) of four treated regions and six never-treated regions
const SYNTH_COMMON_COHORTS = Dict("s01" => 2005, "s02" => 2005, "s03" => 2005, "s04" => 2005)

"""
    snapshot_datasets()

Dict from dataset name to (data, outcome, keyword arguments that set the treatment and
covariates). Each entry describes one snapshot file `test/snapshots/<name>.csv`.
"""
function snapshot_datasets()
    merit = load_merit_snapshot_data()
    synth_stag = make_synthetic_panel(n_regions = 12, years = SYNTH_YEARS,
                                      cohorts = SYNTH_STAG_COHORTS, seed = 20260101)
    synth_common = make_synthetic_panel(n_regions = 10, years = SYNTH_YEARS,
                                        cohorts = SYNTH_COMMON_COHORTS, seed = 20260202)
    stag_regions = sort(collect(keys(SYNTH_STAG_COHORTS)))
    common_regions = sort(collect(keys(SYNTH_COMMON_COHORTS)))
    return Dict(
        "merit_stag" => (data = merit, outcome = "coll",
                         treat = (treated_regions = MERIT_SNAPSHOT_TREATED,
                                  treatment_times = MERIT_SNAPSHOT_TIMES),
                         covariates = [:male, :asian, :black]),
        "merit_common" => (data = merit, outcome = "coll",
                           treat = (treated_regions = MERIT_SNAPSHOT_TREATED,
                                    treatment_times = MERIT_SNAPSHOT_COMMON_TIME),
                           covariates = [:male, :asian, :black]),
        "synth_stag" => (data = synth_stag, outcome = "y",
                         treat = (treated_regions = stag_regions,
                                  treatment_times = [SYNTH_STAG_COHORTS[r] for r in stag_regions]),
                         covariates = [:x1, :x2]),
        "synth_common" => (data = synth_common, outcome = "y",
                           treat = (treated_regions = common_regions,
                                    treatment_times = [SYNTH_COMMON_COHORTS[r] for r in common_regions]),
                           covariates = [:x1, :x2]),
    )
end

# ── Case grid ─────────────────────────────────────────────────────────────────────────

const SNAPSHOT_AGGS = ["cohort", "simple", "region", "rgt", "time", "calendar"]
const SNAPSHOT_WEIGHTINGS = ["both", "att", "diff", "none"]
const SNAPSHOT_POLICY_AGGS = ["policy", "policy_gt", "policy_cohort", "policy_calendar", "policy_time"]
# Policies of the synthetic staggered panel's treated regions s01..s05, in that order
const SNAPSHOT_POLICIES = ["A", "A", "B", "B", "A"]
# Policies of the synthetic common adoption panel's treated regions s01..s04, in that order
const SNAPSHOT_COMMON_POLICIES = ["A", "A", "B", "B"]

"""
    snapshot_cases()

Vector of cases, each a NamedTuple (id, file, dataset, kwargs). The main grid
crosses every staggered dataset with: no covariates (ccc irrelevant, run as "int") or
covariates with ccc ∈ ("int", "hom"); every `agg`; every `weighting`; `use_pre_controls`
false/true. Under common adoption `agg` and `use_pre_controls` play no role, so the common
adoption datasets are crossed with the covariates and ccc (also "region", "time" and "add")
and with every `weighting`.
The "extras" file adds `truejack = true` and `edgecase = true` runs, and the
"policies" file the policy aggregations with two policies, with and without pooling.
"""
function snapshot_cases()
    cases = NamedTuple[]
    for dataset in ["merit_stag", "synth_stag"]
        for (covs, ccc) in [(false, "int"), (true, "int"), (true, "hom")]
            for agg in SNAPSHOT_AGGS, weighting in SNAPSHOT_WEIGHTINGS, upc in [false, true]
                id = join([dataset, covs ? "cov" : "nocov", "ccc=$ccc", "agg=$agg",
                           "w=$weighting", "upc=$upc"], "|")
                kwargs = (ccc = ccc, agg = agg, weighting = weighting, use_pre_controls = upc)
                push!(cases, (id = id, file = dataset, dataset = dataset, covariates = covs, kwargs = kwargs))
            end
        end
    end
    for dataset in ["merit_common", "synth_common"]
        for (covs, ccc) in [(false, "int"), (true, "int"), (true, "hom"), (true, "region"), (true, "time"), (true, "add")]
            for weighting in SNAPSHOT_WEIGHTINGS
                id = join([dataset, covs ? "cov" : "nocov", "ccc=$ccc", "w=$weighting"], "|")
                kwargs = (ccc = ccc, weighting = weighting)
                push!(cases, (id = id, file = dataset, dataset = dataset, covariates = covs, kwargs = kwargs))
            end
        end
    end

    # Policy aggregations on the synthetic staggered panel: policy A for s01, s02
    # (2004) and s05 (2007), policy B for s03, s04 (2006); without pooling and with the pooled
    # ATT under two of the policy weightings
    for (covs, ccc) in [(false, "int"), (true, "int")], agg in SNAPSHOT_POLICY_AGGS, upc in [false, true],
        pooling in [nothing, "equal", "treated_obs"]
        id = join(["synth_stag", covs ? "cov" : "nocov", "ccc=$ccc", "agg=$agg", "w=both", "upc=$upc",
                   isnothing(pooling) ? "nopool" : "pool=$pooling"], "|")
        kwargs = (ccc = ccc, agg = agg, weighting = "both", use_pre_controls = upc, treated_policies = SNAPSHOT_POLICIES)
        if !isnothing(pooling)
            kwargs = merge(kwargs, (combine_policies = true, policy_weighting = pooling))
        end
        push!(cases, (id = id, file = "policies", dataset = "synth_stag", covariates = covs, kwargs = kwargs))
    end

    # A policy aggregation under common adoption: policy A for s01 and s02, policy B for s03
    # and s04, each with its own regression
    for (covs, ccc) in [(false, "int"), (true, "int"), (true, "hom")], pooling in [nothing, "equal", "treated_obs"]
        id = join(["synth_common", covs ? "cov" : "nocov", "ccc=$ccc", "agg=policy", "w=both",
                   isnothing(pooling) ? "nopool" : "pool=$pooling"], "|")
        kwargs = (ccc = ccc, agg = "policy", weighting = "both", treated_policies = SNAPSHOT_COMMON_POLICIES)
        if !isnothing(pooling)
            kwargs = merge(kwargs, (combine_policies = true, policy_weighting = pooling))
        end
        push!(cases, (id = id, file = "policies", dataset = "synth_common", covariates = covs, kwargs = kwargs))
    end

    # truejack: the refit jackknife path, only used for ccc ∉ ("int", "region")
    for agg in SNAPSHOT_AGGS, upc in [false, true]
        id = join(["synth_stag", "cov", "ccc=hom", "agg=$agg", "w=both", "upc=$upc", "truejack"], "|")
        kwargs = (ccc = "hom", agg = agg, weighting = "both", use_pre_controls = upc, truejack = true)
        push!(cases, (id = id, file = "extras", dataset = "synth_stag", covariates = true, kwargs = kwargs))
    end

    for weighting in ["both", "none"]
        id = join(["synth_common", "cov", "ccc=hom", "w=$weighting", "truejack"], "|")
        kwargs = (ccc = "hom", weighting = weighting, truejack = true)
        push!(cases, (id = id, file = "extras", dataset = "synth_common", covariates = true, kwargs = kwargs))
    end

    # edgecase: two-row long-difference regressions (as in test_edgecase.jl)
    for ccc in ["int", "hom"], agg in SNAPSHOT_AGGS
        id = join(["ec_stag", "cov", "ccc=$ccc", "agg=$agg", "w=both", "upc=false", "edgecase"], "|")
        kwargs = (ccc = ccc, agg = agg, edgecase = true)
        push!(cases, (id = id, file = "extras", dataset = "ec_stag", covariates = true, kwargs = kwargs))
    end
    # edgecase under common adoption: one treated region, one control, two periods
    for ccc in ["int", "hom"]
        id = join(["ec_common_2x2", "cov", "ccc=$ccc", "w=both", "edgecase"], "|")
        kwargs = (ccc = ccc, edgecase = true)
        push!(cases, (id = id, file = "extras", dataset = "ec_common_2x2", covariates = true, kwargs = kwargs))
    end
    return cases
end

# Datasets used only by the "extras" edgecase cases: merit regions 88 and 71 with one control,
# as in test_edgecase.jl, but taken from the full merit file directly; and region 71 with that
# control in the two years around its treatment.
function edgecase_datasets()
    full = rename!(CSV.read(joinpath(@__DIR__, "data", "merit.csv"), DataFrame), :state => :region)
    full.region = string.(full.region)
    sel = (full.region .== "95") .& (full.year .== 2000)
    full[sel, :asian] .= 1
    full[sel, :male] .= 1
    full[sel, :black] .= 1
    control = "11"
    covs = [:male, :asian, :black]
    return Dict(
        "ec_stag" => (data = filter(row -> row.region ∈ ["88", "71", control], full), outcome = "coll",
                      treat = (treated_regions = ["88", "71"], treatment_times = [2000, 1991]),
                      covariates = covs),
        "ec_common_2x2" => (data = filter(row -> row.region ∈ ["71", control] && row.year in [1990, 1991], full), outcome = "coll",
                            treat = (treated_regions = ["71"], treatment_times = [1991]),
                            covariates = covs),
    )
end

all_snapshot_datasets() = merge(snapshot_datasets(), edgecase_datasets())

# ── Running a case and flattening its output ──────────────────────────────────────────

"""
    run_snapshot_case(case, datasets)

Run didint() for one case with warnings and progress output suppressed. Returns the
results DataFrame, or the error message (first line) as a String if didint() throws.
"""
function run_snapshot_case(case, datasets)
    ds = datasets[case.dataset]
    covariates = case.covariates ? ds.covariates : nothing
    try
        return Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            didint_table(ds.outcome, "region", "year", ds.data;
                          ds.treat..., covariates = covariates, seed = SNAPSHOT_SEED,
                          nperm = SNAPSHOT_NPERM, case.kwargs...)
        end
    catch err
        return first(split(sprint(showerror, err), '\n'))
    end
end

# Text form of one cell: shortest round-trip repr for floats, explicit tokens otherwise
snapshot_string(x::Missing) = "missing"
snapshot_string(x::Nothing) = "nothing"
snapshot_string(x::AbstractFloat) = string(Float64(x))
snapshot_string(x) = string(x)

"""
    flatten_result(id, result)

Long-format DataFrame (case, row, column, value) of every cell of a results DataFrame,
or a single (case, 0, "error", message) row if the case threw.
"""
function flatten_result(id::AbstractString, result)
    if result isa AbstractString
        return DataFrame(case = [id], row = [0], column = ["error"], value = [result])
    end
    out = DataFrame(case = String[], row = Int[], column = String[], value = String[])
    for i in 1:nrow(result), col in names(result)
        push!(out, (id, i, col, snapshot_string(result[i, col])))
    end
    return out
end

snapshot_path(file::AbstractString) = joinpath(SNAPSHOT_DIR, file * ".csv")
const SNAPSHOT_VERSION_FILE = joinpath(SNAPSHOT_DIR, "julia_version.txt")

function read_snapshot_file(file::AbstractString)
    df = CSV.read(snapshot_path(file), DataFrame; types = Dict(:case => String, :row => Int,
                  :column => String, :value => String), pool = false, stringtype = String)
    return df
end

function write_snapshot_file(file::AbstractString, df::DataFrame)
    mkpath(SNAPSHOT_DIR)
    CSV.write(snapshot_path(file), df)
end

"""
    snapshot_values_match(expected, actual; compare_ri)

Compare two text cells: numbers with rtol/atol, NaN equal to NaN, anything else exactly.
"""
function snapshot_values_match(expected::AbstractString, actual::AbstractString)
    expected == actual && return true
    a = tryparse(Float64, expected)
    b = tryparse(Float64, actual)
    (isnothing(a) || isnothing(b)) && return false
    (isnan(a) || isnan(b)) && return isnan(a) && isnan(b)
    return isapprox(a, b; rtol = SNAPSHOT_RTOL, atol = SNAPSHOT_ATOL)
end

"""
    compare_snapshot(expected, actual; compare_ri = true)

Compare the long-format rows of one case. Returns a vector of human-readable mismatch
descriptions (empty when the case matches).
"""
function compare_snapshot(expected::AbstractDataFrame, actual::AbstractDataFrame; compare_ri::Bool = true)
    problems = String[]
    exp_cols = Set(expected.column); act_cols = Set(actual.column)
    for col in setdiff(exp_cols, act_cols)
        push!(problems, "column $col missing from output")
    end
    for col in setdiff(act_cols, exp_cols)
        push!(problems, "unexpected column $col in output")
    end
    exp_rows = maximum(expected.row); act_rows = maximum(actual.row)
    exp_rows != act_rows && push!(problems, "expected $exp_rows rows, got $act_rows")
    !isempty(problems) && return problems

    act_lookup = Dict((row.row, row.column) => row.value for row in eachrow(actual))
    for row in eachrow(expected)
        !compare_ri && is_ri_column(row.column) && continue
        got = act_lookup[(row.row, row.column)]
        if !snapshot_values_match(row.value, got)
            push!(problems, "row $(row.row), $(row.column): expected $(row.value), got $got")
        end
    end
    return problems
end
