###########################################################################################
# estimate_didint.jl: the DID-INT estimator                                               #
#                                                                                         #
#   Section 1: didint(), the main function                                                #
#   Section 2: Long differences                                                           #
#   Section 3: ATT(r,t), sub-aggregates and the aggregate ATT                             #
#   Section 4: Regressions and edge-case standard errors                                  #
#   Section 5: Jackknife                                                                  #
#   Section 6: Randomization inference                                                    #
#                                                                                         #
# The first stage is in common_computation.jl, the argument and data checks are in        #
# data_checks.jl and date_helpers.jl, and the engine that recomputes the estimates for    #
# the jackknife and the randomization inference is in batched_engine.jl. The second       #
# stage under common adoption, a single regression, is in common_adoption.jl.             #
#                                                                                         #
# Papers referred to in the comments:                                                     #
#   Karim & Webb (2025), "Good Controls Gone Bad: Difference-in-Differences with          #
#       Covariates" (the DID-INT paper; equation numbers are from this paper)             #
#   Karim, Webb, Austin & Strumpf (2026), "Difference-in-Differences with Unpoolable      #
#       Data" (the UN-DID paper)                                                          #
#   Austin, Strumpf, Karim & Webb (2026), "Which Policy Works, and Where?"                #
#   Callaway & Sant'Anna (2021), "Difference-in-Differences with multiple time periods"   #
#   MacKinnon & Webb (2020), "Randomization inference for difference-in-differences       #
#       with few treated clusters"                                                        #
#   Racine & MacKinnon (2007), "Inference via kernel smoothing of bootstrap P values"     #
#   MacKinnon, Nielsen & Webb (2023), "Cluster-robust inference: A guide to empirical     #
#       practice" and "Fast and reliable jackknife and bootstrap methods for              #
#       cluster-robust inference"                                                         #
###########################################################################################


###########################################################################################
# Section 1: didint(), the main function                                                  #
###########################################################################################

"""
    didint(
           outcome::Union{AbstractString, Symbol},
           region::Union{AbstractString, Symbol},
           time::Union{AbstractString, Symbol},
           data::Union{DataFrame, RConnector.RDataFrame};
           gvar::Union{AbstractString, Symbol, Nothing} = nothing,
           treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing,
           treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing,
           pvar::Union{AbstractString, Symbol, Nothing} = nothing,
           treated_policies::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Nothing} = nothing,
           date_format::Union{AbstractString, Nothing} = nothing,
           covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
           ccc::AbstractString = "int",
           agg::AbstractString = "cohort",
           weighting::AbstractString = "both",
           combine_policies::Bool = false,
           policy_weighting::AbstractString = "equal",
           factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
           ref::Union{Dict{<:AbstractString}, Nothing} = nothing,
           freq::Union{AbstractString, Nothing} = nothing,
           freq_multiplier::Number = 1,
           start_date::Union{AbstractString, Number, Date, Nothing} = nothing,
           end_date::Union{AbstractString, Number, Date, Nothing} = nothing,
           nperm::Number = 999,
           ri_kernel_cutoff::Union{Number, Nothing} = 99,
           seed::Number = rand(1:1000000),
           use_pre_controls::Bool = false,
           notyet::Union{Nothing, Bool} = nothing,
           hc::Union{AbstractString, Number} = "hc1",
           truejack::Bool = false,
           edgecase::Bool = false
          )

The `didint()` function estimates the average effect of treatment on the treated (ATT)
while accounting for covariates that may vary by region, time, or by both region and time simultaneously.

# Details
Under staggered adoption (treated regions with different treatment times) the estimator of
Karim & Webb (2025) is computed in five steps:

1. First stage: a covariate-adjusted mean of the outcome, `λ(r,t)`, is estimated for every region `r`
   and period `t`, with the covariate effects restricted as the `ccc` argument specifies.
2. Long differences: for every region, the change in `λ` between a period `t` and the period just
   before a cohort's treatment time.
3. ATT(r,t): for each treated region `r` and each period `t` from its treatment time on, its long
   difference minus the weighted mean of the long differences of its controls: the never-treated regions
   and, with `notyet = true`, the regions not yet treated at `t`.
4. Sub-aggregate ATTs: weighted means of the ATT(r,t)'s within the groups of the chosen `agg`.
5. Aggregate ATT: the weighted mean of the sub-aggregate ATTs.

With `combine_policies = true`, an optional sixth step pools the ATTs of different policies.

Under common adoption (every treated region treated at the same time) the first stage is the same and
Steps 2 to 5 are replaced by one regression, as in Karim, Webb, Austin & Strumpf (2026, Section 5.1): the
first-stage estimates of every region and period are regressed on region effects, period effects and
the treatment indicator, and the coefficient of the treatment indicator is the ATT. It compares the
periods from treatment on with all the pre-treatment periods, instead of with the period just before
treatment. Under `ccc = "int"` with covariates the regression uses each cell's fitted outcome at
covariate means of the treated regions, which keeps the integration of Karim & Webb (2025). There are
no ATT(r,t)'s and no sub-aggregate ATTs: the result is the aggregate ATT or, with a policy aggregation,
the ATT of each policy, from one such regression per policy on that policy's treated regions and the controls.

The arguments `treated_regions` and `treatment_times` should be entered such that the first element in
`treated_regions` refers to the region treated at the date entered as the first element in `treatment_times`,
the second element in `treated_regions` refers to the region treated at the date entered as the second element
in `treatment_times`, and so on. A single treatment time applies to every treated region.

# Parameters

## Required Parameters
- `outcome::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the outcome of interest.
- `region::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the region membership of the observation.
- `time::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the date of the observation.
- `data::Union{DataFrame, RConnector.RDataFrame}`
    The DataFrame to be used for the analysis.

## Treatment Specification
- `gvar::Union{AbstractString, Symbol, Nothing} = nothing`
    Name of the column which indicates time of first treatment for each region (missing, `0` or `""`
    for never-treated regions). Use either `gvar`, or `treated_regions` and `treatment_times`.
- `treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing`
    A vector of strings or numbers (or a single one) noting the treated region(s), matching the type of the column named by `region`.
- `treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing`
    A vector (or single entry) denoting the associated treatment times of the 'treated_regions'.
- `pvar::Union{AbstractString, Symbol, Nothing} = nothing`
    Name of the column which indicates the policy each region adopts (constant within a region;
    missing, `0`, `"0"` or `""` for never-treated regions). Use either `pvar` or `treated_policies`.
- `treated_policies::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Nothing} = nothing`
    A vector (or single entry) denoting the policies of the 'treated_regions', in the same order. It cannot
    be combined with `gvar` (use `pvar` instead).
    If neither `pvar` nor `treated_policies` is given, every treated region has the same policy.
    Policies only matter for the policy aggregations: controls are never-treated regions (and, with
    `notyet`, not-yet-treated regions) whatever their policy.

## Model Specification
- `ccc::AbstractString = "int"`
    Specify which version of DID-INT should be used.
    Options are: `"hom"`, `"time"`, `"region"`, "`add`", and `"int"`.
    The long differences are the integrated ones of Karim & Webb (2025, eqs. 46-47): the change in a region's
    covariate slopes is evaluated at the treated region's covariate means. That covariate term cancels
    in every ATT(r,t) except under `"int"`, so only `"int"` estimates with covariates depend on it.
- `agg::AbstractString = "cohort"`
    Enter the aggregation method as a string. Each option groups the ATT(r,t)'s differently:
    `"cohort"` (by treatment time), `"simple"` (by treatment time and period), `"region"` (by treated region),
    `"rgt"` (no grouping: one ATT per treated region and period), `"time"` (by periods since treatment),
    `"calendar"` (by period), and the policy aggregations `"policy"`, `"policy_gt"`, `"policy_cohort"`,
    `"policy_calendar"` and `"policy_time"`.
    Every sub-aggregate is a weighted mean of ATT(r,t) estimates, and `agg_att` is a weighted mean of the
    sub-aggregates, so `agg_att` can differ across `agg` options (it does not under `weighting = "att"`
    or `"both"`).
    The policy aggregations form the same sub-aggregates within each policy (`"policy"` has one per
    policy) and report each policy's ATT in `att_p`, on the first row of that policy, instead of `agg_att`.
    Unlike the group effects of Callaway & Sant'Anna (2021), which weight a cohort's post-treatment periods
    equally, `"cohort"` weights them as `weighting` specifies.
    Under common adoption there are no sub-aggregates and `agg` only decides whether one ATT is estimated
    (every option that is not a policy aggregation) or one per policy (every policy aggregation).
- `weighting::AbstractString = "both"`
    Decides which of the three averages behind an estimate are weighted by numbers of observations:
    the controls' long differences within each ATT(r,t) (first), the ATT(r,t)'s within each sub-aggregate
    ATT (second), and the sub-aggregate ATTs within the aggregate ATT (third). `"diff"` weights the first,
    `"att"` the second and third, `"both"` all three, and `"none"` none.
    Options are: `"both"`, `"att"`, `"diff"`, or `"none"`.
    Under common adoption there is one regression instead of three averages: `"none"` weights its
    region-period cells equally, and every other option weights them by their numbers of observations.
- `combine_policies::Bool = false`
    With a policy aggregation, also report the pooled estimate across policies, `att_pool`, the
    `policy_weighting`-weighted mean of the policies' ATTs, with its own inference columns. Its HC standard
    error has (number of policies - 1) degrees of freedom, so two policies give one degree of freedom.
    `att_pool` is the overall ATT across policies for the policy aggregations (they have no `agg_att`).
    With a non-policy aggregation there is nothing to pool and the argument is ignored.
- `policy_weighting::AbstractString = "equal"`
    Weight of each policy in `att_pool`: `"equal"` (the typical policy), `"treated_obs"` (the policy's
    treated observations), `"treated_cells"` (its number of treated region-periods) or `"treated_regions"`
    (its number of treated regions). Only used with `combine_policies = true`.
- `covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing`
    A vector of covariates entered as either strings or symbols (or a single covariate string or symbol),
    or, `nothing` (default). The order of the covariates matters when covariates are collinear: under
    `ccc = "hom"`, `"region"`, `"time"` and `"int"`, a covariate that is a linear combination of covariates
    listed before it is dropped wherever the covariate slopes are estimated (in all the data, in each region,
    in each period, or in each region-period cell). A warning names the dropped covariates under `"hom"`,
    `"region"` and `"time"`, and under `"int"` the ATT(r,t)'s that depend on a dropped covariate.
- `notyet::Union{Nothing, Bool} = nothing`
    Determine if pre-treatment periods from treated regions should be used as controls
    (`use_pre_controls` is an alias). It has no effect under common adoption, where no region is
    treated later than another.
- `factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing`
    The covariates that are categorical although their categories are coded as numbers (names as in `covariates`),
    e.g. `factor = "education"`. Covariates that are strings or categorical arrays are always categorical. A categorical
    covariate becomes one dummy variable for every category but one.
- `ref::Union{Dict{<:AbstractString}, Nothing} = nothing`
    A dictionary specifying which category in a categorical variable should be used
    as the reference (baseline) category. By default, the first category in sorted order (for a categorical
    array, its first level).

## Date Processing & Period Grid Construction
- `date_format::Union{AbstractString, Nothing} = nothing`
    Date format (e.g. "yyyy" or "yyyy-mm-dd") to be used when parsing string dates from
    the time column, or `start_date`, `end_date`, and `treatment_times` arguments.
- `freq::Union{AbstractString, Nothing} = nothing`
    A string indicating the desired timeframe of a period for the analysis.
    Options are: `"year"`, `"month"`, `"week"`, `"day"`.
- `freq_multiplier::Number = 1`
    An integer by which the 'freq' argument should be multiplied, e.g. if a two-year
    period is desired, set `freq = "year"` and `freq_multiplier = 2`.
- `start_date::Union{AbstractString, Number, Date, Nothing} = nothing`
    Any data prior this date is dropped, and serves as the starting date for the period
    grid construction if activated.
- `end_date::Union{AbstractString, Number, Date, Nothing} = nothing`
    Any data after this date is dropped, and serves as the end date for the period
    grid construction if activated.
    A year stands for its first day: `end_date = 2002` drops the data after 1 January 2002.

## Inference
- `nperm::Number = 999`
    The number of unique permutations (not including the initial assignment of treatment times)
    to be considered when performing the randomization inference. If no more than `nperm` unique
    permutations exist, all of them are used.
- `ri_kernel_cutoff::Union{Number, Nothing} = 99`
    When the randomization inference uses fewer than `ri_kernel_cutoff` permutations (because
    `nperm` is that small, or because no more unique permutations exist), its p-values are kernel-smoothed
    (Racine & MacKinnon 2007) instead of counting the placebo estimates at least as large as the observed one.
    Set it to `nothing`, `false` or `0` to never smooth.
- `seed::Number = rand(1:1000000)`
    An integer to set the random seed for the randomization inference procedure. The same seed gives the
    same permutations, as long as the regions are in the same order. When a seed is given, the global random number generator is left untouched (the default seed is drawn from it).
- `hc::Union{AbstractString, Number} = "hc1"`
    Specify which heteroskedasticity-consistent covariance matrix estimator (HCCME) should be used.
    Options are `0`, `1`, `2`, `3`, and `4` (or `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"`, `"hc4"`).
    An ATT(r,t) is estimated from one treated region and its controls, and the treated region's leverage is 1,
    so its HC2, HC3 and HC4 standard errors are `NaN`. The HC standard error of a sub-aggregate or aggregate
    comes from the spread of the estimates it averages and treats them as independent; estimates that
    share control regions are not, so it can be too small. The jackknife and the randomization inference
    do not rely on that independence.
    Under common adoption the HC standard error is that of the treatment indicator's coefficient in the
    regression on region and period effects, which has one observation per region-period cell.
- `truejack::Bool = false`
    When `ccc` is set to either `"add"`, `"time"`, or `"hom"`, then in order to get valid jackknife
    standard errors, we need to re-estimate the DID-INT model from square one (re-running the first stage).
    This is because the covariate effects in those cases depend on values from across regions, so dropping a region will change
    the lambda values, this is not true for the `ccc` options of `"int"` or `"region"`.
- `edgecase::Bool = false`
    When an ATT(r,t) has at least two control regions, its standard error can be calculated
    directly from the regression of differences on the intercept term and treatment indicator. However, when there is only one control
    region for a particular ATT(r,t), the standard error can still be constructed from the variance and covariance terms of the relevant
    means. Calculating these `edgecase` standard errors can be computationally expensive, therefore by default this argument is set to `false`, but
    may be toggled on by setting `edgecase = true`.
    Under `ccc = "int"` with covariates the ATT also depends on the treated region's covariate means, and the `edgecase` standard error
    is conditional on the observed covariates: it treats those means as fixed. Every `edgecase` standard error assumes that observations in different
    region-period cells are independent, as in repeated cross-sections. With panel data, where the same individuals are observed in several
    periods, it omits the covariances between a region's periods, and the `edgecase` standard errors are then generally biased.
    Not available for `ccc = "add"`.
    Under common adoption the regression lacks residual degrees of freedom only with one treated region,
    one control region, one period before treatment and one from treatment on; `edgecase` gives the standard
    error in that case and changes nothing otherwise.

# Returns
A [`DiDIntResult`](@ref). Displaying it prints a summary of the specification, the aggregate ATT and the sub-aggregate ATTs.
Its fields hold the results as tables:

- `agg`: the aggregate ATT (for the policy aggregations, the ATT of each policy and, with `combine_policies = true`, the pooled ATT).
- `sub`: the sub-aggregate ATTs of the chosen `agg`, with the weight of each in the aggregate ATT (`missing` when they are weighted equally and for `agg = "policy"`).
- `att_rt`: the ATT of each treated region in each period from its treatment time on.
- `specs`: the specification that was estimated, including the period length, the date range and the number of permutations used.
- `table`: every result in one wide table (also returned by `DataFrame(result)`).

In `agg` and `sub` the estimates are in the column `att`, with `se` and `pval` (HC standard error and p-value), `jknife_se` and
`jknife_pval` (jackknife standard error and p-value) and `ri_pval` (randomization inference p-value).
`coef(result)`, `stderror(result)` and `coefnames(result)` return the estimates, standard errors and labels as vectors.

The wide table has one row per sub-aggregate ATT:

- The columns identifying the sub-aggregate: `treatment_time` (`"cohort"`), `g1`, `time` and `gvar` (`"simple"`:
  the period before treatment, the period, and the treatment time), `region` (`"region"`), `region`, `gvar` and `t` (`"rgt"`),
  `periods_post_treat` (`"time"`), `t` (`"calendar"`). The policy aggregations add a `policy` column.
- The sub-aggregate ATT, in `att_cohort`, `att_gt`, `att_r`, `att_rgt`, `att_t`, `att_calendar` or `att_p`, and its inference in the
  columns with the same name prefixed by `se_` and `pval_` (HC standard error and p-value), `jknifese_` and `jknifepval_`
  (jackknife standard error and p-value) and `ri_pval_` (randomization inference p-value).
- The aggregate ATT, `agg_att`, with `se_agg_att`, `pval_agg_att`, `jknifese_agg_att`, `jknifepval_agg_att` and `ri_pval_agg_att`,
  on the first row. For the policy aggregations each policy's ATT is in `att_p` (with the same prefixes) on the first row of
  that policy and, with `combine_policies = true`, the pooled ATT is in `att_pool` (with the same prefixes) on the first row and
  each policy's weight in it is in `policy_weights`.
- `nperm`: the number of permutations used in the randomization inference (first row).
- `weights`: the weight of each sub-aggregate in the aggregate ATT (for the policy aggregations, in its policy's ATT). It is empty
  (`missing`; `nothing` in the table passed to the wrappers) when the sub-aggregates are weighted equally, under `weighting = "none"` or `"diff"`, and for `agg = "policy"`.
- `adoption`: `"common"` if every treated region has the same treatment time, otherwise `"staggered"` (as `specs.adoption`).
- `period`, `start_date` and `end_date`: the period length and the date range of the data used.

A jackknife needs at least two treated and two control regions, overall and for each estimate, and the sub-aggregates of
`"region"` and `"rgt"`, which each have a single treated region, never have jackknife standard errors. Estimates that cannot be
computed are `missing`.

Under common adoption `specs.adoption` is `"common"` (otherwise `"staggered"`), `att_rt` is empty, and `sub` is empty unless
a policy aggregation is used. The wide table then has a single row with `agg_att`, its inference columns, `nperm`, `adoption`,
`period`, `start_date` and `end_date`; with a policy aggregation it has the columns of `agg = "policy"`, one row per policy.

# Citations
- Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences with Covariates". https://arxiv.org/abs/2412.14447
- Karim, Webb, Austin & Strumpf (2026). "Difference-in-Differences with Unpoolable Data". https://arxiv.org/abs/2403.15910
- MacKinnon & Webb (2020). "Randomization inference for difference-in-differences with few treated clusters". https://doi.org/10.1016/j.jeconom.2020.04.024
- Racine & MacKinnon (2007). "Inference via kernel smoothing of bootstrap P values". https://doi.org/10.1016/j.csda.2006.11.013
- Callaway & Sant'Anna (2021). "Difference-in-Differences with multiple time periods". https://doi.org/10.1016/j.jeconom.2020.12.001

"""
function didint(outcome::Union{AbstractString, Symbol},
                region::Union{AbstractString, Symbol},
                time::Union{AbstractString, Symbol},
                data;
                gvar::Union{AbstractString, Symbol, Nothing} = nothing,
                treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing,
                treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing,
                pvar::Union{AbstractString, Symbol, Nothing} = nothing,
                treated_policies::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Nothing} = nothing,
                date_format::Union{AbstractString, Nothing} = nothing,
                covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
                ccc::AbstractString = "int",
                agg::AbstractString = "cohort",
                weighting::AbstractString = "both",
                combine_policies::Bool = false,
                policy_weighting::AbstractString = "equal",
                factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
                ref::Union{Dict{<:AbstractString}, Nothing} = nothing,
                freq::Union{AbstractString, Nothing} = nothing,
                freq_multiplier::Number = 1,
                start_date::Union{AbstractString, Number, Date, Nothing} = nothing,
                end_date::Union{AbstractString, Number, Date, Nothing} = nothing,
                nperm::Number = 999,
                ri_kernel_cutoff::Union{Number, Nothing} = 99,
                seed::Number = rand(1:1000000),
                use_pre_controls::Bool = false,
                notyet::Union{Nothing, Bool} = nothing,
                hc::Union{AbstractString, Number} = "hc1",
                wrapper::Union{AbstractString, Nothing} = nothing,
                truejack::Bool = false,
                edgecase::Bool = false
                )

    #--------------------------------------------------------------------------------------
    # Step 1: Check the arguments
    #--------------------------------------------------------------------------------------

    hc = hc_checks(hc)
    wrapper = init_wrapper_check(wrapper)
    data_type_check(data)
    date_format = check_date_format(date_format)
    freq_multiplier = check_positive_integer(freq_multiplier, "freq_multiplier")
    if isnothing(freq) && freq_multiplier != 1
        @warn "'freq_multiplier' is only used together with 'freq'. It is ignored."
    end

    # Let notyet override use_pre_controls
    use_pre_controls = isnothing(notyet) ? use_pre_controls : notyet

    # Column names as strings, whether they were given as strings or symbols
    outcome, region, time, gvar = symbol_to_string(outcome, region, time, gvar)
    covariates = isnothing(covariates) ? covariates : string.(covariates)
    factor = isnothing(factor) ? factor : string.(factor)

    # Region names without spaces around them
    treated_regions = clean_region_names(treated_regions)
    data = clean_region_column(data, region)

    # Treated regions and their treatment times, from gvar or from treated_regions and treatment_times
    treated_regions, treatment_times = gvar_or_treatment_times(gvar, treatment_times, treated_regions, data, region;
                                                              event = false, check = "estimate_didint")
    treated_regions = match_region_type(treated_regions, data, region)

    # Policy of each treated region, from pvar or treated_policies
    region_policies = policy_assignments(pvar, treated_policies, treated_regions, gvar, data, region)

    start_date = start_end_date_checks(start_date, "start_date", date_format)
    end_date = start_end_date_checks(end_date, "end_date", date_format)

    ccc = check_option(ccc, "ccc", ["hom", "time", "region", "add", "int"])
    seed = check_positive_integer(seed, "seed")
    nperm = check_positive_integer(nperm, "nperm")
    ri_kernel_cutoff = check_ri_kernel_cutoff(ri_kernel_cutoff)

    agg = lowercase(agg)
    if agg == "none"
        error("agg = \"none\" has been removed; every agg reports the aggregate ATT in agg_att. Use e.g. agg = \"simple\".")
    end
    agg = check_option(agg, "agg", ["cohort", "region", "simple", "rgt", "time", "calendar",
                                    "policy", "policy_gt", "policy_cohort", "policy_calendar", "policy_time"])
    weighting = check_option(weighting, "weighting", ["both", "none", "att", "diff"])

    # Pooling across policies only exists for the policy aggregations; with any other agg,
    # combine_policies has nothing to pool and is ignored
    policy_weighting = check_option(policy_weighting, "policy_weighting", ["equal", "treated_obs", "treated_cells", "treated_regions"])
    if !combine_policies && policy_weighting != "equal"
        error("'policy_weighting' only applies when 'combine_policies = true'.")
    end
    if !is_policy_agg(agg)
        combine_policies = false
    end

    #--------------------------------------------------------------------------------------
    # Step 2: Clean the data and match its dates to periods
    #--------------------------------------------------------------------------------------

    # Work on a DataFrame that shares the columns of `data`; columns added here are not added to `data`
    data_copy = DataFrame(data; copycols = false)

    # Check that the specified columns exist and can be processed
    data_copy, treatment_times, covariates = validate_data(data_copy, outcome, region, time, covariates, treatment_times, date_format;
                                               warn_missing_covariates = false)

    # Treated regions and treatment times as vectors of the same length, each region listed once.
    # A single treatment time applies to every treated region.
    treated_regions, treatment_times = check_treated_regions(treated_regions, treatment_times)

    # Drop rows with missing values
    data_copy = check_missing_vals(data_copy, region, time, covariates)

    # The region column and treated_regions must both be numbers or both be strings
    validate_region_types(treated_regions, data_copy, region)
    data_copy.region_71X9yTx = data_copy[!, region]
    if (length(unique(data_copy.region_71X9yTx)) == 1)
        error("Not enough non-missing observations: found only 1 region after dropping missing observations.")
    end

    # Convert dates to Date objects and keep the data between start_date and end_date
    data_copy, treatment_times, start_date, end_date, all_times, freq = validate_and_convert_dates(data_copy, time, treatment_times, date_format,
                                                                                                   freq, start_date, end_date)

    # Leave out the treated regions that are not in the data, before their treatment times can
    # affect the periods
    treated_regions, treatment_times = validate_treated_regions(treated_regions, treatment_times, data_copy)

    # How dates are written in warnings and errors
    message_date = message_date_label(data_copy[!, time], date_format)

    # Build the period grid and match every date and treatment time to a period on it
    data_copy, treatment_times, treated_regions, match_to_these_dates, time_to_index, period = perform_date_matching(data_copy, all_times, freq, freq_multiplier,
                                                                                                                    start_date, end_date, treatment_times,
                                                                                                                    treated_regions; date_label = message_date)
    if isempty(treated_regions)
        error("None of the treated regions has a treatment time within the data used (after its first date and no later than its last date).")
    end

    # Added to the messages about ATTs that cannot be computed
    hint = start_date_hint(start_date, all_times, match_to_these_dates; date_label = message_date)

    # Make sure control regions exist (among them the regions treated after the last date).
    # Not-yet-treated regions can only serve as controls when there are at least two treatment times.
    if isempty(setdiff(unique(data_copy.region_71X9yTx), treated_regions))
        if !use_pre_controls
            error("No control regions were found.")
        elseif length(unique(treatment_times)) == 1
            error("No valid control regions were found.")
        end
    end

    # Leave out the treated regions that enter no estimate, for example because they are not
    # observed before their treatment time
    if length(unique(treatment_times)) > 1
        data_copy, treated_regions, treatment_times = drop_unused_treated_regions(data_copy, treated_regions, treatment_times,
                                                                                  match_to_these_dates, time_to_index, use_pre_controls; hint = hint)
    end

    # Common adoption: every treated region is first treated in the same period. The second
    # stage is then a single regression that gives the aggregate ATT, or one per policy with a
    # policy aggregation; there are no sub-aggregates and no not-yet-treated regions.
    common_adoption = length(unique(treatment_times)) == 1
    if common_adoption
        data_copy, treated_regions, treatment_times = drop_treated_regions_without_window(data_copy, treated_regions, treatment_times)
        if isempty(treated_regions)
            error("None of the treated regions is observed both before and from its treatment time.")
        end
        agg = is_policy_agg(agg) ? "policy" : "none"
        use_pre_controls = false
    end

    # Regions as strings from here on (as are treated_regions)
    data_copy, treated_regions = validate_string_treated_regions(data_copy; treated_regions = treated_regions)

    # Keep the period of each observation as a Date (time_dmG5fpM) and as a string (time_71X9yTx)
    data_copy.time_dmG5fpM = data_copy.time_71X9yTx
    data_copy.time_71X9yTx = string.(data_copy.time_71X9yTx)

    # Convert categorical covariates into numeric dummy variable columns
    data_copy, covariates_to_include, covariates = process_covariates(covariates, data_copy, ref, factor)

    # A Float64 outcome column makes the regressions faster than a Union{Number, Missing} one
    data_copy.outcome_71X9yTx = convert(Vector{Float64}, data_copy.outcome_71X9yTx)

    # The edgecase standard errors are not available for ccc = "add" (its first stage is rank deficient)
    if edgecase == true && ccc == "add"
        @warn "'edgecase' standard errors are not available for the 'ccc = add' option."
        edgecase = false
    end

    # Under "int" and "region" deleting a region does not change the other regions' estimates, so
    # the jackknife never needs to re-estimate the first stage
    if ccc in ["int", "region"]
        truejack = false
    end

    #--------------------------------------------------------------------------------------
    # Step 3: First stage. lambda_{r,t}, the covariate-adjusted mean outcome of each region
    # and period (Karim & Webb 2025, eq. 45)
    #--------------------------------------------------------------------------------------

    lambda_df, vcov_lambda, covariate_fit = first_stage(data_copy, ccc, covariates_to_include, hc, edgecase,
                                                        time_to_index = time_to_index, treatment_times = treatment_times,
                                                        match_to_these_dates = match_to_these_dates,
                                                        treated_regions = treated_regions, use_pre_controls = use_pre_controls,
                                                        common_adoption = common_adoption)

    # Policies of the treated regions. They only enter the policy aggregations: controls do not
    # depend on policy, so every other agg treats all treated regions as having one policy.
    policy = (labels = Dict(r => (is_policy_agg(agg) ? region_policies[r] : DEFAULT_POLICY) for r in treated_regions),
              pooled = combine_policies, weighting = policy_weighting)

    if common_adoption

    #--------------------------------------------------------------------------------------
    # Steps 4 to 6 under common adoption: one regression of the first-stage estimates on
    # region effects, period effects and the treatment indicator gives the ATT (Karim, Webb,
    # Austin & Strumpf 2026, Section 5.1), with its HC standard error, its jackknife and its
    # randomization inference. There are no ATT(r,t)'s.
    #--------------------------------------------------------------------------------------

    results, randomize = common_adoption_second_stage(lambda_df, covariate_fit, vcov_lambda, data_copy, treatment_times[1],
                                                      policy, is_policy_agg(agg), ccc, covariates_to_include, weighting, hc,
                                                      truejack, nperm, ri_kernel_cutoff, seed)
    att_rt = DataFrame()

    else

    # Integrated long differences (Karim & Webb 2025, eqs. 46-47) add a covariate term to each
    # long difference. It cancels in ATT(r,t) for every ccc except "int": it is zero for "hom"
    # and "region", and for "time" and "add" the treated region and its controls carry the same
    # time slopes at the same covariate means. So it is only applied under "int" with covariates.
    integration = (ccc == "int" && !isempty(covariates_to_include)) ? covariate_fit : nothing

    #--------------------------------------------------------------------------------------
    # Step 4: Long differences of the lambdas
    #--------------------------------------------------------------------------------------

    # diff_df holds the long differences of the treated regions and of their controls;
    # ri_diff_df the extra ones that randomization inference needs
    diff_df, ri_diff_df = construct_diff_df(lambda_df, treated_regions, treatment_times, time_to_index, match_to_these_dates,
                                             use_pre_controls, data_copy; hint = hint)

    # Randomization inference is only possible if every region has every long difference
    # and every treated region is observed in the period before its treatment
    region_periods = Set(zip(data_copy.region_71X9yTx, data_copy.time_dmG5fpM))
    has_base_period = all((r, match_to_these_dates[time_to_index[g] - 1]) in region_periods
                          for (r, g) in zip(treated_regions, treatment_times))
    randomize = check_prior_to_ri(diff_df, ri_diff_df, has_base_period)

    #--------------------------------------------------------------------------------------
    # Step 5: ATT(r,t) for every treated region and post-treatment period (Karim & Webb 2025,
    # eq. 48), then the sub-aggregates of the chosen agg and the aggregate ATT, all weighted
    # means of ATT(r,t)'s (eq. 49)
    #--------------------------------------------------------------------------------------

    # Warn where the data leave an ATT(r,t) undetermined: under "int", the ATT(r,t)'s that
    # depend on covariates dropped from a cell's regression; under "add", rank deficiency
    # beyond the split of the slopes between regions and periods
    isnothing(integration) || warn_dropped_covariates_int(integration, diff_df; date_label = message_date)
    ccc == "add" && warn_additive_identification(covariate_fit, diff_df, weighting)

    att_rt = build_att_rt(diff_df, weighting, hc, vcov_lambda; integration = integration, policies = policy.labels)
    results = sub_aggregate_results(att_rt, agg, weighting, hc; pooled = policy.pooled)
    if is_policy_agg(agg)
        # Each policy's ATT and, with combine_policies, the pooled ATT across policies
        results = policy_att_results(results, att_rt, agg, weighting, hc, policy)
    else
        results = aggregate_att(results, agg, weighting, hc)
    end

    #--------------------------------------------------------------------------------------
    # Step 6: Jackknife and randomization inference. Both recompute the same weighted means,
    # on each deletion of a region and on each permutation of the treatment assignment.
    #--------------------------------------------------------------------------------------

    results = jackknife_procedure(results, att_rt, diff_df, agg, weighting, use_pre_controls,
                                  truejack, data_copy, ccc, covariates_to_include, treated_regions, treatment_times,
                                  time_to_index, match_to_these_dates; integration = integration, policy = policy)
    if randomize
        results = randomization_inference(results, att_rt, vcat(diff_df, ri_diff_df), agg, weighting,
                                          use_pre_controls, treated_regions, treatment_times, nperm, ri_kernel_cutoff, seed;
                                          integration = integration, policy = policy)
    end

    end

    #--------------------------------------------------------------------------------------
    # Step 7: Add the adoption type, the period length and the date range to the results
    #--------------------------------------------------------------------------------------

    results.adoption .= common_adoption ? "common" : "staggered"
    if isnothing(date_format) || date_format == "yyyy"
        date_format = assume_date_format(period)
    end
    results.period .= string(period)
    first_date, last_date = extrema(data_copy.date_71X9yTx)
    results.start_date .= parse_date_to_string_didint(first_date, date_format)
    results.end_date .= parse_date_to_string_didint(last_date, date_format)

    #--------------------------------------------------------------------------------------
    # Step 8: Return the results. The Stata and R wrappers receive the table of results as
    # it is; otherwise it is arranged into a DiDIntResult (see results.jl).
    #--------------------------------------------------------------------------------------

    if wrapper in ("stata", "r")
        return wrapper_check(results, wrapper)
    end
    specs = (outcome = outcome, covariates = String.(covariates),
             ccc = ccc, agg = agg, adoption = common_adoption ? "common" : "staggered", weighting = weighting,
             notyet = use_pre_controls, hc = hc, truejack = truejack, edgecase = edgecase,
             combine_policies = combine_policies, policy_weighting = policy_weighting,
             nperm = randomize ? Int(results.nperm[1]) : missing, ri_kernel_cutoff = ri_kernel_cutoff, seed = seed,
             period = results.period[1], start_date = results.start_date[1], end_date = results.end_date[1])
    return DiDIntResult(results, att_rt, specs)
end

###########################################################################################
# Section 2: Long differences                                                             #
#                                                                                         #
# A long difference is the change in a region's lambda between a period t and g1, the      #
# period just before a cohort's treatment time g (Karim & Webb 2025, eq. 46). Each        #
# (t, g1) pair is a "cell" of cohort g. The treated regions of cohort g and their          #
# controls each have one long difference per cell.                                        #
###########################################################################################

function long_difference_rows(region::AbstractString, t::AbstractVector, g1::AbstractVector, treated_time::AbstractVector,
                              treat::Int, lambdas::AbstractDict, n_obs::AbstractDict)

    # Long differences of one region in the cells (t[j], g1[j]) of the cohorts treated_time[j]:
    #   diff        lambda_{r,t} - lambda_{r,g1} (missing if the region is not observed in t or g1)
    #   n           observations behind the long difference, n_{r,t} + n_{r,g1}
    #   n_t         observations in period t, n_{r,t}
    #   lambda_idx  positions of (lambda_{r,g1}, lambda_{r,t}) in the covariance matrix of the
    #               lambdas, always in that order (edge_case_se relies on it)
    # `treat` labels the rows: 1 treated, 0 control, -1 only used by randomization inference.
    diffs = Vector{Union{Float64, Missing}}(missing, length(t))
    lambda_indices = Vector{Union{Tuple{Int, Int}, Missing}}(missing, length(t))
    n = Vector{Int}(undef, length(t))
    n_t = Vector{Int}(undef, length(t))
    for j in eachindex(t)
        lambda_t = get(lambdas, (region, t[j]), nothing)
        lambda_g1 = get(lambdas, (region, g1[j]), nothing)
        if !isnothing(lambda_t) && !isnothing(lambda_g1)
            diffs[j] = lambda_t.lambda - lambda_g1.lambda
            lambda_indices[j] = (lambda_g1.index, lambda_t.index)
        end
        n_t[j] = get(n_obs, (region, t[j]), 0)
        n[j] = n_t[j] + get(n_obs, (region, g1[j]), 0)
    end
    return DataFrame(region = region, treated_time = treated_time, t = t, g1 = g1, diff = diffs, treat = treat,
                     n = n, n_t = n_t, lambda_idx = lambda_indices)
end

function construct_diff_df(lambda_df, treated_regions, treatment_times, time_to_index, match_to_these_dates, use_pre_controls,
                           data_copy; jackknife = false, without = nothing, hint = "")

    # Build the long differences behind every ATT(r,t). Returns
    #   diff_df     the long differences of the treated regions in their own cohort's cells
    #               (treat = 1) and those of their controls in the same cells (treat = 0)
    #   ri_diff_df  the long differences of the treated regions in the cells of the other cohorts
    #               (treat = -1), which randomization inference needs to give a region another
    #               region's treatment time
    # With `jackknife = true` the region `without` has been deleted: only diff_df is returned.

    if jackknife
        mask = treated_regions .!= without
        treated_regions = treated_regions[mask]
        treatment_times = treatment_times[mask]
    end

    # Lookups: each region-period's lambda with its position in the covariance matrix of the
    # lambdas, and its number of observations
    lambdas = Dict((lambda_df.region[i], lambda_df.time[i]) => (lambda = Float64(lambda_df.lambda[i]), index = Int(lambda_df.lambda_index[i]))
                   for i in 1:nrow(lambda_df))
    cell_counts = combine(groupby(data_copy, [:region_71X9yTx, :time_dmG5fpM]), nrow => :n)
    n_obs = Dict(zip(zip(cell_counts.region_71X9yTx, cell_counts.time_dmG5fpM), cell_counts.n))

    empty_diff_df() = DataFrame(region = String[], treated_time = Date[], t = Date[], g1 = Date[], diff = Float64[],
                                treat = Int[], n = Int[], n_t = Int[], lambda_idx = Union{Tuple{Int, Int}, Missing}[])
    periods_since_treatment(df) = [time_to_index[t] - time_to_index[g] for (t, g) in zip(df.t, df.treated_time)]

    # Treated regions: one long difference for every period after g1 in which the region is observed
    pieces = DataFrame[]
    for (r, g) in zip(treated_regions, treatment_times)
        g1 = match_to_these_dates[time_to_index[g] - 1]
        t = sort(lambda_df.time[(lambda_df.region .== r) .& (lambda_df.time .> g1)])
        push!(pieces, long_difference_rows(r, t, fill(g1, length(t)), fill(g, length(t)), 1, lambdas, n_obs))
    end
    diff_df = vcat(empty_diff_df(), pieces...)

    # Control regions: the same cells as the treated regions
    cells = unique(select(diff_df, :t, :g1, :treated_time))
    unique_regions = unique(lambda_df.region)
    control_regions = setdiff(unique_regions, treated_regions)
    pieces = [long_difference_rows(c, cells.t, cells.g1, cells.treated_time, 0, lambdas, n_obs) for c in control_regions]
    diff_df = vcat(diff_df, pieces...)
    diff_df.time_since_treatment = periods_since_treatment(diff_df)

    # Treated regions in the cells of the other cohorts, for randomization inference (and, with
    # use_pre_controls, as not-yet-treated controls)
    if !jackknife || use_pre_controls
        pieces = DataFrame[]
        for (r, g) in zip(treated_regions, treatment_times)
            other_cells = unique(select(diff_df[(diff_df.region .!= r) .& (diff_df.treated_time .!= g), :], :t, :g1, :treated_time))
            push!(pieces, long_difference_rows(r, other_cells.t, other_cells.g1, other_cells.treated_time, -1, lambdas, n_obs))
        end
        ri_diff_df = vcat(empty_diff_df(), pieces...)
        ri_diff_df.time_since_treatment = periods_since_treatment(ri_diff_df)
    end

    # With use_pre_controls, a treated region is a control in the cells of other cohorts whose
    # period t comes before its own treatment time: move those rows to diff_df
    if use_pre_controls
        for (t,r) in zip(treatment_times, treated_regions)
            ri_diff_df[ri_diff_df.region .== r .&& ri_diff_df.t .< t, "treat"] .= 0
        end
        diff_df = vcat(diff_df, ri_diff_df[ri_diff_df.treat .== 0,:])
        ri_diff_df = ri_diff_df[ri_diff_df.treat .== -1,:]
        unique_regions = unique(diff_df.region)
        control_regions = setdiff(unique_regions, treated_regions)
        if isempty(control_regions)
            # Without never-treated regions, drop the cells that have no treated-control pair
            diff_df = subset(
                        groupby(diff_df, [:t, :g1]),
                        :treat => x -> any(x .== 1) && any(x .== 0)
                      )
            ri_diff_df = semijoin(ri_diff_df, diff_df, on=[:t, :g1])
        end
    end

    # Drop missing long differences, and then the cells left without a treated-control pair
    if any(ismissing.(diff_df.diff))
        diff_df = dropmissing(diff_df, :diff)
        diff_df = subset(
                        groupby(diff_df, [:t, :g1]),
                        :treat => x -> any(x .== 1) && any(x .== 0)
                      )
        if nrow(diff_df) == 0 && !jackknife
            error("Could not find a single pair of non-missing valued treated & untreated differences for the same (g,t) group.\nUnable to compute any ATTs.$hint")
        end
        if !jackknife
            ri_diff_df = semijoin(ri_diff_df, diff_df, on=[:t, :g1])
            ri_diff_df = dropmissing(ri_diff_df, :diff)
        end
    end

    if !jackknife
        return diff_df, ri_diff_df
    end
    return diff_df

end

function check_prior_to_ri(diff_df, ri_diff_df, has_base_period)

    # Randomization inference gives every region every cohort's treatment time in turn, so it
    # needs each region's long difference in every cell. Returns false, with a warning, if a
    # region lacks one, or if a treated region (which is then only used as a not-yet-treated
    # control) is not observed in the period before its own treatment.
    combined_df = vcat(diff_df, ri_diff_df)
    required_cells = Set(zip(combined_df.t, combined_df.g1))
    cells_of_region = Dict{String, Set{Tuple{Date, Date}}}(r => Set{Tuple{Date, Date}}() for r in unique(combined_df.region))
    for (r, t, g1, diff) in zip(combined_df.region, combined_df.t, combined_df.g1, combined_df.diff)
        ismissing(diff) || push!(cells_of_region[r], (t, g1))
    end
    randomize = has_base_period && all(length(cells) == length(required_cells) for cells in values(cells_of_region))
    if !randomize
        @warn "Randomization inference cannot be performed.\nDid not find all the non-missing values for differences required to implement randomization inference procedure."
    end
    return randomize
end

function long_difference_lookup(long_diffs::AbstractDataFrame)

    # (region, t, g1) => (diff, n, n_t) for every non-missing long difference
    lookup = Dict{Tuple{String, Date, Date}, NamedTuple{(:diff, :n, :n_t), Tuple{Float64, Float64, Float64}}}()
    for row in eachrow(long_diffs)
        ismissing(row.diff) && continue
        lookup[(row.region, row.t, row.g1)] = (diff = Float64(row.diff), n = Float64(row.n), n_t = Float64(row.n_t))
    end
    return lookup
end

###########################################################################################
# Section 3: ATT(r,t), sub-aggregates and the aggregate ATT                               #
#                                                                                         #
# ATT(r,t) is estimated for every treated region r and post-treatment period t (Karim &    #
# Webb 2025, eq. 48). Every sub-aggregate is a weighted mean of ATT(r,t)'s and the        #
# aggregate ATT a weighted mean of sub-aggregates (eq. 49; Callaway & Sant'Anna 2021),    #
# so no regression ever pools long differences from different cells.                      #
###########################################################################################

# For each aggregation: the suffix of its sub-aggregate columns (att_cohort, se_att_cohort, ...)
# and its key columns as (results column, ATT(r,t) table column, element type). The key columns
# define the groups of ATT(r,t)'s that are averaged. The results columns are the public output
# names that the Stata and R wrappers rely on.
const SUB_AGG_SPECS = Dict(
    "cohort"   => (suffix = "att_cohort", keys = [(:treatment_time, :gvar, Date)]),
    "simple"   => (suffix = "att_gt", keys = [(:g1, :g1, Date), (:time, :t, Date), (:gvar, :gvar, Date)]),
    "region"   => (suffix = "att_r", keys = [(:region, :region, String)]),
    "rgt"      => (suffix = "att_rgt", keys = [(:region, :region, String), (:gvar, :gvar, Date), (:t, :t, Date)]),
    "time"     => (suffix = "att_t", keys = [(:periods_post_treat, :periods_post_treat, Float64)]),
    "calendar" => (suffix = "att_calendar", keys = [(:t, :t, Date)]),
    # Policy aggregations (Austin, Strumpf, Karim & Webb 2026): the same groups within each
    # policy. "policy" has one sub-aggregate per policy, the policy's ATT itself.
    "policy"          => (suffix = "att_p", keys = [(:policy, :policy, String)]),
    "policy_gt"       => (suffix = "att_gt", keys = [(:policy, :policy, String), (:g1, :g1, Date), (:time, :t, Date), (:gvar, :gvar, Date)]),
    "policy_cohort"   => (suffix = "att_cohort", keys = [(:policy, :policy, String), (:treatment_time, :gvar, Date)]),
    "policy_calendar" => (suffix = "att_calendar", keys = [(:policy, :policy, String), (:t, :t, Date)]),
    "policy_time"     => (suffix = "att_t", keys = [(:policy, :policy, String), (:periods_post_treat, :periods_post_treat, Float64)]),
)

is_policy_agg(agg::AbstractString) = startswith(agg, "policy")

# Columns of the ATT(r,t) table that define the groups of an aggregation
group_columns(agg::AbstractString) = [att_col for (_, att_col, _) in SUB_AGG_SPECS[agg].keys]

# Inference columns reported for an estimate column, e.g. "att_p" -> "se_att_p", ...
inference_columns(estimate::AbstractString) = [prefix * estimate for prefix in ["se_", "pval_", "jknifese_", "jknifepval_", "ri_pval_"]]

# Policy options when none are given: one common policy, no pooling
default_policy_options(treated_regions) = (labels = Dict(r => DEFAULT_POLICY for r in treated_regions),
                                          pooled = false, weighting = "equal")

# The (cohort, period) cells of the observed ATT(r,t)'s, with their base period and event time
att_rt_cells(att_rt::DataFrame) = sort(unique(att_rt[:, [:gvar, :t, :g1, :periods_post_treat]]), [:gvar, :t])

function result_key(results::DataFrame, i::Integer, agg::AbstractString)

    # Key tuple of results row i, with the event time as an Int as in the ATT(r,t) table
    return Tuple(coltype === Float64 ? Int(results[i, col]) : results[i, col]
                 for (col, _, coltype) in SUB_AGG_SPECS[agg].keys)
end

function init_results(agg::AbstractString, nrows::Integer; pooled::Bool = false)

    # Results DataFrame with the public column names in their order: key columns, sub-aggregate
    # ATT, top-level ATT and its inference, sub-aggregate inference, weights.
    # The top-level ATT is the aggregate ATT (agg_att) for the non-policy aggregations. For the
    # policy aggregations it is each policy's ATT (att_p, on the first row of the policy; for
    # agg = "policy" it is the sub-aggregate itself) and, with `pooled`, the pooled ATT across
    # policies (att_pool) with each policy's weight in it (policy_weights).
    float_column() = Vector{Union{Missing, Float64}}(missing, nrows)
    spec = SUB_AGG_SPECS[agg]
    top_level = String[]
    if !is_policy_agg(agg)
        top_level = ["agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att", "jknifepval_agg_att", "ri_pval_agg_att"]
    else
        agg != "policy" && append!(top_level, vcat("att_p", inference_columns("att_p")))
        pooled && append!(top_level, vcat("att_pool", inference_columns("att_pool")))
    end

    results = DataFrame()
    for (col, _, coltype) in spec.keys
        results[!, col] = coltype === Float64 ? float_column() : Vector{coltype}(undef, nrows)
    end
    results[!, spec.suffix] = float_column()
    for col in vcat(top_level, "nperm", inference_columns(spec.suffix))
        results[!, col] = float_column()
    end
    results.weights = Vector{Union{Nothing, Float64}}(nothing, nrows)
    if pooled
        results.policy_weights = float_column()
    end
    return results
end

function control_weights(long_diffs::DataFrame, weighting::AbstractString)

    # Weights of the long differences in an ATT(r,t) regression: their observation counts n
    # under weighting = "diff" or "both", otherwise unweighted. The treated region's own weight
    # cancels, so these only weight the controls against each other.
    if in(weighting, ["diff", "both"])
        W = convert(Vector{Float64}, long_diffs.n)
        W ./= sum(W)
        return W
    else
        return fill(nothing, nrow(long_diffs))
    end
end

function slope_change_term(fit::CovariateFit, source_region, t, g1, target_region)

    # Covariate term of an integrated long difference (Karim & Webb 2025, eqs. 46-47):
    # (gamma_{source,t} - gamma_{source,g1})' xbar_{target,t}, the change in the source region's
    # slopes evaluated at the target (treated) region's period-t covariate means. Because f(X) is
    # linear, integrating over the target's covariate distribution reduces to its mean.
    return dot(fit.slopes[(source_region, t)] .- fit.slopes[(source_region, g1)], fit.xbar[(target_region, t)])
end

function dropped_covariate_effects(fit::CovariateFit, diff_df::DataFrame)

    # ccc = "int": the ATT(r,t)'s that depend on which covariates a cell's regression drops.
    # A cell k that drops covariates (they do not vary there, or are collinear with covariates
    # listed before them) has slopes that its data do not determine: any multiple of a vector
    # n in the null space of its centered covariates can be added to them without changing its
    # fit. Its fitted value at covariate values x, ybar_k + gamma_k' (x - xbar_k), is the same
    # for all of those slopes if and only if n' (x - xbar_k) = 0 for every such n.
    # In ATT(r,t) the cells (r,g1), (c,t) and (c,g1) of the treated region r and of each of its
    # controls c are evaluated at x = xbar_{r,t} (Karim & Webb 2025, eqs. 46-47). The treated
    # cell (r,t) is evaluated at its own means and is never affected.
    # The condition is tested with a relative tolerance: |n' (xbar_{r,t} - xbar_k)| must not
    # exceed IDENTIFICATION_RTOL times sum_i |n_i| scale_i, where scale_i is the root mean
    # square of covariate i over the data.
    # Returns one entry per (ATT(r,t), cell) pair that fails it, with the covariates dropped in
    # that cell that are responsible, and for each whether it was dropped for being collinear
    # with covariates entered before it (true) or for not varying in the cell (false).
    effects = NamedTuple{(:region, :t, :cell, :covariates, :collinear),
                         Tuple{String, Date, Tuple{String, Date}, Vector{String}, Vector{Bool}}}[]
    isempty(fit.null_space) && return effects

    # For every cell that drops covariates and every vector n of its basis: n' xbar_k, the
    # tolerance, the dropped covariate that the vector belongs to (its last non-zero entry), and
    # whether it is collinear with others (n has other non-zero entries; a covariate that does
    # not vary in the cell has the unit vector, see null_space_basis)
    checks = Dict(cell => (basis = basis, own = basis' * fit.xbar[cell],
                           tolerance = IDENTIFICATION_RTOL .* (abs.(basis)' * fit.covariate_scale),
                           dropped = [fit.covariates[findlast(!iszero, n)] for n in eachcol(basis)],
                           collinear = [count(!iszero, n) > 1 for n in eachcol(basis)])
                  for (cell, basis) in fit.null_space)

    # Add an entry if the fitted value of `cell` at the covariate means `target` of ATT(r,t)
    # depends on the cell's dropped covariates
    function check!(r, t, target, cell)
        check = get(checks, cell, nothing)
        isnothing(check) && return nothing
        fails = [abs(dot(view(check.basis, :, j), target) - check.own[j]) > check.tolerance[j] for j in eachindex(check.own)]
        any(fails) && push!(effects, (region = r, t = t, cell = cell, covariates = check.dropped[fails],
                                      collinear = check.collinear[fails]))
        return nothing
    end

    control_regions = Dict{Tuple{Date, Date}, Vector{String}}()
    for row in findall(diff_df.treat .== 0)
        push!(get!(control_regions, (diff_df.t[row], diff_df.g1[row]), String[]), diff_df.region[row])
    end
    for row in findall(diff_df.treat .== 1)
        r, t, g1 = diff_df.region[row], diff_df.t[row], diff_df.g1[row]
        target = fit.xbar[(r, t)]
        check!(r, t, target, (r, g1))
        for c in get(control_regions, (t, g1), String[])
            check!(r, t, target, (c, t))
            check!(r, t, target, (c, g1))
        end
    end
    return effects
end

function affected_att_list(effects, diff_df::DataFrame, date_label)

    # The ATT(r,t)'s found by dropped_covariate_effects as text, by treated region with the
    # periods in parentheses, such as "34 (2000); 57 (1998 to 2000, 2002)". A range has every
    # period from its first to its last that has an ATT for that region.
    affected = Set((e.region, e.t) for e in effects)
    treated = diff_df.treat .== 1
    by_region = map(sort(unique(e.region for e in effects))) do r
        periods = sort(unique(diff_df.t[treated .& (diff_df.region .== r)]))
        ranges, i = String[], 1
        while i <= length(periods)
            if !((r, periods[i]) in affected)
                i += 1
                continue
            end
            j = i
            while j < length(periods) && (r, periods[j + 1]) in affected
                j += 1
            end
            push!(ranges, i == j ? date_label(periods[i]) : "$(date_label(periods[i])) to $(date_label(periods[j]))")
            i = j + 1
        end
        "$r ($(join(ranges, ", ")))"
    end
    return join(by_region, "; ")
end

function warn_dropped_covariates_int(fit::CovariateFit, diff_df::DataFrame; date_label = string)

    # One warning with the ATT(r,t)'s found by dropped_covariate_effects and the covariates
    # responsible. The reasons given for dropping them are only those that occur:
    # not varying within a cell, or being collinear with covariates entered before them.
    # Nothing is said about covariates that are dropped without affecting any ATT(r,t).
    effects = dropped_covariate_effects(fit, diff_df)
    isempty(effects) && return nothing
    n_att = length(unique((e.region, e.t) for e in effects))
    responsible = unique(vcat([e.covariates for e in effects]...))
    covariate_list = join(fit.covariates[sort([findfirst(==(c), fit.covariates) for c in responsible])], ", ")
    any_constant = any(!c for e in effects for c in e.collinear)
    any_collinear = any(c for e in effects for c in e.collinear)
    reason = any_constant && any_collinear ? "do not vary within those cells or are collinear with other covariates there" :
             any_constant ? "do not vary within those cells" : "are collinear with other covariates within those cells"
    order = any_collinear ? " Which of the collinear covariates is dropped depends on the order in which they are " *
                            "entered in 'covariates'." : ""
    @warn "Under ccc = \"int\", $n_att ATT(r,t) estimate" * (n_att == 1 ? " rests" : "s rest") *
          " on the assumption that some covariates have no effect in certain region-period cells: " * covariate_list *
          ". These covariates " * reason * ", so their effects there cannot be estimated, yet the cells are " *
          "evaluated at the treated region's covariate means, where the covariates take other values." * order *
          " ATT(r,t)'s affected, by region and period: " * affected_att_list(effects, diff_df, date_label) * "."
    return nothing
end

function additive_att_shifts(shift::AbstractDict, diff_df::DataFrame, weighting::AbstractString)

    # The change in every ATT(r,t) when each cell's lambda changes by shift[cell] (ccc = "add",
    # where ATT(r,t) only depends on the lambdas): the change in the treated region's long
    # difference minus the weighted mean of the changes in its controls' long differences,
    # with the weights that build_att_rt uses. Returns one value per treated long difference
    # that has a control.
    long_difference_shift(row) = shift[(diff_df.region[row], diff_df.t[row])] - shift[(diff_df.region[row], diff_df.g1[row])]
    control_rows = Dict{Tuple{Date, Date}, Vector{Int}}()
    for row in findall(diff_df.treat .== 0)
        push!(get!(control_rows, (diff_df.t[row], diff_df.g1[row]), Int[]), row)
    end
    changes = Float64[]
    for row in findall(diff_df.treat .== 1)
        controls = get(control_rows, (diff_df.t[row], diff_df.g1[row]), Int[])
        isempty(controls) && continue
        v = weighting in ["diff", "both"] ? Float64.(diff_df.n[controls]) : ones(length(controls))
        push!(changes, long_difference_shift(row) - sum(v .* long_difference_shift.(controls)) / sum(v))
    end
    return changes
end

function additive_warning_text(fit::CovariateFit)

    # The parts of the ccc = "add" warning that do not depend on what is affected: how it
    # opens, the list of the covariates behind a set of directions, and the likely causes
    opening = "Under ccc = \"add\" the covariate slopes are less well determined than usual: the first-stage regression " *
              "has rank $(fit.additive_rank[1]) where $(fit.additive_rank[2]) is expected. The covariate-adjusted means " *
              "(the lambdas) are therefore not uniquely determined: they depend on which of the equally good " *
              "least-squares solutions is used. "
    involved(shifts) = join(unique(vcat([shift.covariates for shift in shifts]...)), ", ")
    causes = " Likely causes: a covariate that does not vary within any region-period cell of some region or of some " *
             "period, or covariates that are collinear within cells."
    return (opening = opening, involved = involved, causes = causes)
end

function warn_additive_identification(fit::CovariateFit, diff_df::Union{DataFrame, Nothing} = nothing,
                                      weighting::AbstractString = "both")

    # ccc = "add": one warning if the first-stage regression leaves the ATT(r,t)'s undetermined.
    # For every direction in which the lambdas can move (see additive_lambda_shifts!), the
    # ATT(r,t)'s are recomputed with the lambdas moved along it. Under "add" the ATT(r,t)'s are
    # linear in the lambdas, so the change is the ATT(r,t) of the shifts themselves, and since
    # every least-squares solution is the package's solution plus a combination of these
    # directions, the ATTs are unique if and only if no direction changes them. An ATT(r,t)
    # counts as changed when it moves by more than IDENTIFICATION_RTOL times the largest shift
    # of a lambda. If none changes, nothing is said: the lambdas are not unique, but every
    # solution gives the same ATTs (for example a covariate that is constant within the cells
    # of a region and over time shifts every lambda of that region by the same amount, which
    # cancels in its long differences).
    # Without `diff_df` (didint_plot, which shows the lambdas themselves) the warning only says
    # that the lambdas are not uniquely determined.
    isempty(fit.lambda_shifts) && return nothing
    opening, involved, causes = additive_warning_text(fit)
    if isnothing(diff_df)
        @warn opening * "Covariates involved: " * involved(fit.lambda_shifts) * "." * causes
        return nothing
    end

    affecting = eltype(fit.lambda_shifts)[]
    changed = falses(count(diff_df.treat .== 1))
    for direction in fit.lambda_shifts
        changes = additive_att_shifts(direction.shift, diff_df, weighting)
        moved = abs.(changes) .> IDENTIFICATION_RTOL * maximum(abs, values(direction.shift))
        if any(moved)
            push!(affecting, direction)
            changed[1:length(moved)] .|= moved
        end
    end
    n_changed = count(changed)
    n_changed == 0 && return nothing
    @warn opening * "The ATT estimates are affected: $n_changed ATT(r,t) estimate" * (n_changed == 1 ? " depends" : "s depend") *
          " on the solution used. Covariates involved: " * involved(affecting) * "." * causes
    return nothing
end

function build_att_rt(diff_df::DataFrame, weighting::AbstractString, hc::AbstractString, vcov_lambda;
                      integration::Union{CovariateFit, Nothing} = nothing,
                      policies::Union{AbstractDict, Nothing} = nothing)

    # The ATT(r,t) table: one row per treated region r and post-treatment period t, with
    #   ATT(r,t) = long difference of r - weighted mean of the long differences of its controls
    # (Karim & Webb 2025, eq. 48). It is computed as the treat coefficient of the weighted
    # regression of the long differences on [1, treat], using r's long difference and those of
    # the controls in the same (t, g1) cell, which also gives its HC standard error.
    # With `integration`, every long difference in the regression gains its covariate term
    # evaluated at r's covariate means (eqs. 46-47), so a control's long difference depends
    # on the treated region it is compared with.
    # The single treated row has leverage 1, so HC2-HC4 standard errors are NaN. With exactly
    # two rows (one control) the regression SE is degenerate and the edge-case SE is used
    # instead. An (r,t) without a control or whose regression cannot be estimated is dropped.
    # `policies` gives each treated region's policy (one common policy if not given); the
    # controls do not depend on it.
    treated = sort(diff_df[diff_df.treat .== 1, :], [:region, :treated_time, :t])
    nrows = nrow(treated)
    float_column() = Vector{Union{Missing, Float64}}(missing, nrows)
    att_rt = DataFrame(region = treated.region, gvar = treated.treated_time, t = treated.t, g1 = treated.g1,
                       periods_post_treat = treated.time_since_treatment,
                       policy = String[isnothing(policies) ? DEFAULT_POLICY : policies[r] for r in treated.region],
                       att = float_column(), se = float_column(), pval = float_column(),
                       n_t = treated.n_t, n = treated.n, n_controls = zeros(Int, nrows))

    # Rows of the control long differences of each (t, g1) cell
    control_rows = Dict{Tuple{Date, Date}, Vector{Int}}()
    for row in findall(diff_df.treat .== 0)
        push!(get!(control_rows, (diff_df.t[row], diff_df.g1[row]), Int[]), row)
    end

    for i in 1:nrows
        controls = diff_df[get(control_rows, (treated.t[i], treated.g1[i]), Int[]), :]
        att_rt.n_controls[i] = nrow(controls)
        nrow(controls) == 0 && continue
        temp = vcat(treated[i:i, :], controls)
        X = convert(Matrix{Float64}, hcat(ones(nrow(temp)), temp.treat))
        Y = convert(Vector{Float64}, temp.diff)
        if !isnothing(integration)
            Y .+= [slope_change_term(integration, source, treated.t[i], treated.g1[i], treated.region[i]) for source in temp.region]
        end
        result_dict = final_regression_results(X, Y, W = control_weights(temp, weighting), hc = hc)
        att_rt.att[i] = result_dict["beta_hat"]
        if length(Y) != 2
            att_rt.se[i] = result_dict["beta_hat_se"]
        elseif isnothing(integration)
            att_rt.se[i] = edge_case_se(temp.lambda_idx, vcov_lambda)
        else
            att_rt.se[i] = edge_case_se_integrated(integration, treated.region[i], controls.region[1], treated.t[i], treated.g1[i])
        end
        att_rt.pval[i] = result_dict["pval_att"]
    end
    att_rt = att_rt[(att_rt.n_controls .> 0) .& .!ismissing.(att_rt.att), :]
    if nrow(att_rt) == 0
        error("Could not estimate a single ATT(r,t): no treated region has a long difference with a valid control in the same period.")
    end
    return att_rt
end

function treated_unit_weights(att_rt::AbstractDataFrame, weighting::AbstractString)

    # Weight u_{r,t} of each ATT(r,t) within its sub-aggregate: n_{r,t}, the treated region's
    # observations in period t, under weighting = "att" or "both", and 1 otherwise. With these
    # weights a sub-aggregate is the effect on the average treated observation of its group
    # (the weights pi_{r|g,t} of Austin, Strumpf, Karim & Webb 2026, Section 3.1).
    # The three averages and what `weighting` weights in each:
    #   weighting   control c in an ATT(r,t)   ATT(r,t) in a sub-aggregate   sub-aggregate j in the aggregate
    #   "both"      n_{c,t} + n_{c,g1}         n_{r,t}                       N_j = sum of its n_{r,t}
    #   "att"       1                          n_{r,t}                       N_j
    #   "diff"      n_{c,t} + n_{c,g1}         1                             1
    #   "none"      1                          1                             1
    return weighting in ["att", "both"] ? Float64.(att_rt.n_t) : ones(nrow(att_rt))
end

function sub_aggregate_results(att_rt::DataFrame, agg::AbstractString, weighting::AbstractString,
                               hc::AbstractString; pooled::Bool = false)

    # Each sub-aggregate is the u-weighted mean of the ATT(r,t)'s in its group (for the policy
    # aggregations, the same groups within each policy).
    # Its HC SE comes from the weighted regression of those ATT(r,t)'s on a constant. This treats
    # them as independent, which can understate the SE when they share controls; the jackknife
    # and the randomization inference do not have that problem.
    # A group with a single ATT(r,t) reports that ATT(r,t)'s own SE and p-value. The weight of a
    # group in the aggregate ATT (the second weighting level) is the sum of its n_t under
    # weighting = "att"/"both".
    spec = SUB_AGG_SPECS[agg]
    group_cols = group_columns(agg)
    u = treated_unit_weights(att_rt, weighting)

    # Groups in output order: by key, except regions, which use custom_sort_order
    groups = unique(att_rt[:, group_cols])
    if agg == "region"
        groups = groups[sortperm(custom_sort_order.(groups.region)), :]
    else
        sort!(groups, group_cols)
    end

    results = init_results(agg, nrow(groups); pooled = pooled)
    for i in 1:nrow(groups)
        in_group = trues(nrow(att_rt))
        for col in group_cols
            in_group .&= att_rt[!, col] .== groups[i, col]
        end
        for (col, att_col, _) in spec.keys
            results[i, col] = groups[i, att_col]
        end
        rows = att_rt[in_group, :]
        if nrow(rows) == 1
            results[i, spec.suffix] = rows.att[1]
            results[i, "se_" * spec.suffix] = rows.se[1]
            results[i, "pval_" * spec.suffix] = rows.pval[1]
        else
            result_dict = final_regression_results(ones(nrow(rows), 1), convert(Vector{Float64}, rows.att),
                                                   W = u[in_group], hc = hc)
            results[i, spec.suffix] = result_dict["beta_hat"]
            results[i, "se_" * spec.suffix] = result_dict["beta_hat_se"]
            results[i, "pval_" * spec.suffix] = result_dict["pval_att"]
        end
        if weighting in ["att", "both"]
            results.weights[i] = sum(rows.n_t)
        end
    end
    return results
end

function custom_sort_order(r)

    # Sort key for region names: names that are not integers first, alphabetically, then
    # integer names in numeric order
    parsed = tryparse(Int, r)
    if isnothing(parsed)
        (0, lowercase(r))
    else
        (1, parsed)
    end
end

function scale_weights_final(results::DataFrame, weighting::AbstractString)

    # Weights of the sub-aggregates in the aggregate ATT: their sums of n_t scaled to sum to
    # one under weighting = "att"/"both", none (equal weights) otherwise
    if weighting in ["att", "both"]
        results.weights ./= sum(results.weights)
        results.weights = convert(Vector{Float64}, results.weights)
    elseif weighting in ["diff", "none"]
        results.weights = convert(Vector{Nothing}, results.weights)
    end
    return results
end

function aggregate_att(results::DataFrame, agg::AbstractString, weighting::AbstractString, hc::AbstractString)

    # Aggregate ATT: the weighted mean of the sub-aggregate ATTs, computed as the weighted
    # regression of the sub-aggregates on a constant, which also gives its HC SE. A single
    # sub-aggregate is the aggregate, so it reports that sub-aggregate's own SE and p-value.
    suffix = SUB_AGG_SPECS[agg].suffix
    results = scale_weights_final(results, weighting)
    if nrow(results) == 1
        results.agg_att[1] = results[1, suffix]
        results.se_agg_att[1] = results[1, "se_" * suffix]
        results.pval_agg_att[1] = results[1, "pval_" * suffix]
        return results
    end
    X = ones(nrow(results), 1)
    Y = convert(Vector{Float64}, results[!, suffix])
    W = results.weights
    result_dict = final_regression_results(X, Y, W = W, hc = hc)
    results.agg_att[1] = result_dict["beta_hat"]
    results.se_agg_att[1] = result_dict["beta_hat_se"]
    results.pval_agg_att[1] = result_dict["pval_att"]
    return results
end

function policy_pool_weights(table::AbstractDataFrame, policies::AbstractVector, policy_weighting::AbstractString)

    # Weight omega_p of each policy in the pooled ATT, from a table of ATT(r,t)'s: "equal" 1,
    # "treated_obs" the policy's treated observations (sum of n_t), "treated_cells" its number
    # of ATT(r,t)'s, "treated_regions" its number of treated regions. Normalized to sum to 1.
    weights = map(policies) do p
        rows = table.policy .== p
        if policy_weighting == "equal"
            1.0
        elseif policy_weighting == "treated_obs"
            Float64(sum(table.n_t[rows]))
        elseif policy_weighting == "treated_cells"
            Float64(count(rows))
        else
            Float64(length(unique(table.region[rows])))
        end
    end
    return weights ./ sum(weights)
end

function policy_att_results(results::DataFrame, att_rt::DataFrame, agg::AbstractString, weighting::AbstractString,
                            hc::AbstractString, policy)

    # Top-level estimates of the policy aggregations (Austin, Strumpf, Karim & Webb 2026). Each
    # policy's ATT_p is the weighted mean of that policy's sub-aggregates, with its HC SE from
    # the weighted regression of those sub-aggregates on a constant, as aggregate_att does across
    # all sub-aggregates (a single sub-aggregate reports its own SE). It is written on the first
    # row of the policy. For agg = "policy" the sub-aggregate is ATT_p itself.
    suffix = SUB_AGG_SPECS[agg].suffix
    policies = unique(results.policy)

    # Weights of the sub-aggregates, normalized within each policy. agg = "policy" has no
    # sub-aggregates below the policy's ATT, so it has none.
    if weighting in ["att", "both"] && agg != "policy"
        for p in policies
            rows = results.policy .== p
            results.weights[rows] = results.weights[rows] ./ sum(results.weights[rows])
        end
        results.weights = convert(Vector{Float64}, results.weights)
    else
        results.weights = Vector{Nothing}(nothing, nrow(results))
    end

    if agg != "policy"
        for p in policies
            rows = findall(results.policy .== p)
            if length(rows) == 1
                results[rows[1], "att_p"] = results[rows[1], suffix]
                results[rows[1], "se_att_p"] = results[rows[1], "se_" * suffix]
                results[rows[1], "pval_att_p"] = results[rows[1], "pval_" * suffix]
            else
                result_dict = final_regression_results(ones(length(rows), 1), convert(Vector{Float64}, results[rows, suffix]),
                                                       W = results.weights[rows], hc = hc)
                results[rows[1], "att_p"] = result_dict["beta_hat"]
                results[rows[1], "se_att_p"] = result_dict["beta_hat_se"]
                results[rows[1], "pval_att_p"] = result_dict["pval_att"]
            end
        end
    end

    # Pooled ATT across policies: ATT_pool = sum_p omega_p ATT_p, with its HC SE from the
    # weighted regression of the ATT_p's on a constant (number of policies - 1 degrees of
    # freedom). With a single policy it is that policy's ATT.
    if policy.pooled
        first_rows = [findfirst(results.policy .== p) for p in policies]
        omega = policy_pool_weights(att_rt, policies, policy.weighting)
        results.policy_weights[first_rows] = omega
        if length(policies) == 1
            results.att_pool[1] = results.att_p[1]
            results.se_att_pool[1] = results.se_att_p[1]
            results.pval_att_pool[1] = results.pval_att_p[1]
        else
            result_dict = final_regression_results(ones(length(policies), 1), convert(Vector{Float64}, results.att_p[first_rows]),
                                                   W = omega, hc = hc)
            results.att_pool[1] = result_dict["beta_hat"]
            results.se_att_pool[1] = result_dict["beta_hat_se"]
            results.pval_att_pool[1] = result_dict["pval_att"]
        end
    end
    return results
end

###########################################################################################
# Section 4: Regressions and edge-case standard errors                                    #
###########################################################################################

function final_regression_results(X::Matrix, Y::Vector; W::Vector = [nothing], hc::AbstractString = "hc1")

    # Least squares of Y on X, weighted by W if weights are given, for the small second-stage
    # regressions (an ATT(r,t) from long differences, a sub-aggregate from ATT(r,t)'s, the
    # aggregate from sub-aggregates). Rows with a missing value are dropped. Returns the last
    # coefficient ("beta_hat"), its HC standard error ("beta_hat_se") and its two-sided p-value
    # from a t distribution with n - k degrees of freedom ("pval_att"). The standard error and
    # p-value are missing when there are no residual degrees of freedom.
    failed = Dict("beta_hat" => missing, "beta_hat_se" => missing, "pval_att" => missing)
    weighted = !(eltype(W) <: Nothing)

    # Drop rows with missing values
    valid = [!any(ismissing, X[i, :]) for i in 1:length(Y)] .& .!ismissing.(Y)
    if weighted
        valid .&= .!ismissing.(W)
        W = W[valid]
    end
    X = X[valid, :]
    Y = Y[valid]

    n, k = length(Y), size(X, 2)
    if n < k
        @warn "Insufficient observations after dropping missing values (n = $n, k = $k)"
        return failed
    end

    # Weighted least squares is ordinary least squares on rows scaled by the square root of
    # their (normalized) weights
    if weighted
        sw = sqrt.(W ./ sum(W))
        X = X .* sw
        Y = Y .* sw
    end
    beta_hat = safe_solve(X, Y)
    if ismissing(beta_hat)
        return failed
    end

    if n > k
        resid = Y - X * beta_hat
        beta_hat_se = sqrt(compute_hc_covariance(X, resid, hc)[k, k])
        pval_att = 2 * (1 - cdf(TDist(n - k), abs(beta_hat[k] / beta_hat_se)))
    else
        beta_hat_se = missing
        pval_att = missing
    end
    return Dict("beta_hat" => beta_hat[k], "beta_hat_se" => beta_hat_se, "pval_att" => pval_att)
end

# Edge case: an ATT(r,t) with exactly one control c. Its regression has two rows and two
# parameters, fits both rows exactly, and has no residuals to build a standard error from.
# With edgecase = true the variance is instead recovered from the first stage:
#   ATT(r,t) = (lambda_{r,t} - lambda_{r,g1}) - (lambda_{c,t} - lambda_{c,g1}),
# a combination of four first-stage estimates whose covariances the first stage can provide.
# Both functions below assume that observations in different region-period cells are
# independent, as in repeated cross-sections. With panel data the same individuals appear in a
# region's g1 and t cells, their estimates are correlated, and that covariance is omitted.

function edge_case_se(lambda_indices, vcov_lambda)

    # Edge-case SE without integrated covariate terms (every ccc without covariates; "hom",
    # "region" and "time" with covariates). With a = (-1, 1, 1, -1) on (lambda_{r,g1},
    # lambda_{r,t}, lambda_{c,g1}, lambda_{c,t}),
    #   Var(ATT) = a' V a
    #            = the four variances - 2 Cov(lambda_{r,g1}, lambda_{r,t}) - 2 Cov(lambda_{c,g1}, lambda_{c,t})
    #              - 2 Cov(diff_r, diff_c),
    # where V is the covariance matrix of the lambdas (vcov_lambda) and diff_r, diff_c are the
    # two long differences. Which covariances are nonzero depends on the ccc (under "int" all
    # of them are zero, as every cell is estimated separately), so one formula serves them all.
    # Each element of lambda_indices is (index of lambda_g1, index of lambda_t) for one region;
    # Cov(diff_r, diff_c) is only computed correctly if both regions use this same order.
    # Without the covariance matrix (edgecase = false) the SE is missing.
    isnothing(vcov_lambda) && return missing

    #s1_l1 short for region1_lambda1, etc
    s1_l1_var = vcov_lambda[lambda_indices[1][1], lambda_indices[1][1]]
    s1_l2_var = vcov_lambda[lambda_indices[1][2], lambda_indices[1][2]]
    s2_l1_var = vcov_lambda[lambda_indices[2][1], lambda_indices[2][1]]
    s2_l2_var = vcov_lambda[lambda_indices[2][2], lambda_indices[2][2]]

    # If any of the variance terms for lambda are 0, NaN, or Inf then the var(ATT) is not computable
    has_zero_or_undefined_variance([s1_l1_var, s1_l2_var, s2_l1_var, s2_l2_var]) && return missing

    se_att = sqrt(s1_l1_var + s1_l2_var + s2_l1_var + s2_l2_var - 2*vcov_lambda[lambda_indices[1][1], lambda_indices[1][2]] -
             2*vcov_lambda[lambda_indices[2][1], lambda_indices[2][2]] + -2*(vcov_lambda[lambda_indices[1][2], lambda_indices[2][2]] -
             vcov_lambda[lambda_indices[1][2], lambda_indices[2][1]] - vcov_lambda[lambda_indices[1][1], lambda_indices[2][2]] +
             vcov_lambda[lambda_indices[1][1], lambda_indices[2][1]]))
    return se_att

end

# A variance below this share of the largest of the four counts as zero
const ZERO_VARIANCE_RTOL = 1e-20

function has_zero_or_undefined_variance(variances)

    # Is one of the four variances NaN, infinite or zero? Rounding can leave a tiny number in
    # place of a zero, so a variance counts as zero next to a much larger one.
    return !all(isfinite, variances) || minimum(variances) <= ZERO_VARIANCE_RTOL * maximum(variances)
end

function edge_case_se_integrated(fit::CovariateFit, treated, control, t, g1)

    # Edge-case SE of an integrated ATT(r,t) with a single control under ccc = "int" with
    # covariates, where the covariate terms of the long differences (Karim & Webb 2025,
    # eqs. 46-47) do not cancel. With xbar = xbar_{r,t}, the covariate means of the treated
    # cell, ATT(r,t) combines the fitted values of four cells' regressions at xbar:
    #   ATT(r,t) = (lambda_{r,t} + gamma_{r,t}' xbar) - (lambda_{r,g1} + gamma_{r,g1}' xbar)
    #            - (lambda_{c,t} + gamma_{c,t}' xbar) + (lambda_{c,g1} + gamma_{c,g1}' xbar).
    # The variance is taken conditional on the observed covariates, so xbar is fixed. The four
    # regressions use separate observations and are independent, so the variances of the four
    # fitted values add up:
    #   Var(ATT(r,t) | X) = sum over the 4 cells k of
    #                       Var(lambda_k) + 2 xbar' Cov(gamma_k, lambda_k) + xbar' Var(gamma_k) xbar
    #                     = sum over k of a' V_k a,   a = (1, xbar),
    # with V_k the HC covariance of cell k's (lambda, gamma). The sampling variability of
    # xbar_{r,t} itself is not included. Without covariates this is the sum of the four
    # Var(lambda_k), which is what edge_case_se computes.
    # Like every edge-case SE it assumes that the cells are independent, which holds for
    # repeated cross-sections but not for panel data.
    cells = [(treated, t), (treated, g1), (control, t), (control, g1)]
    all(haskey(fit.cell_vcov, cell) for cell in cells) || return missing

    a = vcat(1.0, fit.xbar[(treated, t)])
    variances = [a' * fit.cell_vcov[cell] * a for cell in cells]

    # As in edge_case_se, the variance is not computable if that of any cell is 0, NaN or Inf
    return has_zero_or_undefined_variance(variances) ? missing : sqrt(sum(variances))
end

###########################################################################################
# Section 5: Jackknife                                                                    #
###########################################################################################

function jackknife_procedure(results::DataFrame, att_rt::DataFrame, diff_df::DataFrame, agg::AbstractString,
                             weighting::AbstractString, use_pre_controls::Bool,
                             truejack::Bool, data_copy, ccc, covariates_to_include, treated_regions, treatment_times,
                             time_to_index, match_to_these_dates;
                             integration::Union{CovariateFit, Nothing} = nothing,
                             policy = default_policy_options(treated_regions))

    # Delete-one-region (cluster) jackknife: the CV3J variance estimator, centered at the mean
    # of the delete-one estimates (MacKinnon, Nielsen & Webb 2023; Karim & Webb 2025, eq. 87).
    # Each region is deleted as a treated
    # region and as a control, and the same weighted means are recomputed, at every level of the
    # output: the sub-aggregates, the aggregate ATT or each policy's ATT, and the pooled ATT.
    # Deleting a region leaves the other regions' lambdas and slopes unchanged under ccc = "int"
    # and "region", or is taken to under truejack = false, so the batched engine evaluates all
    # deletions in one pass. With truejack = true (ccc not "int" or "region") the first stage is
    # re-estimated without the region, since its lambdas then depend on the other regions.

    # A jackknife needs at least 2 treated and 2 control regions; otherwise every jackknife
    # SE and p-value stays missing
    n_treated = length(unique(diff_df[diff_df.treat .== 1, :region]))
    n_control = length(unique(diff_df[diff_df.treat .== 0, :region]))
    if n_control < 2 || n_treated < 2
        @warn "Need at least 2 treated regions and 2 control regions to do jackknife procedure."
        return results
    end

    # PART ONE: THE DELETE-ONE ESTIMATES, ONE ROW PER DELETED REGION
    # top_jacks holds the aggregate ATT, or for the policy aggregations the pooled ATT;
    # policy_jacks holds each policy's ATT_p; sub_jacks the sub-aggregates
    cells = att_rt_cells(att_rt)
    observed_labels = Dict(zip(treated_regions, treatment_times))
    all_regions = unique(diff_df.region)
    n_regions = length(all_regions)
    policy_names, policy_code = policy_coding(results, agg, policy.labels)
    if !truejack
        # Fast jackknife: every row of the assignment matrix is the observed assignment, and
        # row h switches region h off as a treated region and as a control. The weights
        # renormalize automatically.
        engine = build_engine(diff_df, cells, all_regions, weighting; integration = integration)
        L_observed, P_observed = assignment_row(all_regions, observed_labels, policy.labels, policy_code)
        est = engine_estimates(engine, results, agg, weighting, use_pre_controls,
                               repeat(L_observed', n_regions), repeat(P_observed', n_regions);
                               active = .!Matrix{Bool}(I, n_regions, n_regions),
                               policy_names = policy_names, policy_weighting = policy.weighting)
        sub, att_p, top = est.sub, est.att_p, est.top
    else
        # True jackknife: re-estimate the first stage without region h, rebuild the long
        # differences, and evaluate the observed assignment of the remaining regions. The
        # re-estimation decides anew which collinear covariates to drop, as removing a region
        # can create or remove collinearity; it does not repeat the full sample's warnings.
        sub = fill(NaN, n_regions, nrow(results))
        att_p = fill(NaN, n_regions, length(policy_names))
        top = fill(NaN, n_regions)
        for (h, without) in enumerate(all_regions)
            lambda_h, _, fit_h = first_stage(data_copy[data_copy.region_71X9yTx .!= without, :], ccc, covariates_to_include, "hc0", false; warn = false)
            diff_h = construct_diff_df(lambda_h, treated_regions, treatment_times, time_to_index, match_to_these_dates,
                                       use_pre_controls, data_copy; jackknife = true, without = without)
            remaining = filter(!=(without), all_regions)
            engine_h = build_engine(diff_h, cells, remaining, weighting;
                                    integration = isnothing(integration) ? nothing : fit_h)
            L_h, P_h = assignment_row(remaining, observed_labels, policy.labels, policy_code)
            est = engine_estimates(engine_h, results, agg, weighting, use_pre_controls, reshape(L_h, 1, :), reshape(P_h, 1, :);
                                   policy_names = policy_names, policy_weighting = policy.weighting)
            sub[h, :] = est.sub
            att_p[h, :] = est.att_p
            top[h] = est.top[1]
        end
    end
    # An estimate that a deletion leaves undefined is missing
    defined_or_missing(x) = isfinite(x) ? x : missing
    sub_jacks = defined_or_missing.(sub)
    policy_jacks = defined_or_missing.(att_p)
    top_jacks = defined_or_missing.(top)
    result_keys = [result_key(results, i, agg) for i in 1:nrow(results)]

    # PART TWO: JACKKNIFE STANDARD ERRORS AND P-VALUES
    # Treated regions behind a set of ATT(r,t)'s, and control regions in their cells
    control_rows = diff_df[diff_df.treat .== 0, :]
    function region_counts(in_group)
        group_cells = Set(zip(att_rt.t[in_group], att_rt.g1[in_group]))
        n_group_control = length(unique(control_rows.region[[cell in group_cells for cell in zip(control_rows.t, control_rows.g1)]]))
        return length(unique(att_rt.region[in_group])), n_group_control
    end

    # Sub-aggregates. A sub-aggregate gets no jackknife SE unless its ATT(r,t)'s involve at
    # least 2 treated regions and their cells at least 2 control regions, and every deletion
    # leaves it defined. The single-region sub-aggregates of "region" and "rgt" never do.
    suffix = SUB_AGG_SPECS[agg].suffix
    group_cols = group_columns(agg)
    att_rt_keys = [Tuple(att_rt[row, col] for col in group_cols) for row in 1:nrow(att_rt)]
    for i in 1:nrow(results)
        n_group_treated, n_group_control = region_counts(att_rt_keys .== Ref(result_keys[i]))
        if n_group_treated < 2 || n_group_control < 2 || any(ismissing, sub_jacks[:, i])
            results[i, "jknifese_" * suffix] = missing
            results[i, "jknifepval_" * suffix] = missing
        else
            se, pval = jackknife_se_pval(collect(skipmissing(sub_jacks[:, i])), results[i, suffix])
            results[i, "jknifese_" * suffix] = se
            results[i, "jknifepval_" * suffix] = pval
        end
    end

    # Aggregate ATT, over the deletions that leave it defined. A deletion that removes every
    # treated region of a sub-aggregate leaves that sub-aggregate undefined (so it has no
    # jackknife SE, above), and the aggregate for that deletion is the mean over the remaining
    # sub-aggregates.
    if !is_policy_agg(agg)
        results.jknifese_agg_att[1], results.jknifepval_agg_att[1] = jackknife_se_pval(collect(skipmissing(top_jacks)), results.agg_att[1])
        return results
    end

    # Each policy's ATT_p, if the policy has at least 2 treated regions, its cells at least 2
    # control regions, and every deletion leaves it defined (for agg = "policy" it is the
    # sub-aggregate handled above)
    if agg != "policy"
        for (j, p) in enumerate(policy_names)
            n_policy_treated, n_policy_control = region_counts(att_rt.policy .== p)
            if n_policy_treated >= 2 && n_policy_control >= 2 && !any(ismissing, policy_jacks[:, j])
                row = findfirst(results.policy .== p)
                results[row, "jknifese_att_p"], results[row, "jknifepval_att_p"] =
                    jackknife_se_pval(collect(skipmissing(policy_jacks[:, j])), results[row, "att_p"])
            end
        end
    end

    # Pooled ATT across policies. A deletion that removes a policy's only treated region leaves
    # the pool defined over the other policies.
    if policy.pooled
        results.jknifese_att_pool[1], results.jknifepval_att_pool[1] = jackknife_se_pval(collect(skipmissing(top_jacks)), results.att_pool[1])
    end
    return results
end

function jackknife_se_pval(estimates::AbstractVector, full_sample::Real)

    # Jackknife SE sqrt((n-1)/n * sum_h (theta_h - theta_bar)^2) over the n delete-one estimates
    # theta_h, centered at their mean theta_bar (the CV3J estimator of MacKinnon, Nielsen & Webb
    # 2023; Karim & Webb 2025, eq. 87), and the two-sided p-value of the full-sample estimate
    # from a t(n-1) distribution
    n = length(estimates)
    se = n >= 2 ? sqrt(sum((estimates .- mean(estimates)).^2) * ((n - 1) / n)) : missing
    pval = n - 1 > 0 && !ismissing(se) ? 2 * (1 - cdf(TDist(n - 1), abs(full_sample / se))) : missing
    return se, pval
end

###########################################################################################
# Section 6: Randomization inference                                                      #
###########################################################################################

# Number of permutations that randomization inference evaluates at a time
const RI_BATCH_SIZE = 500

function randomization_inference(results::DataFrame, att_rt::DataFrame, long_diffs::DataFrame, agg::AbstractString,
                                 weighting::AbstractString, use_pre_controls::Bool,
                                 treated_regions, treatment_times, nperm::Int, ri_kernel_cutoff::Int, seed::Number;
                                 integration::Union{CovariateFit, Nothing} = nothing,
                                 policy = default_policy_options(treated_regions))

    # Randomization inference (MacKinnon & Webb 2020): give the observed (treatment time, policy)
    # labels to other regions, recompute the same estimates for each alternative assignment, and
    # compare them with the observed estimates. A p-value is reported at every level of the
    # output: every sub-aggregate, the aggregate ATT or each policy's ATT, and the pooled ATT.
    # long_diffs holds every region's long difference in every cell. The first stage does not
    # depend on the assignment, so the batched engine evaluates all permutations from the same
    # lambdas, slopes and covariate means.

    # PART ONE: THE ALTERNATIVE ASSIGNMENTS OF THE (TREATMENT TIME, POLICY) LABELS
    # All of them if there are at most `nperm`, otherwise `nperm` distinct random ones
    engine = build_engine(long_diffs, att_rt_cells(att_rt), unique(long_diffs.region), weighting;
                          integration = integration)
    original_treated = unique(long_diffs[long_diffs.treat .== 1, [:region, :treated_time]])
    policy_names, policy_code = policy_coding(results, agg, policy.labels)
    L_observed, P_observed = assignment_row(engine.regions, Dict(zip(original_treated.region, original_treated.treated_time)),
                                            policy.labels, policy_code)
    rng = Xoshiro(seed)
    L, P, _ = ri_assignment_draws(L_observed, P_observed, nperm, rng)
    if size(L, 1) < nperm
        @warn "'nperm' was set to $nperm but only $(size(L, 1)) unique permutations exist. \n
                Setting 'nperm' to $(size(L, 1))."
        nperm = size(L, 1)
    end
    if nperm < 399
        @warn "'nperm' is less than 399!"
    end

    # PART TWO: COMPUTE THE PLACEBO SUB-AGGREGATE AND TOP-LEVEL ATTS FOR EVERY PERMUTATION
    # att_ri holds the placebo aggregate ATT, or for the policy aggregations the pooled ATT;
    # att_ri_policy holds each policy's placebo ATT_p. The statistic is the estimate itself (not
    # a t-statistic), and a placebo sub-aggregate is compared with the observed sub-aggregate
    # that has the same key. "region" and "rgt" have one treated region per sub-aggregate and use
    # stand-in regions instead (see region_level_ri_estimates).
    att_ri = Vector{Float64}(undef, nperm)
    att_ri_policy = Matrix{Float64}(undef, nperm, length(policy_names))
    att_ri_sub = Matrix{Float64}(undef, nperm, nrow(results))
    observed_cohort = Dict(zip(treated_regions, treatment_times))
    for batch in Iterators.partition(1:nperm, RI_BATCH_SIZE)
        if agg in ["region", "rgt"]
            est = region_level_ri_estimates(engine, results, agg, weighting, use_pre_controls, L[batch, :], observed_cohort, rng)
        else
            est = engine_estimates(engine, results, agg, weighting, use_pre_controls, L[batch, :], P[batch, :];
                                   policy_names = policy_names, policy_weighting = policy.weighting)
            att_ri_policy[batch, :] = est.att_p
        end
        att_ri_sub[batch, :] = est.sub
        att_ri[batch] = est.top
    end

    # PART THREE: COMPUTE P-VALS BASED ON THE PLACEBO ESTIMATES
    # The kernel-smoothed p-value when fewer than ri_kernel_cutoff permutations were used,
    # whether they are all the permutations that exist or a sample of them; otherwise the
    # ordinary p-value (Karim & Webb 2025, Section 11.6). With a single permutation there is
    # nothing to smooth.
    use_kernel = 2 <= nperm < ri_kernel_cutoff
    pvalue(placebos, observed) = use_kernel ? ri_pvalue_kernel(placebos, observed) : ri_pvalue(placebos, observed)
    suffix = SUB_AGG_SPECS[agg].suffix
    for i in 1:nrow(results)
        results[i, "ri_pval_" * suffix] = pvalue(att_ri_sub[:, i], results[i, suffix])
    end
    if !is_policy_agg(agg)
        results.ri_pval_agg_att[1] = pvalue(att_ri, results.agg_att[1])
    else
        if agg != "policy"
            for (j, p) in enumerate(policy_names)
                row = findfirst(results.policy .== p)
                results[row, "ri_pval_att_p"] = pvalue(att_ri_policy[:, j], results[row, "att_p"])
            end
        end
        if policy.pooled
            results.ri_pval_att_pool[1] = pvalue(att_ri, results.att_pool[1])
        end
    end
    # nperm is the number of permutations used
    results.nperm[1] = nperm
    return results
end

# Tolerance for ties between a placebo estimate and the observed estimate, relative to the
# largest of them in absolute value
const RI_TIE_RTOL = sqrt(eps(Float64))

function ri_pvalue(att_ri::AbstractVector, observed::Real)

    # RI p-value p = (1 + #{|T*| >= |T|}) / (S + 1) over the S finite placebo estimates T*,
    # the more conservative of the two versions in MacKinnon & Webb (2020).
    # Ties count as hits. A placebo assignment that leaves a group's treated regions and
    # its controls unchanged (common with use_pre_controls = true) reproduces the observed
    # estimate exactly in exact arithmetic, but the two are computed along different paths
    # and can differ by rounding (~1e-16), which also varies with compiler flags such as
    # --check-bounds. Treating |T*| as a tie when it is within RI_TIE_RTOL times the largest
    # estimate (observed or placebo) of |T| keeps the count deterministic, also when T is zero
    # up to rounding: every |T*| is then a hit, and p = 1. Returns missing if there is no finite placebo estimate or if
    # the observed estimate is not finite.
    finite_att_ri = filter(isfinite, att_ri)
    n_placebo = length(finite_att_ri)
    (n_placebo == 0 || !isfinite(observed)) && return missing
    threshold = abs(observed) - RI_TIE_RTOL * max(abs(observed), maximum(abs, finite_att_ri))
    n_hits = count(x -> abs(x) >= threshold, finite_att_ri)
    return (1 + n_hits) / (n_placebo + 1)
end

function ri_pvalue_kernel(att_ri::AbstractVector, observed::Real)

    # Kernel-smoothed RI p-value (Racine & MacKinnon 2007):
    #   p = 1 - (1/S) sum_j Phi((|T| - |T*_j|) / h),   h = 1.575 sd(T*) S^(-4/9),
    # over the S finite placebo estimates T*, with Phi the standard normal CDF and sd the sample
    # standard deviation of the signed T*. With few permutations the ordinary p-value can only
    # take a few values; smoothing the indicator |T*| >= |T| lets it move continuously with T.
    # Falls back to the ordinary p-value if S < 2 or if the T* do not vary (their sd is zero up
    # to rounding, or not finite). Returns missing if the observed estimate is not finite.
    finite_att_ri = filter(isfinite, att_ri)
    n_placebo = length(finite_att_ri)
    (n_placebo == 0 || !isfinite(observed)) && return missing
    sd = n_placebo >= 2 ? std(finite_att_ri) : NaN
    if !(isfinite(sd) && sd > RI_TIE_RTOL * maximum(abs, finite_att_ri))
        return ri_pvalue(att_ri, observed)
    end
    h = 1.575 * sd * n_placebo^(-4 / 9)
    return 1 - mean(cdf.(Normal(), (abs(observed) .- abs.(finite_att_ri)) ./ h))
end
