###########################################################################################
# didint_plot.jl: data for parallel trends and event study plots (drawn as src/plots.jl   #
# describes)                                                                              #
#                                                                                         #
#   Section 1: didint_plot(), the main function                                           #
#   Section 2: Parallel trends data (conditional and integrated)                          #
#   Section 3: Event study data                                                           #
###########################################################################################


###########################################################################################
# Section 1: didint_plot(), the main function                                             #
###########################################################################################

"""
    didint_plot(
                outcome::Union{AbstractString, Symbol},
                region::Union{AbstractString, Symbol},
                time::Union{AbstractString, Symbol},
                data::DataFrame;
                gvar::Union{AbstractString, Symbol, Nothing} = nothing,
                treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing,
                treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing,
                date_format::Union{AbstractString, Nothing} = nothing,
                covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
                factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
                ref::Union{Dict{<:AbstractString}, Nothing} = nothing,
                ccc::Union{AbstractString, Vector{<:AbstractString}} = "all",
                plot_type::Union{AbstractString, Vector{<:AbstractString}} = "all",
                notyet::Bool = false,
                weights::Bool = true,
                ci::Number = 0.95,
                freq::Union{AbstractString, Nothing} = nothing,
                freq_multiplier::Number = 1,
                start_date::Union{AbstractString, Number, Date, Nothing} = nothing,
                end_date::Union{AbstractString, Number, Date, Nothing} = nothing,
                hc::Union{AbstractString, Number} = "hc1"
               )

The `didint_plot()` function prepares the data for parallel trends plots and event study plots. It returns them as a
[`DiDIntPlot`](@ref), which holds one table per kind of plot and is drawn with `plot` once a Makie backend such as
CairoMakie is loaded.

# Details
`didint_plot()` prepares the data for five kinds of plots (the `plot_type` argument), all from the first-stage
estimates `λ(r,t)` of Karim & Webb (2026, eq. 45), the mean of the outcome for each region and period, adjusted for
covariates as each `ccc` option specifies and estimated on all regions as in `didint()`:

- `"conditional"`: conditional parallel trends, the `λ(r,t)` of every region and period under every `ccc` option
  except `"int"`.
- `"conditional2"`: for each treated region, the change in `λ` of that region and of its control regions since the
  period before the treated region's treatment (the pre-treatment period). These are the differences from which
  `didint()` computes its estimates under staggered adoption.
- `"integrated"`: integrated parallel trends (`ccc = "int"`), the diagnostic of Karim & Webb (2026, eqs. 36-38). The
  outcome is regressed on the covariates separately in every region-period cell. For each treated region, the change
  from one period to the next in the predicted outcome is computed for that region and for its control regions, all
  evaluated at the treated region's covariate means in the later period.
- `"integrated2"`: the same changes measured from the pre-treatment period of the treated region, which are the
  integrated differences from which `didint()` computes its estimates under `ccc = "int"` and staggered adoption.
- `"event"`: event study, the `λ(r,t)` of the treated regions averaged by period relative to treatment, for each
  `ccc` option.

In `"conditional2"` and `"integrated2"`, the change of a treated region minus the average change of its control
regions is its ATT in a treated period, and a placebo estimate in a period before treatment.

Under common adoption (every treated region treated at the same time) `didint()` compares the periods from
treatment on with all the pre-treatment periods, not with the period before treatment, so `"conditional2"` and
`"integrated2"` are not prepared.

The arguments `treated_regions` and `treatment_times` should be entered such that the first element in
`treated_regions` refers to the region treated at the date entered as the first element in `treatment_times`,
the second element in `treated_regions` refers to the region treated at the date entered as the second element
in `treatment_times`, and so on.

# Parameters

## Required Parameters
- `outcome::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the outcome of interest.
- `region::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the region membership of the observation.
- `time::Union{AbstractString, Symbol}`
    Input the name of the column which identifies the date of the observation.
- `data::DataFrame`
    The DataFrame to be used for the analysis.

## Treatment Specification
- `gvar::Union{AbstractString, Symbol, Nothing} = nothing`
    Name of the column which indicates time of first treatment for each region.
- `treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing`
    A vector (or single entry) denoting the associated treatment times of the 'treated_regions'.
    Required unless `gvar` is given, also when `treated_regions` is left out: the conditional parallel trends plots
    mark the first treated periods.
- `treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing`
    A vector of strings or numbers (or a single one) noting the treated region(s), matching the type of the column named by `region`.
    Every kind of plot data except `"conditional"` needs the treated regions. For `"conditional"` they are optional
    (`treatment_times` is not); with them, the plot tells the treated regions from the control regions.

## Plot Data
- `plot_type::Union{AbstractString, Vector{<:AbstractString}} = "all"`
    The kinds of plot data to prepare: `"all"`, or any combination of `"event"`, `"conditional"`, `"conditional2"`,
    `"integrated"` and `"integrated2"`. With `"all"`, the kinds that the other arguments do not allow are left out:
    with `treatment_times` but no treated regions only `"conditional"` is prepared (with a warning), and under common
    adoption `"conditional2"` and `"integrated2"` are not. Asking by name for a kind that cannot be prepared is an error.
- `ccc::Union{AbstractString, Vector{<:AbstractString}} = "all"`
    Specify which versions of DID-INT should be used.
    Options are either `"all"`, or any combination of: `"none"`, `"hom"`, `"time"`, `"region"`, "`add`", and `"int"`.
    `"none"` uses the unadjusted means of the outcome. `"int"` is the option of the integrated parallel trends data
    (`"integrated"` and `"integrated2"`), and every other option gives conditional parallel trends data
    (`"conditional"` and `"conditional2"`). The event study uses every option given.
- `covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing`
    A vector of covariates entered as either strings or symbols (or a single covariate string or symbol),
    or, `nothing` (default).
- `factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing`
    The covariates that are categorical although their categories are coded as numbers (names as in `covariates`),
    e.g. `factor = "education"`. Covariates that are strings or categorical arrays are always categorical. A categorical
    covariate becomes one dummy variable for every category but one.
- `ref::Union{Dict{<:AbstractString}, Nothing} = nothing`
    A dictionary specifying which category in a categorical variable should be used
    as the reference (baseline) category. By default, the first category in sorted order (for a categorical
    array, its first level).

## Control Regions
- `notyet::Bool = false`
    The control regions of a treated region are the never-treated regions and, with `notyet = true`, also the regions
    of later cohorts while they are not yet treated, as in `didint()`. This applies to `"conditional2"`,
    `"integrated"` and `"integrated2"`, and to the plots that compare a treated region with its control regions.

## Event Study
- `weights::Bool = true`
    Whether to use weighted means when computing event study estimates. If `true`, estimates are computed
    as weighted averages of region-level means for each period relative to treatment, weighted by the regions'
    numbers of observations; if `false`, uses simple unweighted averages.
- `ci::Number = 0.95`
    Define the size of confidence bands for the event study plot.
- `hc::Union{AbstractString, Number} = "hc1"`
    Specify which heteroskedasticity-consistent covariance matrix estimator (HCCME) should be used.
    Options are `0`, `1`, `2`, `3`, and `4` (or `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"`, `"hc4"`).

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

# Returns
A [`DiDIntPlot`](@ref), which is drawn with `plot`. It has one table (a DataFrame) for each kind of plot data that
was prepared, in the field of the same name; the others are empty. In the parallel trends tables `time` is the
date of a period and `period` its number, counted from 0.

- `conditional`: one row per region, period and `ccc` option, with the region's mean outcome in that period,
  residualized by the covariates as the `ccc` option specifies (`lambda`), and the number of observations of the
  region in that period (`n`).
- `conditional2`: one row per `ccc` option, treated region (`treated_region`), region (`region`: that treated region
  itself or one of its control regions) and period other than the pre-treatment period of `treated_region`
  (`base_period`), with the change in the region's `lambda` since that period (`delta`), the number of observations
  of the region in the two periods (`n`), and the period in which `treated_region` is first treated (`treat_period`).
- `integrated`: one row per treated region (`treated_region_covars`), region (`region`: that treated region itself or
  one of its control regions) and period from the second one on, with the change in the region's predicted outcome
  since the previous period, evaluated at the covariate means of `treated_region_covars` (`delta`), the number of
  observations of the region in the two periods (`n`), and `treat_period`.
- `integrated2`: as `integrated`, with the change measured from the pre-treatment period of `treated_region_covars`
  (`base_period`), for every other period.
- `event`: one row per `ccc` option and period relative to treatment (`time_since_treatment`), with the mean of the
  treated regions' `lambda` values (`y`), its standard error (`se`), the bounds of its confidence interval
  (`ci_lower`, `ci_upper`) and the number of treated regions behind it (`ngroup`).

# Citations
- Karim & Webb (2026). "Good Controls Gone Bad: Difference-in-Differences with Covariates". https://arxiv.org/abs/2412.14447

"""
function didint_plot(
         outcome::Union{AbstractString, Symbol},
         region::Union{AbstractString, Symbol},
         time::Union{AbstractString, Symbol},
         data;
         gvar::Union{AbstractString, Symbol, Nothing} = nothing,
         treated_regions::Union{T, Vector{T}, CategoricalValue, AbstractVector{<:CategoricalValue}} where T <: Union{AbstractString, Number, Nothing} = nothing,
         treatment_times::Union{T, Vector{T}} where T <: Union{AbstractString, Number, Date, Nothing} = nothing,
         date_format::Union{AbstractString, Nothing} = nothing,
         covariates::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
         factor::Union{T, Vector{T}} where T <: Union{AbstractString, Symbol, Nothing} = nothing,
         ref::Union{Dict{<:AbstractString}, Nothing} = nothing,
         ccc::Union{AbstractString, Vector{<:AbstractString}} = "all",
         plot_type::Union{AbstractString, Vector{<:AbstractString}} = "all",
         notyet::Bool = false,
         weights::Bool = true,
         ci::Number = 0.95,
         freq::Union{AbstractString, Nothing} = nothing,
         freq_multiplier::Number = 1,
         start_date::Union{AbstractString, Number, Date, Nothing} = nothing,
         end_date::Union{AbstractString, Number, Date, Nothing} = nothing,
         hc::Union{AbstractString, Number} = "hc1")

    #--------------------------------------------------------------------------------------
    # Step 1: Check the arguments
    #--------------------------------------------------------------------------------------

    data_type_check(data)
    date_format = check_date_format(date_format)
    freq_multiplier = check_positive_integer(freq_multiplier, "freq_multiplier")
    if isnothing(freq) && freq_multiplier != 1
        @warn "'freq_multiplier' is only used together with 'freq'. It is ignored."
    end

    # The ccc options
    if !(ccc isa AbstractVector)
        ccc = [ccc]
    end
    ccc = unique(replace.(lowercase.(ccc), r"\s" => ""))
    ccc_options = ["hom", "time", "region", "int", "add", "none"]
    if ccc == ["all"]
        ccc = ccc_options
    else
        for c in ccc
            if !(c in ccc_options)
                error("$c is not a valid 'ccc' option. Try any combination of: ", join(ccc_options, ", "))
            end
        end
    end

    # The kinds of plot data to prepare. With "all", the kinds that the other arguments do not
    # allow are left out; a kind that is asked for by name and cannot be prepared is an error.
    plot_types, all_types = requested_plot_types(plot_type)
    conditional_ccc = filter(!=("int"), ccc)
    for type in copy(plot_types)
        if type in ("conditional", "conditional2") && isempty(conditional_ccc)
            all_types || error("plot_type = \"$type\" needs a 'ccc' option other than \"int\".")
            filter!(!=(type), plot_types)
        elseif type in ("integrated", "integrated2") && !("int" in ccc)
            all_types || error("plot_type = \"$type\" needs \"int\" among the 'ccc' options.")
            filter!(!=(type), plot_types)
        end
    end

    # Every kind except "conditional" needs to know which regions are treated
    if isnothing(gvar) && !isnothing(treatment_times) && isnothing(treated_regions)
        if all_types && "conditional" in plot_types
            @warn "Only the conditional parallel trends data are prepared: the other plot data need the treated regions. " *
                  "Specify 'treated_regions' (or 'gvar') to include them."
            plot_types = ["conditional"]
        elseif plot_types != ["conditional"]
            error("The plot data other than those of plot_type = \"conditional\" need the treated regions: specify 'treated_regions' " *
                  "(or 'gvar').")
        end
    end

    wants(type) = type in plot_types

    # The HC covariance estimator and the confidence level are those of the event study
    hc = hc_checks(hc)
    if wants("event") && (ci < 0 || ci >= 1)
        error("'ci' must be between 0 and 1")
    end

    # Column names as strings, whether they were given as strings or symbols
    outcome, region, time, gvar = symbol_to_string(outcome, region, time, gvar)
    covariates = isnothing(covariates) ? covariates : string.(covariates)
    factor = isnothing(factor) ? factor : string.(factor)

    # Region names without spaces around them
    treated_regions = clean_region_names(treated_regions)
    data = clean_region_column(data, region)

    # Treated regions and their treatment times, from gvar or from treated_regions and treatment_times
    needs_treated_regions = plot_types != ["conditional"]
    treated_regions, treatment_times = gvar_or_treatment_times(gvar, treatment_times, treated_regions, data, region;
                                                              event = needs_treated_regions, check = "didint_plot")
    treated_regions = match_region_type(treated_regions, data, region)
    has_treated_regions = !isnothing(treated_regions)

    start_date = start_end_date_checks(start_date, "start_date", date_format)
    end_date = start_end_date_checks(end_date, "end_date", date_format)

    #--------------------------------------------------------------------------------------
    # Step 2: Clean the data and match its dates to periods
    #--------------------------------------------------------------------------------------

    # Work on a DataFrame that shares the columns of `data`; columns added here are not added to `data`
    data_copy = DataFrame(data; copycols = false)

    # Check that the specified columns exist and can be processed
    data_copy, treatment_times, covariates  = validate_data(data_copy, outcome, region, time, covariates, treatment_times, date_format;
                                                warn_missing_covariates = true)

    # Treated regions (when given) and treatment times as vectors of the same length
    treated_regions, treatment_times = check_treated_regions(treated_regions, treatment_times)

    data_copy.region_71X9yTx = data_copy[!, region]
    if has_treated_regions
        # The region column and treated_regions must both be numbers or both be strings
        validate_region_types(treated_regions, data_copy, region)
    end

    # Drop rows with missing values
    data_copy = check_missing_vals(data_copy, region, time, covariates)

    # Convert dates to Date objects and keep the data between start_date and end_date
    data_copy, treatment_times, start_date, end_date, all_times, freq = validate_and_convert_dates(data_copy, time, treatment_times, date_format,
                                                                                                   freq, start_date, end_date)

    # Leave out the treated regions that are not in the data, before their treatment times can
    # affect the periods
    if has_treated_regions
        treated_regions, treatment_times = validate_treated_regions(treated_regions, treatment_times, data_copy)
    end

    # How dates are written in warnings and errors
    message_date = message_date_label(data_copy[!, time], date_format)

    # Build the period grid and match every date and treatment time to a period on it
    data_copy, treatment_times, treated_regions, period_dates, time_to_index, period = perform_date_matching(data_copy, all_times, freq, freq_multiplier, start_date,
                                                                                                             end_date, treatment_times, treated_regions; date_label = message_date)
    if needs_treated_regions && isempty(treated_regions)
        error("None of the treated regions has a treatment time within the data used (after its first date and no later than its last date).")
    end

    # Leave out the treated regions that enter no estimate, as didint() does
    if has_treated_regions && length(unique(treatment_times)) > 1
        data_copy, treated_regions, treatment_times = drop_unused_treated_regions(data_copy, treated_regions, treatment_times,
                                                                                  period_dates, time_to_index, notyet;
                                                                                  hint = start_date_hint(start_date, all_times, period_dates; date_label = message_date))
    end
    if has_treated_regions && length(unique(treatment_times)) == 1
        data_copy, treated_regions, treatment_times = drop_treated_regions_without_window(data_copy, treated_regions, treatment_times)
        if needs_treated_regions && isempty(treated_regions)
            error("None of the treated regions is observed both before and from its treatment time.")
        end
    end

    # Under common adoption (every treated region first treated in the same period) didint()
    # estimates the ATT by one regression on region and period effects, in which every
    # pre-treatment period is part of the base. The changes since the period before treatment
    # ("conditional2" and "integrated2") are then not the differences behind its estimate,
    # and they are not prepared.
    if has_treated_regions && length(unique(treatment_times)) == 1
        for type in ("conditional2", "integrated2")
            type in plot_types || continue
            all_types || error("plot_type = \"$type\" is not available under common adoption (every treated region treated at " *
                               "the same time): didint() then compares the periods from treatment on with all the pre-treatment " *
                               "periods, not with the period before treatment. Use plot_type = \"" *
                               (type == "conditional2" ? "conditional" : "integrated") * "\" instead.")
            filter!(!=(type), plot_types)
        end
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

    #--------------------------------------------------------------------------------------
    # Step 3: First stage for each ccc option: lambda_{r,t}, the covariate-adjusted mean
    # outcome of each region and period (Karim & Webb 2026, eq. 45), estimated on all regions
    # as in didint()
    #--------------------------------------------------------------------------------------

    # The ccc options that the requested plot data use: the event study uses all of them, the
    # conditional data every option but "int", the integrated data "int"
    needs_conditional = wants("conditional") || wants("conditional2")
    needs_integrated = wants("integrated") || wants("integrated2")
    needed_ccc = [c for c in ccc if wants("event") || (c == "int" ? needs_integrated : needs_conditional)]

    # The lambdas of every ccc option, one below the other. The cell-by-cell regressions of
    # "int" are also kept apart, with their covariate slopes and covariate means, for the
    # integrated data.
    master_lambda = DataFrame()
    int_lambda, int_fit = nothing, nothing
    for c in needed_ccc
        lambda_df, _, covariate_fit = first_stage(data_copy, c, covariates_to_include, hc, false)
        # Under "add" the plotted lambdas can depend on the least-squares solution used
        c == "add" && warn_additive_identification(covariate_fit)
        if c == "int"
            int_lambda, int_fit = lambda_df, covariate_fit
        end
        master_lambda = [master_lambda;lambda_df]
    end

    #--------------------------------------------------------------------------------------
    # Step 4: Arrange the first-stage estimates into the table of each kind of plot data
    #--------------------------------------------------------------------------------------

    if isnothing(date_format) || date_format == "yyyy"
        date_format = assume_date_format(period)
    end
    date_label(date) = parse_date_to_string_didint(date, date_format)

    # Number of observations of every region in every period
    cell_counts = combine(groupby(data_copy, [:region_71X9yTx, :time_dmG5fpM]), nrow => :n)
    n_obs = Dict(zip(zip(String.(cell_counts.region_71X9yTx), cell_counts.time_dmG5fpM), cell_counts.n))

    # The control regions of a treated region in a period
    controls_of = has_treated_regions ? control_regions_function(unique(String.(data_copy.region_71X9yTx)), treated_regions, treatment_times,
                                                               notyet) : nothing

    conditional_lambda = master_lambda[master_lambda.ccc .!= "int", :]
    conditional = wants("conditional") ? conditional_trends_data(conditional_lambda, n_obs, time_to_index, date_label) : DataFrame()
    conditional2 = wants("conditional2") ? conditional_long_differences(conditional_lambda, n_obs, treated_regions, treatment_times,
                                                                        controls_of, time_to_index, date_label) : DataFrame()
    integrated = wants("integrated") ? integrated_trends_data(int_lambda, int_fit, n_obs, treated_regions, treatment_times,
                                                              controls_of, time_to_index, date_label) : DataFrame()
    integrated2 = wants("integrated2") ? integrated_long_differences(int_lambda, int_fit, n_obs, treated_regions, treatment_times,
                                                                     controls_of, time_to_index, date_label) : DataFrame()
    event_lambdas, event = DataFrame(), DataFrame()
    if wants("event")
        event_lambdas = event_study_lambdas(master_lambda, n_obs, treated_regions, treatment_times, time_to_index)
        event = event_study_data(event_lambdas, weights, ci, hc)
    end

    #--------------------------------------------------------------------------------------
    # Step 5: Return the tables as a DiDIntPlot, with what its plots need to know
    #--------------------------------------------------------------------------------------

    # Treatment periods, numbered from 0 like the `period` columns: those of the treated regions
    # when the regions are known, otherwise the distinct ones
    treatment_periods = [time_to_index[date] for date in treatment_times] .- 1
    if !has_treated_regions
        keep = unique(i -> treatment_periods[i], sortperm(treatment_periods))
        treatment_times, treatment_periods = treatment_times[keep], treatment_periods[keep]
    end
    specs = (outcome = outcome, plot_types = [type for type in PLOT_TYPES if wants(type)], ccc = needed_ccc,
             covariates = String.(covariates),
             treated_regions = has_treated_regions ? String.(treated_regions) : String[],
             treatment_times = String[date_label(date) for date in treatment_times],
             treatment_periods = treatment_periods,
             period_labels = String[date_label(date) for date in period_dates],
             notyet = notyet, weights = weights, ci = Float64(ci), hc = hc,
             period = string(period), start_date = date_label(minimum(data_copy.date_71X9yTx)),
             end_date = date_label(maximum(data_copy.date_71X9yTx)))
    return DiDIntPlot(conditional, conditional2, integrated, integrated2, event, event_lambdas, specs)
end

function requested_plot_types(plot_type)

    # The kinds of plot data asked for with the `plot_type` argument, and whether that was "all"
    types = plot_type isa AbstractVector ? plot_type : [plot_type]
    types = unique(replace.(lowercase.(types), r"\s" => ""))
    types == ["all"] && return copy(PLOT_TYPES), true
    for type in types
        if !(type in PLOT_TYPES)
            error("\"$type\" is not a valid 'plot_type'. Try \"all\" or any combination of: ", join(PLOT_TYPES, ", "))
        end
    end
    return [type for type in PLOT_TYPES if type in types], false
end


###########################################################################################
# Section 2: Parallel trends data (conditional and integrated)                            #
###########################################################################################

function control_regions_function(regions, treated_regions, treatment_times, notyet)

    # The control regions of a treated region r in a period, as a function of r and the date t of
    # the period: the never-treated regions and, with `notyet`, the regions of later cohorts that
    # are not yet treated in t. From the treatment of r on these are the controls of didint();
    # before it, they are the regions that are untreated both in t and in the periods around the
    # treatment of r.
    treated_regions = String.(treated_regions)
    treatment_time = Dict(zip(treated_regions, treatment_times))
    never_treated = sort(String.(setdiff(regions, treated_regions)), by = custom_sort_order)
    later = sort(treated_regions, by = custom_sort_order)
    return function (r, t)
        notyet || return never_treated
        g = treatment_time[r]
        return vcat(never_treated, [j for j in later if treatment_time[j] > max(t, g)])
    end
end

function conditional_trends_data(lambda_df, n_obs, time_to_index, date_label)

    # The conditional parallel trends data: the lambda of every region and period under every
    # ccc option other than "int" (Karim & Webb 2026, eq. 45), with the number of observations
    # of the region in that period and the period number (from 0)
    regions = String.(lambda_df.region)
    return DataFrame(region = regions, time = String[date_label(t) for t in lambda_df.time],
                     period = [time_to_index[t] for t in lambda_df.time] .- 1, ccc = String.(lambda_df.ccc),
                     lambda = Vector{Float64}(lambda_df.lambda), n = [n_obs[(r, t)] for (r, t) in zip(regions, lambda_df.time)])
end

function conditional_long_differences(lambda_df, n_obs, treated_regions, treatment_times, controls_of, time_to_index, date_label)

    # The long differences of didint() under the ccc options other than "int" (the difference of
    # a region's lambda between a period and the period before treatment), for every period
    # instead of the treated periods only. For every ccc option and treated region r, with g - 1
    # the period before its treatment, and every other period t:
    #   delta_{j,t} = lambda_{j,t} - lambda_{j,g-1}
    # for j = r and for each control region j of r in t. For t at or after the treatment of r
    # these are the differences behind ATT(r,t); for earlier t they are the same comparison
    # where no effect is expected.
    # Returns one row per (ccc option, treated region, region, period) for which the region and
    # the treated region are observed in both periods, with n = n_{j,t} + n_{j,g-1} (the weight
    # of a control's long difference in didint()).
    date_of_period = Dict(index => date for (date, index) in time_to_index)
    treated_regions = String.(treated_regions)
    treatment_time = Dict(zip(treated_regions, treatment_times))

    rows = NamedTuple{(:region, :time, :period, :ccc, :delta, :n, :treated_region, :base_period, :treat_period),
                      Tuple{String, String, Int, String, Float64, Int, String, Int, Int}}[]
    for option_rows in groupby(lambda_df, :ccc; sort = false)
        option = String(first(option_rows.ccc))
        lambda = Dict(zip(zip(String.(option_rows.region), option_rows.time), option_rows.lambda))
        dates = sort(unique(option_rows.time))
        for r in sort(treated_regions, by = custom_sort_order)
            g = treatment_time[r]
            base = get(date_of_period, time_to_index[g] - 1, nothing)
            (isnothing(base) || !haskey(lambda, (r, base))) && continue
            for t in dates
                (t == base || !haskey(lambda, (r, t))) && continue
                for j in vcat(r, controls_of(r, t))
                    (haskey(lambda, (j, t)) && haskey(lambda, (j, base))) || continue
                    push!(rows, (region = j, time = date_label(t), period = time_to_index[t] - 1, ccc = option,
                                 delta = lambda[(j, t)] - lambda[(j, base)], n = n_obs[(j, t)] + n_obs[(j, base)],
                                 treated_region = r, base_period = time_to_index[base] - 1, treat_period = time_to_index[g] - 1))
                end
            end
        end
    end
    return DataFrame(rows)
end

function integrated_trends_data(lambda_df, fit::CovariateFit, n_obs, treated_regions, treatment_times, controls_of, time_to_index,
                                date_label)

    # The data of the integrated parallel trends plot of Karim & Webb (2026, eqs. 36-38).
    # `lambda_df` and `fit` hold the intercept lambda_{j,t}, the covariate slopes gamma_{j,t} and
    # the covariate means xbar_{j,t} from the regression of the outcome on the covariates in
    # every region-period cell (eq. 36; the first stage under ccc = "int").
    # For every treated region r and every period t that has a preceding period t-1, the change
    # in the predicted outcome of region j, evaluated at the covariate means of r in period t, is
    #   delta_{j -> r,t} = (lambda_{j,t} + gamma_{j,t}' xbar_{r,t}) - (lambda_{j,t-1} + gamma_{j,t-1}' xbar_{r,t})
    # for j = r (eq. 37) and for each control region j of r in t (eq. 38). These are the
    # integrated long differences of didint() under ccc = "int" (eqs. 46-47), taken from one
    # period to the next instead of from the period before treatment.
    # Returns one row per (treated region, region, period) for which both cells of the region and
    # the cell (r,t) of the treated region are observed, with n = n_{j,t} + n_{j,t-1}, the
    # observations behind the change.
    lambda = Dict(zip(zip(String.(lambda_df.region), lambda_df.time), lambda_df.lambda))
    predicted(region, date, x) = lambda[(region, date)] + dot(fit.slopes[(region, date)], x)
    date_of_period = Dict(index => date for (date, index) in time_to_index)
    treated_regions = String.(treated_regions)
    treatment_time = Dict(zip(treated_regions, treatment_times))
    dates = sort(unique(lambda_df.time))

    rows = NamedTuple{(:region, :time, :period, :delta, :n, :treated_region_covars, :treat_period),
                      Tuple{String, String, Int, Float64, Int, String, Int}}[]
    for r in sort(treated_regions, by = custom_sort_order), t in dates
        previous = get(date_of_period, time_to_index[t] - 1, nothing)
        (isnothing(previous) || !haskey(fit.xbar, (r, t))) && continue
        x = fit.xbar[(r, t)]
        for j in vcat(r, controls_of(r, t))
            (haskey(lambda, (j, t)) && haskey(lambda, (j, previous))) || continue
            push!(rows, (region = j, time = date_label(t), period = time_to_index[t] - 1,
                         delta = predicted(j, t, x) - predicted(j, previous, x), n = n_obs[(j, t)] + n_obs[(j, previous)],
                         treated_region_covars = r, treat_period = time_to_index[treatment_time[r]] - 1))
        end
    end
    return DataFrame(rows)
end

function integrated_long_differences(lambda_df, fit::CovariateFit, n_obs, treated_regions, treatment_times, controls_of,
                                     time_to_index, date_label)

    # The integrated long differences of didint() under ccc = "int" (Karim & Webb 2026, eqs.
    # 46-47), for every period instead of the treated periods only. For every treated region r,
    # with g - 1 the period before its treatment, and every other period t:
    #   delta_{j -> r,t} = (lambda_{j,t} + gamma_{j,t}' xbar_{r,t}) - (lambda_{j,g-1} + gamma_{j,g-1}' xbar_{r,t})
    # for j = r and for each control region j of r in t. For t at or after the treatment of r
    # these are the long differences behind ATT(r,t); for earlier t they are the same
    # comparison where no effect is expected.
    # Returns one row per (treated region, region, period) for which the region is observed in
    # both periods and the cell (r,t) of the treated region is observed, with
    # n = n_{j,t} + n_{j,g-1} (the weight of a control's long difference in didint()).
    lambda = Dict(zip(zip(String.(lambda_df.region), lambda_df.time), lambda_df.lambda))
    predicted(region, date, x) = lambda[(region, date)] + dot(fit.slopes[(region, date)], x)
    date_of_period = Dict(index => date for (date, index) in time_to_index)
    treated_regions = String.(treated_regions)
    treatment_time = Dict(zip(treated_regions, treatment_times))
    dates = sort(unique(lambda_df.time))

    rows = NamedTuple{(:region, :time, :period, :delta, :n, :treated_region_covars, :base_period, :treat_period),
                      Tuple{String, String, Int, Float64, Int, String, Int, Int}}[]
    for r in sort(treated_regions, by = custom_sort_order)
        g = treatment_time[r]
        base = get(date_of_period, time_to_index[g] - 1, nothing)
        (isnothing(base) || !haskey(lambda, (r, base))) && continue
        for t in dates
            (t == base || !haskey(fit.xbar, (r, t))) && continue
            x = fit.xbar[(r, t)]
            for j in vcat(r, controls_of(r, t))
                (haskey(lambda, (j, t)) && haskey(lambda, (j, base))) || continue
                push!(rows, (region = j, time = date_label(t), period = time_to_index[t] - 1,
                             delta = predicted(j, t, x) - predicted(j, base, x), n = n_obs[(j, t)] + n_obs[(j, base)],
                             treated_region_covars = r, base_period = time_to_index[base] - 1, treat_period = time_to_index[g] - 1))
            end
        end
    end
    return DataFrame(rows)
end


###########################################################################################
# Section 3: Event study data                                                             #
###########################################################################################

function event_study_lambdas(master_lambda, n_obs, treated_regions, treatment_times, time_to_index)

    # The lambda of every treated region and period under every ccc option, with the period
    # relative to the region's treatment (`time_since_treatment`) and the number of observations
    # of the region in that period (`n`). The event study averages these.
    treatment_period = Dict(zip(String.(treated_regions), [time_to_index[date] for date in treatment_times]))
    treated_rows = master_lambda[in.(String.(master_lambda.region), Ref(keys(treatment_period))), :]
    regions = String.(treated_rows.region)
    return DataFrame(ccc = String.(treated_rows.ccc), region = regions,
                     time_since_treatment = [time_to_index[t] - treatment_period[r] for (r, t) in zip(regions, treated_rows.time)],
                     lambda = treated_rows.lambda,
                     n = [n_obs[(r, t)] for (r, t) in zip(regions, treated_rows.time)])
end

function event_study_data(event_lambdas, weights, ci, hc)

    # For each ccc option and each period relative to treatment: the mean of the treated
    # regions' lambdas (`y`), with its HC standard error and confidence interval from the
    # regression of those lambdas on a constant, and the number of regions behind it (`ngroup`).
    # With `weights`, a region is weighted by its share of the observations of the regions
    # observed at the same period relative to treatment; otherwise the regions count equally.
    # Rows are sorted by ccc option and period.
    rows = NamedTuple{(:ccc, :time_since_treatment, :y, :se, :ci_lower, :ci_upper, :ngroup),
                      Tuple{String, Int, Float64, Union{Float64, Missing}, Union{Float64, Missing}, Union{Float64, Missing}, Int}}[]
    for group in groupby(event_lambdas, [:ccc, :time_since_treatment])
        ngroup = nrow(group)
        weight = weights ? group.n ./ sum(group.n) : fill(1 / ngroup, ngroup)
        y = sum(weight .* group.lambda)
        se, ci_lower, ci_upper = missing, missing, missing

        # Weighted least squares on a constant, as least squares on rows scaled by the square
        # root of their weights; a standard error needs at least two regions
        if ngroup >= 2
            X = reshape(sqrt.(weight), :, 1)
            Y = convert(Vector{Float64}, group.lambda .* sqrt.(weight))
            beta_hat = safe_solve(X, Y)
            if !ismissing(beta_hat)
                resid = Y - X * beta_hat
                se = sqrt(diag(compute_hc_covariance(X, resid, hc))[1])
                t_crit = quantile(TDist(ngroup - 1), 1 - ((1 - ci) / 2))
                ci_lower = first(beta_hat) - t_crit * se
                ci_upper = first(beta_hat) + t_crit * se
            end
        end
        push!(rows, (ccc = first(group.ccc), time_since_treatment = first(group.time_since_treatment), y = y, se = se,
                     ci_lower = ci_lower, ci_upper = ci_upper, ngroup = ngroup))
    end
    event_data = sort!(DataFrame(rows), [:ccc, :time_since_treatment])
    for column in (:se, :ci_lower, :ci_upper)
        any(ismissing, event_data[!, column]) || disallowmissing!(event_data, column)
    end
    return event_data
end
