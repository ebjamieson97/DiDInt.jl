###########################################################################################
# data_checks.jl: argument checks and data cleaning shared by didint() and didint_plot()  #
#                                                                                         #
#   Section 1: Checks of single arguments                                                 #
#   Section 2: Treatment assignment (gvar, treated_regions, treatment_times, policies)     #
#   Section 3: Columns, missing values and regions                                         #
#   Section 4: Dates                                                                      #
#   Section 5: Covariates                                                                 #
#   Section 6: Output for the Stata and R wrappers                                        #
###########################################################################################


###########################################################################################
# Section 1: Checks of single arguments                                                   #
###########################################################################################

function data_type_check(data)

    if !(data isa DataFrame)
        if !((string(typeof(data)) == "Main.RConnector.RDataFrame") || (string(typeof(data)) == "RConnector.RDataFrame"))
	    error("'data' needs to be of type DataFrame (or RConnector.RDataFrame if running from R via JuliaConnectoR)")
        end
    elseif nrow(data) == 0
        error("The data have no rows.")
    end

end

function hc_checks(hc)

    # The HC covariance estimator as one of "hc0", ..., "hc4", from a number or a string
    if hc isa Number
        hc = round(Int, hc)
        if !(hc in [0, 1, 2, 3, 4])
            error("'hc' must be one of 0, 1, 2, 3, or 4.")
        end
        hc = string("hc", hc)
    end
    hc = lowercase(replace(hc, r"\s" => ""))
    if !(hc in ["hc0", "hc1", "hc2", "hc3", "hc4"])
        error("'hc' must be one of $(join(["hc0", "hc1", "hc2", "hc3", "hc4"], ","))")
    end

    return hc
end

function check_option(value::AbstractString, name::AbstractString, options::Vector{String})

    # A string argument in lower case, after checking that it is one of the options
    value = lowercase(value)
    if !(value in options)
        error("'$name' must be one of $(options)")
    end
    return value
end

function check_positive_integer(value::Number, name::AbstractString)

    # A numeric argument rounded to an integer, which must be at least 1
    value = Int(round(value))
    if value < 1
        error("'$name' must be a positive integer.")
    end
    return value
end

function check_ri_kernel_cutoff(ri_kernel_cutoff)

    # The kernel smoothing cutoff as a non-negative integer; nothing or false turn kernel
    # smoothing off (the same as 0)
    if ri_kernel_cutoff === true
        error("'ri_kernel_cutoff' must be a non-negative integer, or nothing or false to turn kernel smoothing off.")
    end
    ri_kernel_cutoff = (isnothing(ri_kernel_cutoff) || ri_kernel_cutoff === false) ? 0 : Int(round(ri_kernel_cutoff))
    if ri_kernel_cutoff < 0
        error("'ri_kernel_cutoff' must be a non-negative integer, or nothing or false to turn kernel smoothing off.")
    end
    return ri_kernel_cutoff
end

function check_date_format(date_format)

    # The date format in lower case (as the date parsing and printing expect it; in upper case
    # "MM" would mean minutes), after checking that it is a supported format or at least only
    # made of years, months, days and separators. Nothing if none was given.
    isnothing(date_format) && return nothing
    date_format = lowercase(date_format)
    if !(date_format in DATE_FORMATS) && !occursin(r"^[ymd/\-. ]+$", date_format)
        error("'date_format' was not recognized. Try one of $DATE_FORMATS.")
    end
    return date_format
end

function check_treated_regions(treated_regions, treatment_times)

    # `treated_regions` and `treatment_times` as vectors of the same length, with each region
    # listed once. A single treatment time applies to every treated region. `treated_regions`
    # may be nothing (didint_plot does not always need it).
    treatment_times = !(treatment_times isa AbstractVector) ? [treatment_times] : treatment_times
    if isempty(treatment_times)
        error("'treatment_times' must have at least one entry.")
    end
    isnothing(treated_regions) && return treated_regions, treatment_times

    treated_regions = !(treated_regions isa AbstractVector) ? [treated_regions] : treated_regions
    if length(treatment_times) == 1 && length(treated_regions) > 1
        treatment_times = fill(treatment_times[1], length(treated_regions))
    end
    if length(treatment_times) != length(treated_regions)
        error("'treatment_times' should either be the same length as the 'treated_regions' vector or of length 1.")
    end
    if !allunique(treated_regions)
        repeated = unique(r for r in treated_regions if count(isequal(r), treated_regions) > 1)
        error("Each treated region can only have one treatment time, but the following regions are listed more than once in 'treated_regions' (or have more than one value in the 'gvar' column): $(join(repeated, ", ")).")
    end
    return treated_regions, treatment_times
end

function symbol_to_string(outcome, region, time, gvar)

    outcome = typeof(outcome) <: Symbol ? string(outcome) : outcome
    region = typeof(region) <: Symbol ? string(region) : region
    time = typeof(time) <: Symbol ? string(time) : time
    gvar = typeof(gvar) <: Symbol ? string(gvar) : gvar

    return outcome, region, time, gvar
end

function check_whole_years(years, name)

    # Numeric dates are years. A fractional one (such as 2003.75 for a quarter) is not rounded,
    # which could put the observation in the wrong year.
    if any(x -> !is_missing_value(x) && abs(x - round(x)) > 1e-6, years)
        example = first(x for x in years if !is_missing_value(x) && abs(x - round(x)) > 1e-6)
        error("Found fractional years in $name (such as $example). Use whole years, or dates (see the 'date_format' argument).")
    end
end

function start_end_date_checks(date_value, date_name, date_format)

    if isnothing(date_value)
        return nothing
    end

    # If it's a number or string, convert to Date, otherwise the function inputs
    # already require to be a date, so just leave it as is
    if eltype(date_value) <: Number
        if is_missing_value(date_value) || isinf(date_value)
            error("'$date_name' cannot be missing or infinite.")
        end
        check_whole_years([date_value], "'$date_name'")
        date_value = round(Int, date_value)
        if length(string(date_value)) != 4
            error("If '$date_name' is a number it must be 4 digits long.")
        end
        return Date(date_value)
    elseif date_value isa AbstractString
        if isnothing(date_format)
            error("If '$date_name' is entered as a string, please specify 'date_format'.")
        end
        return parse_string_to_date_didint(date_value, date_format)
    else
        return date_value
    end
end


###########################################################################################
# Section 2: Treatment assignment (gvar, treated_regions, treatment_times, policies)       #
###########################################################################################

function gvar_or_treatment_times(gvar, treatment_times, treated_regions, data, region;
                                  event = false, check = "estimate_didint")

    # The treated regions and their treatment times, from the `gvar` column or from the
    # `treated_regions` and `treatment_times` arguments (one or the other)
    if isnothing(gvar)
        # treatment_times method being used
        if isnothing(treatment_times)
            error("If 'gvar' is not specified, then 'treatment_times' must be specified!")
        end

        # Check treated_regions only when needed
        if isnothing(treated_regions) && (event || check == "estimate_didint")
            error("If 'gvar' is not specified, then 'treated_regions' must also be specified!")
        end

        return treated_regions, treatment_times
    else
        # gvar method is being used: a region is treated if its gvar is not missing, not 0 and not blank text
        if !isnothing(treatment_times) || !isnothing(treated_regions)
            error("If 'gvar' is specified, do not specify 'treatment_times' and 'treated_regions'!")
        end

        # (an infinite one counts as missing)
        infinite = is_infinite_value.(data[!, gvar])
        if any(infinite)
            @warn "Found infinite values in the 'gvar' column. They are treated as missing: those regions count as never treated."
        end
        mask = .!is_missing_value.(data[!, region]) .&& .!is_blank.(data[!, region]) .&& .!is_missing_value.(data[!, gvar]) .&& .!infinite .&&
               .!in.(data[!, gvar], Ref((0, "0", "0.0"))) .&& .!is_blank.(data[!, gvar])
        filtered = unique(data[mask, [region, gvar]])
        if nrow(filtered) == 0
            error("No treated regions were found: every value of the 'gvar' column is missing or 0.")
        end
        treated_regions = filtered[!, region]
        treatment_times = filtered[!, gvar]

        return treated_regions, treatment_times
    end
end

function clean_region_names(regions)

    # Region names without spaces before or after them, and categorical values as plain ones
    if regions isa AbstractString
        return String(strip(regions))
    elseif regions isa CategoricalValue
        return clean_region_names(unwrap(regions))
    elseif !(regions isa AbstractVector)
        return regions
    end
    if Base.nonmissingtype(eltype(regions)) <: CategoricalValue
        regions = unwrap.(regions)
    end
    has_outer_spaces(r) = r isa AbstractString && !isempty(r) && (isspace(first(r)) || isspace(last(r)))
    any(has_outer_spaces, regions) || return regions
    return [r isa AbstractString ? String(strip(r)) : r for r in regions]
end

function clean_region_column(data, region)

    # The data with clean names in the region column (the user's data are not changed)
    region in names(data) || return data
    cleaned = clean_region_names(data[!, region])
    cleaned === data[!, region] && return data
    data = DataFrame(data; copycols = false)
    data[!, region] = cleaned
    return data
end

function match_region_type(treated_regions, data, region)

    # Numeric treated regions as they are stored in the region column, so that the region 1
    # is found in a column that holds 1.0
    (isnothing(treated_regions) || !(region in names(data))) && return treated_regions
    is_vector = treated_regions isa AbstractVector
    column_type = Base.nonmissingtype(eltype(data[!, region]))
    given_type = is_vector ? Base.nonmissingtype(eltype(treated_regions)) : typeof(treated_regions)
    if !(column_type <: Number && given_type <: Number) || column_type == given_type
        return treated_regions
    end
    stored = Dict(r => r for r in unique(data[!, region]) if !ismissing(r))
    return is_vector ? [get(stored, r, r) for r in treated_regions] : get(stored, treated_regions, treated_regions)
end

# Policy label of every treated region when neither `pvar` nor `treated_policies` is given
const DEFAULT_POLICY = "1"

function normalize_policy_label(value)

    # A policy label as a string, or nothing for "no policy": missing, 0, "0" or ""
    ismissing(value) && return nothing
    if value isa Real
        value == 0 && return nothing
        return isinteger(value) ? string(Int(value)) : string(value)
    end
    label = strip(string(value))
    return label in ("", "0", "0.0") ? nothing : String(label)
end

function policy_assignments(pvar, treated_policies, treated_regions, gvar, data, region)

    # Policy of each treated region, keyed by the region as a string. Mirrors gvar /
    # treatment_times: `pvar` names a column holding each region's policy, `treated_policies`
    # gives one policy per element of `treated_regions`; use one or the other. Without either,
    # every treated region has the same policy.
    regions = treated_regions isa AbstractVector ? treated_regions : [treated_regions]
    if !isnothing(pvar) && !isnothing(treated_policies)
        error("Specify either 'pvar' or 'treated_policies', not both!")
    end
    if isnothing(pvar) && isnothing(treated_policies)
        return Dict(string(r) => DEFAULT_POLICY for r in regions)
    end

    if !isnothing(treated_policies)
        if !isnothing(gvar)
            error("'treated_policies' is matched to 'treated_regions' by position, so it cannot be used with 'gvar'. Use 'pvar' instead.")
        end
        policies = treated_policies isa AbstractVector ? treated_policies : [treated_policies]
        if length(policies) == 1 && length(regions) > 1
            policies = fill(policies[1], length(regions))
        end
        if length(policies) != length(regions)
            error("'treated_policies' should either be the same length as the 'treated_regions' vector or of length 1.")
        end
        labels = normalize_policy_label.(policies)
        if any(isnothing, labels)
            error("Every treated region needs a policy: 'treated_policies' cannot contain missing, 0, \"0\" or \"\".")
        end
        return Dict(string(r) => label for (r, label) in zip(regions, labels))
    end

    # pvar: the policy must be constant within a region and present for every treated region
    pvar = string(pvar)
    if !(pvar in names(data))
        error("The 'pvar' column $pvar could not be found in the data.")
    end
    assignments = Dict{String, String}()
    for r in regions
        rows = isequal.(data[!, region], r)
        any(rows) || continue    # not in the data: ignored, with a warning (validate_treated_regions)
        labels = unique(normalize_policy_label.(data[rows, pvar]))
        labels = filter(!isnothing, labels)
        if isempty(labels)
            error("No policy found in the 'pvar' column $pvar for treated region $r.")
        elseif length(labels) > 1
            error("The 'pvar' column $pvar is not constant within region $r: found $(join(labels, ", ")).")
        end
        assignments[string(r)] = labels[1]
    end
    return assignments
end

function validate_treated_regions(treated_regions, treatment_times, data_copy)

    # Drop, with a warning, the treated regions that are not in the data
    missing_regions = setdiff(treated_regions, data_copy.region_71X9yTx)
    if !isempty(missing_regions)
        @warn "The following 'treated_regions' could not be found in the data $(join(missing_regions, ", ")).\nOnly found the following regions $(join(unique(data_copy.region_71X9yTx), ", "))"
        keep_mask = treated_regions .∉ Ref(missing_regions)
        treated_regions = treated_regions[keep_mask]
        treatment_times = treatment_times[keep_mask]
        if length(treated_regions) == 0 || length(treatment_times) == 0
            error("No valid 'treated_regions' were found in the data.")
        end
    end
    return treated_regions, treatment_times
end

function drop_treated_regions_without_window(data_copy, treated_regions, treatment_times)

    # Under common adoption, drop the treated regions that are not observed both before their
    # treatment time and from it on: they say nothing about the change at treatment
    keep = map(zip(treated_regions, treatment_times)) do (r, treat_time)
        first_period, last_period = extrema(data_copy[data_copy.region_71X9yTx .== r, :time_71X9yTx])
        first_period < treat_time <= last_period
    end
    if !all(keep)
        dropped = treated_regions[.!keep]
        @warn "The following treated regions are not observed both before and from their treatment time. They are left out of the analysis: $(join(dropped, ", "))"
        data_copy = data_copy[data_copy.region_71X9yTx .∉ Ref(Set(dropped)), :]
        treated_regions, treatment_times = treated_regions[keep], treatment_times[keep]
    end
    return data_copy, treated_regions, treatment_times
end

function drop_unused_treated_regions(data_copy, treated_regions, treatment_times, match_to_these_dates, time_to_index,
                                     use_pre_controls; hint = "")

    # Under staggered adoption, drop the treated regions that enter no estimate: no ATT(r,t) can
    # be computed for them (for example because they are not observed in the period before their
    # treatment) and they are not a control for another cohort either. They are left out of the
    # first stage and of the inference as well. `hint` is added to the warning (see start_date_hint).

    # observed[i, p]: does region i have observations in period p?
    regions = unique(data_copy.region_71X9yTx)
    region_index = Dict(r => i for (i, r) in enumerate(regions))
    observed = falses(length(regions), length(match_to_these_dates))
    for row in eachrow(unique(data_copy[:, [:region_71X9yTx, :time_71X9yTx]]))
        observed[region_index[row.region_71X9yTx], time_to_index[row.time_71X9yTx]] = true
    end

    # Treatment period of every region (0 without one)
    treated_from = zeros(Int, length(regions))
    for (r, g) in zip(treated_regions, treatment_times)
        treated_from[region_index[r]] = time_to_index[g]
    end

    # Regions with an ATT(r,t), and the controls of those ATT(r,t)'s
    has_att, is_control = falses(length(regions)), falses(length(regions))
    for g in unique(treated_from[treated_from .> 0]), t in g:length(match_to_these_dates)
        both_periods = observed[:, g - 1] .& observed[:, t]
        treated = both_periods .& (treated_from .== g)
        controls = both_periods .& ((treated_from .== 0) .| (use_pre_controls .& (treated_from .> t)))
        if any(treated) && any(controls)
            has_att .|= treated
            is_control .|= controls
        end
    end
    any(has_att) || return data_copy, treated_regions, treatment_times    # the error comes with the long differences

    unused = Set(regions[(treated_from .> 0) .& .!has_att .& .!is_control])
    if !isempty(unused)
        keep = treated_regions .∉ Ref(unused)
        @warn "No ATT can be computed for the following treated regions, because there are no observations of them (or of any control region) in the period before their treatment and in a period from their treatment on. They are left out of the analysis: $(join(treated_regions[.!keep], ", "))$hint"
        data_copy = data_copy[data_copy.region_71X9yTx .∉ Ref(unused), :]
        treated_regions, treatment_times = treated_regions[keep], treatment_times[keep]
    end
    return data_copy, treated_regions, treatment_times
end


###########################################################################################
# Section 3: Columns, missing values and regions                                           #
###########################################################################################

function validate_data(data_copy, outcome, region, time, covariates, treatment_times, date_format;
                                   warn_missing_covariates = true)

    # Ensure the specified outcome, region, and time columns exist in the data
    missing_cols = [col for col in [outcome, region, time] if !(col in names(data_copy))]
    if !isempty(missing_cols)
        error("The following columns could not be found in the data ", join(missing_cols, ", "))
    end

    # Ensure the outcome variable is a numeric variable and create outcome column
    outcome_nonmissingtype = Base.nonmissingtype(eltype(data_copy[!, outcome]))
    if !(outcome_nonmissingtype <: Number)
        error("Column '$outcome' must be numeric, but found $(eltype(data_copy[!, outcome]))")
    end
    data_copy.outcome_71X9yTx = data_copy[!, outcome]
    data_copy = infinite_to_missing(data_copy, "outcome_71X9yTx", "'outcome'")
    data_copy = infinite_to_missing(data_copy, time, "'time'")
    data_copy = blank_to_missing(data_copy, region, "'region'")
    data_copy = blank_to_missing(data_copy, time, "'time'")

    # Check that the specified covariates exist
    if !isnothing(covariates)
        if isa(covariates, AbstractString)
            covariates = [covariates]
        end
        covariates = unique(covariates)
        missing_cov = [col for col in covariates if !(col in names(data_copy))]
        if !isempty(missing_cov)
            error("The following covariates could not be found in the data $(join(missing_cov, ", "))")
        end
        for cov in covariates
            data_copy = infinite_to_missing(data_copy, cov, "'$cov'")
            data_copy = blank_to_missing(data_copy, cov, "'$cov'")
        end
    elseif warn_missing_covariates
        @warn "No covariates specified!"
    end

    # Ensure that treatment_times, if a number, are all 4 digit entries
    if any(x -> is_missing_value(x) || is_infinite_value(x), treatment_times isa AbstractVector ? treatment_times : [treatment_times])
        error("'treatment_times' cannot contain missing or infinite values.")
    end
    if Base.nonmissingtype(eltype(treatment_times)) <: Number
        check_whole_years(treatment_times, "the treatment times")
        treatment_times = round.(Int, treatment_times)
        treatment_times_numeric = true
        if isnothing(date_format)
            date_format = "yyyy"
        end
        if lowercase(date_format) != "yyyy"
            error("If 'treatment_times' are entered as a number, the 'date_format' must be \"yyyy\".")
        end
        if treatment_times isa AbstractVector
            unique_lengths = unique(length.(string.(treatment_times)))
        else
            unique_lengths = [length(string(treatment_times))]
            treatment_times = [treatment_times]
        end
        if length(unique_lengths) == 1
            if unique_lengths[1] != 4
                error("If 'treatment_times' are entered as numbers, they must all be 4 digits long in 'yyyy' date_format. 'treatment_times' found are $(join(treatment_times, ", "))")
            end
        else
            error("Detected multiple unique date_formats in 'treatment_times'.")
        end
        treatment_times = Date.(treatment_times)
    else
        treatment_times_numeric = false
    end

    # A numeric time column must hold 4 digit years
    nonmissing_time_type = Base.nonmissingtype(eltype(data_copy[!, time]))
    if nonmissing_time_type <: Number
        check_whole_years(data_copy[!, time], "the 'time' column")
        data_copy[!, time] = [is_missing_value(t) ? missing : round(Int, t) for t in data_copy[!, time]]
        time_column_numeric = true
        unique_time_lengths = unique(length.(string.(skipmissing(data_copy[!, time]))))
        if isempty(unique_time_lengths) || length(unique_time_lengths) > 1 || unique_time_lengths[1] != 4
            error("The 'time' column was found to be numeric but consisting of values of ambiguous date formatting (i.e. not consistent 4 digit entries.\nFound entries of the following lengths $(join(unique_time_lengths, ", "))")
        end
    else
        time_column_numeric = false
    end

    if xor(time_column_numeric, treatment_times_numeric)
        error("If 'time' column is numeric or 'treatment_times' is numeric, then both must be numeric.")
    end

    return data_copy, treatment_times, covariates
end

# A value that counts as missing: missing, nothing or NaN
is_missing_value(x) = x === missing || x === nothing || (x isa AbstractFloat && isnan(x))

is_infinite_value(x) = x isa AbstractFloat && isinf(x)

function infinite_to_missing(data_copy, column, label)

    # Infinite values (the result of log(0) or of a division by zero) become missing, with a warning
    if any(is_infinite_value, data_copy[!, column])
        @warn "Found infinite values in the $label column (they can come from a division by zero or from log(0)). Treating them as missing."
        data_copy[!, column] = [is_infinite_value(x) ? missing : x for x in data_copy[!, column]]
    end
    return data_copy
end

is_blank(x) = x isa Union{AbstractString, CategoricalValue{<:AbstractString}} && all(isspace, string(x))

function blank_to_missing(data_copy, column, label)

    # Text that is empty or has only spaces is not a category, a region or a date but missing, with a warning
    if any(is_blank, data_copy[!, column])
        @warn "Found blank text in the $label column. Treating it as missing."
        cleaned = copy(allowmissing(data_copy[!, column]))
        cleaned[is_blank.(cleaned)] .= missing
        data_copy[!, column] = cleaned
    end
    return data_copy
end

function drop_missing_rows(data_copy, column, label)

    # Drop the rows where `column` is missing, with a warning that names the column as `label`
    is_missing = is_missing_value.(data_copy[!, column])
    if any(is_missing)
        @warn "Found missing values in the $label column. Dropping those rows."
        data_copy = data_copy[.!is_missing, :]
    end
    return data_copy
end

function check_missing_vals(data_copy, region, time, covariates)

    # Drop the rows with a missing outcome, region, time or covariate
    data_copy = drop_missing_rows(data_copy, "outcome_71X9yTx", "'outcome'")
    data_copy = drop_missing_rows(data_copy, region, "'region'")
    data_copy = drop_missing_rows(data_copy, time, "'time'")
    if !(isnothing(covariates))
        for cov in covariates
            data_copy = drop_missing_rows(data_copy, cov, "'$cov'")
        end
    end
    if nrow(data_copy) == 0
        error("No observations are left after dropping those with missing values.")
    end

    return data_copy
end

function validate_region_types(treated_regions, data_copy, region)

    # Validate that treated_regions and the region column have compatible types.
    # Both must be either numeric or string types.

    treated_regions_type = Base.nonmissingtype(eltype(treated_regions))
    region_column_type = Base.nonmissingtype(eltype(data_copy[!, region]))

    if !((treated_regions_type <: Number && region_column_type <: Number) ||
         (treated_regions_type <: AbstractString && region_column_type <: AbstractString))
        error("'treated_regions' and the 'region' column ($region) must both be numerical or both be strings.\n" *
              "Instead, found 'treated_regions' $treated_regions_type and '$region' $region_column_type.")
    end
end

function validate_string_treated_regions(data_copy; treated_regions = nothing)

    # Convert the regions (and the treated regions) to strings
    data_copy.region_71X9yTx = string.(data_copy.region_71X9yTx)
    if isnothing(treated_regions)
        return data_copy, treated_regions
    end
    treated_regions = string.(treated_regions)
    check_regions = unique(data_copy.region_71X9yTx)
    missing_regions = setdiff(treated_regions, check_regions)
    if !isempty(missing_regions)
        error("The regions $missing_regions could not be found among the regions in the data $check_regions")
    end
    return data_copy, treated_regions

end


###########################################################################################
# Section 4: Dates                                                                        #
###########################################################################################

function get_sep_info(date::AbstractString)

    # Positions and types of the separators (/ or -) in a date string
    sep_positions = findall(c -> c in ['/', '-'], date)
    sep_types = unique(date[i] for i in sep_positions)
    return (sep_positions, sep_types)
end

function check_date_strings(dates, name)

    # Check that every date string has the separators of the first one, in the same positions
    ref_positions, ref_sep_types = get_sep_info(dates[1])
    if length(ref_sep_types) > 1
        error("First date in $name uses mixed separators: - and /.")
    end
    for (i, date) in enumerate(dates)
        sep_positions, sep_types = get_sep_info(date)
        if sep_positions != ref_positions
            error("$i Separator positions differs from the first date in $name in date entry $i $date")
        end
        if length(sep_types) > 1
            error("$i Date found in $name (entry $i) which uses multiple separator types $date")
        end
        if sep_types != ref_sep_types
            error("$i Date found in $name (entry $i $date) which uses different separator types from first date.")
        end
    end
end

function check_year_month_strings(dates, name)

    # Dates in the format "yyyym00" have one or two digits for the month, so their lengths differ
    i = findfirst(date -> !occursin(r"^[0-9]{4}[mM][0-9]{1,2}$", date), dates)
    if !isnothing(i)
        error("With date_format = \"yyyym00\" every date must look like 2001m9 or 2001m12, but found $(dates[i]) in $name.")
    end
end

function validate_and_convert_dates(data_copy, time, treatment_times, date_format, freq, start_date, end_date)

    # Validate date formats in time column and treatment_times, convert to Date objects,
    # validate freq argument, and filter data by date range.

    # Check that time column entries are all in the same date format
    nonmissing_time_type = Base.nonmissingtype(eltype(data_copy[!, time]))
    year_month = date_format == "yyyym00"
    if nonmissing_time_type <: AbstractString || nonmissing_time_type <: Number
        dates_str = string.(data_copy[!, time])
        if year_month && nonmissing_time_type <: AbstractString
            check_year_month_strings(dates_str, "the 'time' column")
        elseif length(unique(length.(dates_str))) != 1
            error("Dates in the 'time' column are not all the same length!")
        end
        if unique(length.(dates_str))[1] != 4 && nonmissing_time_type <: Number
            error("If 'time' is a numeric column, dates must be 4 digits long.")
        end
    end
    if nonmissing_time_type <: AbstractString
        check_date_strings(dates_str, "'time' column")
    end

    # Check that treatment_times, if strings, are entered in the same date format
    if eltype(treatment_times) <: AbstractString
        check_date_strings(treatment_times, "'treatment_times'")
        year_month && check_year_month_strings(treatment_times, "'treatment_times'")
    end

    # Check that time column and treatment_times have the same date format if they are both strings
    if nonmissing_time_type <: AbstractString && eltype(treatment_times) <: AbstractString
        treatment_times_length = length(treatment_times[1])
        date_column_entry_length = length(data_copy[!, time][1])
        if treatment_times_length != date_column_entry_length && !year_month
            error("'treatment_times' and 'time' column were found to have date strings with different lengths.")
        end
        sep_positions_time, sep_types_time = get_sep_info(data_copy[!, time][1])
        sep_positions_treatment, sep_types_treatment = get_sep_info(treatment_times[1])
        if sep_positions_time != sep_positions_treatment
            error("'treatment_times' and 'time' column have different separator positions.")
        end
        if sep_types_time != sep_types_treatment
            error("'treatment_times' and 'time' column have different separator types.")
        end
    end

    # Make sure the time column is a Date object
    if nonmissing_time_type <: Number
        data_copy.time_71X9yTx = Date.(data_copy[!, time])
    elseif nonmissing_time_type <: AbstractString
        if isnothing(date_format)
            error("If 'time' column is a String column, must specify the 'date_format' argument.")
        end
        data_copy.time_71X9yTx = parse_string_to_date_didint.(data_copy[!, time], date_format)
    elseif nonmissing_time_type <: Date
        data_copy.time_71X9yTx = data_copy[!, time]
    else
        error("'time' column must be a String, Date, or Number column.")
    end

    # Convert treatment_times to Date objects
    if Base.nonmissingtype(eltype(treatment_times)) <: Date
        treatment_times = convert(Vector{Date}, treatment_times)
    else
        if isnothing(date_format)
            error("If 'treatment_times' are entered as strings, please specify 'date_format'.")
        end
        treatment_times = parse_string_to_date_didint.(treatment_times, date_format)
    end

    # Check freq args
    if !isnothing(freq)
        freq = lowercase(freq)
        freq_options = ["week", "weeks", "weekly", "day", "days", "daily", "month", "months", "monthly", "year", "years", "yearly"]
        if !(freq in freq_options)
            error("'freq' was not set to a valid option. Try one of $freq_options")
        end
    end

    # Keep the data between start_date and end_date (by default, the first and last dates in the data).
    # all_times holds the dates that are kept: the others do not affect the length of the periods.
    if isnothing(start_date)
        start_date = minimum(data_copy.time_71X9yTx)
    end
    if isnothing(end_date)
        end_date = maximum(data_copy.time_71X9yTx)
    end
    data_copy = data_copy[(data_copy.time_71X9yTx .>= start_date) .& (data_copy.time_71X9yTx .<= end_date), :]

    if nrow(data_copy) == 0
        error("After filtering by 'start_date' and 'end_date' found only 0 rows of data!")
    end
    all_times = sort(unique(data_copy.time_71X9yTx))

    return data_copy, treatment_times, start_date, end_date, all_times, freq
end


###########################################################################################
# Section 5: Covariates                                                                   #
###########################################################################################

function process_covariates(covariates, data_copy, ref, factor)

    # Convert categorical covariates into numeric dummy variable columns, one per category other
    # than the reference category (`ref`, or the first category), and numeric covariates to
    # Float64. Columns of strings and categorical columns are categorical, and so are the numeric
    # columns named in `factor`. The categories are sorted (those of a CategoricalArray by its
    # levels), so that the order of the dummies, which decides which one is dropped when they
    # are collinear, does not depend on the order of the rows.
    # A covariate with a single category is left out, with a warning. A dummy whose name is that
    # of another covariate gets an underscore after its name.
    # A name in `factor` that is not a covariate is ignored, with a warning.
    # Returns the data, the names of the covariate columns to use, and the covariates without
    # those left out.
    covariates = isnothing(covariates) ? String[] : covariates
    factor = isnothing(factor) ? String[] : vcat(factor)
    ref = isnothing(ref) ? Dict{String, Any}() : Dict(string(name) => category for (name, category) in ref)
    column_type(cov) = Base.nonmissingtype(eltype(data_copy[!, cov]))
    is_categorical(cov) = column_type(cov) <: Union{AbstractString, CategoricalValue} || (cov in factor && column_type(cov) <: Number)
    for name in unique(factor)
        name in covariates || @warn "'factor' contains '$name', which is not one of the 'covariates'. It is ignored."
    end
    for name in sort(collect(keys(ref)))
        if !(name in covariates)
            error("'ref' gives a reference category for '$name', which is not one of the 'covariates'.")
        elseif !is_categorical(name)
            error("'ref' gives a reference category for '$name', which is not a categorical covariate.")
        end
    end

    covariates_to_include, single_category = String[], String[]
    function dummy_name(name)
        while name in covariates || name in covariates_to_include
            name *= "_"
        end
        return name
    end
    for cov in covariates
        if is_categorical(cov)
            # (adding 0 turns true into 1 and -0.0 into 0.0)
            column = column_type(cov) <: Number ? data_copy[!, cov] .+ 0 : data_copy[!, cov]
            categories = sorted_categories(column)
            labels = category_label.(categories)
            if length(categories) < 2
                push!(single_category, cov)
                continue
            end

            reference = 1
            if haskey(ref, cov)
                refcat = category_label(ref[cov])
                reference = findfirst(==(refcat), labels)
                isnothing(reference) && error("Reference category '$refcat' not found in column '$cov'.")
            end

            if length(categories) > 2
                for i in eachindex(categories)
                    i == reference && continue
                    newcol = dummy_name("$(cov)_$(labels[i])")
                    data_copy[!, newcol] = (column .== categories[i]) .|> Int
                    push!(covariates_to_include, newcol)
                end
            else
                # One dummy for the non-reference category
                newcol = dummy_name("$(cov)_not_$(labels[reference])")
                data_copy[!, newcol] = (column .!= categories[reference]) .|> Int
                push!(covariates_to_include, newcol)
            end
        elseif column_type(cov) <: Number
            data_copy[!, cov] = convert(Vector{Float64}, data_copy[!, cov])
            push!(covariates_to_include, cov)
        else
            error("$cov column was found to be ($(column_type(cov))) neither of type Number, AbstractString, nor CategoricalValue!")
        end
    end
    if !isempty(single_category)
        @warn "The following covariates have only one category and are left out: $(join(single_category, ", "))"
    end

    return data_copy, covariates_to_include, filter(!in(single_category), covariates)

end

# The distinct categories of a column in sorted order, or in the order of its levels
sorted_categories(column) = sort(unique(column))
function sorted_categories(column::CategoricalArray)
    present = Set(unwrap.(unique(column)))
    return filter(in(present), unwrap.(levels(column)))
end

# A category as a string: whole numbers without decimals, whatever their type
category_label(x::CategoricalValue) = category_label(unwrap(x))
category_label(x::Number) = isinteger(x) && abs(x) < 1e15 ? string(Int(x)) : string(x)
category_label(x) = string(x)


###########################################################################################
# Section 6: Output for the Stata and R wrappers                                          #
###########################################################################################

function init_wrapper_check(wrapper)

    if !isnothing(wrapper)
        wrapper = lowercase(replace(wrapper, r"\s" => ""))
        wrapper_options = ["julia", "stata", "r"]
        if !(wrapper in wrapper_options)
            error("'wrapper' must be one of 'julia', 'stata', or 'r'.")
        end
    end
    return wrapper

end

function wrapper_check(results, wrapper)

    # Dates are returned to R as strings
    if isnothing(wrapper) || wrapper == "julia"
        return results
    elseif wrapper == "r"
	    for col in names(results)
            if eltype(results[!, col]) <: Date
           	    results[!, col] = string.(results[!, col])
       	    end
        end
    end
    return results

end
