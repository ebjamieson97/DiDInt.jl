###########################################################################################
# common_computation.jl: the first stage, shared by didint() and didint_plot()            #
#                                                                                         #
#   Section 1: Least squares and HC covariance estimators                                 #
#   Section 2: First-stage results beyond the lambdas (CovariateFit)                      #
#   Section 3: The first stage: lambda_{r,t} for every region and period                   #
#   Section 4: The first stage with covariances, for edge-case standard errors            #
#                                                                                         #
# The first stage of DID-INT (Karim & Webb 2025, eq. 45) is the regression                #
#   Y_i = sum_{r,t} lambda_{r,t} I(r,t) + f(X_i) + e_i,                                   #
# where I(r,t) marks the observations of region r in period t (a "cell") and f(X) is       #
# linear in the covariates with slopes that are common to all cells ("hom"), vary by      #
# region ("region"), by period ("time"), by region plus period ("add") or by cell ("int").   #
# lambda_{r,t} is the covariate-adjusted mean outcome of the cell.                        #
###########################################################################################


###########################################################################################
# Section 1: Least squares and HC covariance estimators                                   #
###########################################################################################

function safe_solve(X::Matrix, Y::Vector)

    # Least-squares coefficients of Y on X, or missing (with a warning) if they cannot be
    # computed. Only failures of the linear algebra are turned into missing; anything else
    # (such as running out of memory) is an error.
    try
        return X \ Y
    catch e
        e isa Union{SingularException, LAPACKException, PosDefException, RankDeficientException} || rethrow()
        @warn "$e"
        return missing
    end
end

function compute_hc_covariance(X::Matrix, resid::Vector, hc::AbstractString)

    # Heteroskedasticity-consistent covariance matrix of least-squares coefficients,
    # (X'X)^-1 X' Omega X (X'X)^-1 with Omega diagonal: HC0 (White 1980), HC1-HC3 (MacKinnon &
    # White 1985) or HC4 (Cribari-Neto 2004)
    n, k = size(X)
    XXinv = inv(X' * X)

    # Leverages (the diagonal of the hat matrix X(X'X)^-1 X'), needed for HC2/HC3/HC4
    if hc in ["hc2", "hc3", "hc4"]
        h = [X[i,:]' * XXinv * X[i,:] for i in 1:n]
    end

    # Diagonal of Omega
    if hc == "hc0"
        omega_diag = resid .^ 2
    elseif hc == "hc1"
        omega_diag = (n / (n - k)) .* (resid .^ 2)
    elseif hc == "hc2"
        omega_diag = (resid .^ 2) ./ (1 .- h)
    elseif hc == "hc3"
        omega_diag = (resid .^ 2) ./ ((1 .- h) .^ 2)
    elseif hc == "hc4"
        h_bar = mean(h)
        delta = min.(Ref(4), h ./ h_bar)
        # Rounding can put a leverage of 1 slightly above 1; without the max, the negative base
        # raised to a non-integer power would throw an error
        omega_diag = (resid .^ 2) ./ (max.(1 .- h, 0.0) .^ delta)
    end

    # A row with leverage 1 (such as the single treated row of an ATT(r,t) regression) leaves
    # HC2-HC4 undefined. Rounding can put h a hair below 1 and turn 0/0 into an arbitrary
    # finite number, so such rows are set to NaN and the SE is NaN.
    if hc in ["hc2", "hc3", "hc4"]
        omega_diag[h .> 1 - 1e-10] .= NaN
    end

    return XXinv * (X' * (omega_diag .* X)) * XXinv
end


###########################################################################################
# Section 2: First-stage results beyond the lambdas (CovariateFit)                        #
###########################################################################################

# First-stage estimates other than the cell intercepts lambda, keyed by cell (region, period).
# `slopes` holds the covariate slopes gamma_{r,t} implied by the ccc, in the order of
# `covariates` (0 for a covariate dropped in that cell), and `xbar` the cell's covariate
# means; the integrated long differences need both (Karim & Webb 2025, eqs. 46-47). For the
# cells of an edge case under ccc = "int", `cell_vcov` holds the HC covariance of (lambda,
# gamma) from the cell's regression, which edge_case_se_integrated needs.
# The last two fields describe what the data leave undetermined. Under ccc = "int",
# `null_space` holds, for every cell whose regression drops covariates, the directions in
# which that cell's slopes can move without changing its fit (one column per dropped
# covariate; see null_space_basis), and `covariate_scale` the root mean square of every
# covariate over the data, the unit in which differences between covariate means are judged
# (see dropped_covariate_effects). Under ccc = "add", `lambda_shifts` holds, for every
# direction in which the additive slopes are undetermined and the lambdas change, the change
# in every cell's lambda and the covariates involved, and `additive_rank` the rank of the
# first-stage design and the rank expected (see additive_lambda_shifts!); both are empty
# when the lambdas are uniquely determined.
const LambdaShift = NamedTuple{(:shift, :covariates), Tuple{Dict{Tuple{String, Date}, Float64}, Vector{String}}}

struct CovariateFit
    covariates::Vector{String}
    slopes::Dict{Tuple{String, Date}, Vector{Float64}}
    xbar::Dict{Tuple{String, Date}, Vector{Float64}}
    cell_vcov::Dict{Tuple{String, Date}, Matrix{Float64}}
    null_space::Dict{Tuple{String, Date}, Matrix{Float64}}
    covariate_scale::Vector{Float64}
    lambda_shifts::Vector{LambdaShift}
    additive_rank::Vector{Int}
end

function CovariateFit(covariates::Vector{String})
    return CovariateFit(covariates, Dict{Tuple{String, Date}, Vector{Float64}}(), Dict{Tuple{String, Date}, Vector{Float64}}(),
                        Dict{Tuple{String, Date}, Matrix{Float64}}(), Dict{Tuple{String, Date}, Matrix{Float64}}(),
                        Float64[], LambdaShift[], Int[])
end

# Relative tolerance of the checks of what the data leave undetermined (dropped_covariate_effects
# under ccc = "int", additive_lambda_shifts! and additive_att_shifts under ccc = "add"):
# a change smaller than this share of the size of the quantities involved counts as zero
const IDENTIFICATION_RTOL = 1e-8


###########################################################################################
# Section 3: The first stage: lambda_{r,t} for every region and period                     #
###########################################################################################

# Columns that identify a cell: the region and the period (as a string)
const CELL_COLUMNS = [:region_71X9yTx, :time_71X9yTx]

function first_stage(data_working, ccc, covariates_to_include, hc, edgecase;
                     time_to_index = nothing, treatment_times = nothing, match_to_these_dates = nothing,
                     treated_regions = nothing, use_pre_controls = nothing, common_adoption = false, warn = true)

    # Estimate lambda_{r,t} for every cell under the chosen ccc (Karim & Webb 2025, eq. 45).
    # Returns
    #   lambda_df    one row per cell: region, time, lambda, lambda_index, ccc
    #   vcov_lambda  the covariance matrix of the lambdas, indexed by lambda_index. It is only
    #                computed with `edgecase`, for the cells that an edge-case standard error
    #                needs (zero elsewhere); otherwise it is `nothing`
    #   fit          the covariate slopes and covariate means of every cell (a CovariateFit)
    # The lambdas are not estimated from the one large regression. Under "int" each cell has
    # its own regression. Under "hom", "region", "time" and "add" the slopes are estimated from
    # outcomes and covariates demeaned within cells (the Frisch-Waugh-Lovell theorem) and
    # lambda_{r,t} = ybar_{r,t} - gamma' xbar_{r,t}. Both give the lambdas of the large regression.
    # `warn = false` silences the warnings about collinear covariates (used when the first
    # stage is re-estimated for the jackknife, after the full sample has been reported on).

    # Covariate means of every cell
    fit = CovariateFit(String[string(cov) for cov in covariates_to_include])
    for cell in groupby(data_working, [:region_71X9yTx, :time_dmG5fpM])
        fit.xbar[(cell.region_71X9yTx[1], cell.time_dmG5fpM[1])] = Float64[mean(cell[!, Symbol(cov)]) for cov in covariates_to_include]
    end

    # With covariates: the outcome and the covariates demeaned within cells, and the covariates
    # that each slope block keeps. The kept covariates are determined once, here, and used by
    # the regular and the edge-case procedure alike, so that both estimate the same model.
    kept = Dict{Tuple{String, String}, Vector{Int}}()
    if ccc != "none" && !isempty(covariates_to_include)
        data_working = with_demeaned_columns(data_working, fit.covariates)
        kept, null_space = kept_covariates(data_working, ccc, fit.covariates; warn = warn)
        # Under "int": what the cells that drop covariates leave undetermined, for the check
        # of which ATT(r,t)'s that affects (warn_dropped_covariates_int)
        for ((region, time), basis) in null_space
            fit.null_space[(region, Date(time))] = basis
        end
        append!(fit.covariate_scale, Float64[sqrt(mean(abs2, data_working[!, Symbol(cov)])) for cov in covariates_to_include])
    end

    # With `edgecase`, the cells behind an ATT(r,t) with a single control (if there are any) get
    # their lambdas and the covariances of their lambdas from first_stage_edgecase, together
    # with every cell that shares slopes with them. The other cells go through the regular
    # procedure below, which is cheaper. Under common adoption the edge case is another one
    # (see find_edgecase_cells_common).
    edgecase_cells = !edgecase ? nothing :
                     common_adoption ? find_edgecase_cells_common(data_working, treated_regions) :
                     find_edgecase_cells(data_working, treated_regions, treatment_times, time_to_index,
                                         match_to_these_dates, use_pre_controls)
    has_edgecase = !isnothing(edgecase_cells)
    if has_edgecase
        # One row per cell of the whole data, to be filled by both procedures
        skeleton = sort!(unique(select(data_working, CELL_COLUMNS)), CELL_COLUMNS)
        n_cells = nrow(skeleton)
        skeleton.lambda = fill(NaN, n_cells)
        skeleton.lambda_index = 1:n_cells
        rename!(skeleton, :region_71X9yTx => :region, :time_71X9yTx => :time)
        vcov_lambda = fill(0.0, n_cells, n_cells)

        in_edgecase = edgecase_rows(data_working, ccc, edgecase_cells)
        skeleton, vcov_lambda = first_stage_edgecase(data_working[in_edgecase, :], ccc, covariates_to_include,
                                                     skeleton, vcov_lambda, hc, fit, kept)
        data_working = data_working[.!in_edgecase, :]
    end

    # Regular procedure
    if !has_edgecase || !isempty(data_working)
        lambda_df = cell_lambdas!(fit, data_working, ccc, covariates_to_include, kept; warn = warn)
        sort!(lambda_df, CELL_COLUMNS)
        lambda_df.lambda_index = 1:nrow(lambda_df)
        rename!(lambda_df, :region_71X9yTx => :region, :time_71X9yTx => :time)
        select!(lambda_df, [:region, :time, :lambda, :lambda_index])
    end

    # With an edge case, put the regular procedure's lambdas into the table of all cells
    if has_edgecase
        if !isempty(data_working)
            position = Dict((skeleton.region[i], skeleton.time[i]) => i for i in 1:nrow(skeleton))
            for row in eachrow(lambda_df)
                skeleton.lambda[position[(row.region, row.time)]] = row.lambda
            end
        end
        lambda_df = skeleton
    else
        vcov_lambda = nothing
    end

    lambda_df.time = Date.(lambda_df.time)
    lambda_df.ccc .= ccc
    return lambda_df, vcov_lambda, fit
end

function cell_lambdas!(fit::CovariateFit, data, ccc, covariates_to_include, kept; warn = true)

    # lambda of every cell of `data` by the regular procedure, as a DataFrame with the cell
    # columns and `lambda`. Also records every cell's covariate slopes in `fit`. `kept` gives
    # the covariates that each slope block keeps (see kept_covariates).
    if ccc == "int"
        return cell_lambdas_int!(fit, data, covariates_to_include, kept)
    elseif ccc == "none" || isempty(covariates_to_include)
        # No covariate adjustment (ccc = "none" is used by didint_plot): lambda is the cell
        # mean of the outcome
        return combine(groupby(data, CELL_COLUMNS)) do df
            fit.slopes[(df.region_71X9yTx[1], df.time_dmG5fpM[1])] = zeros(length(covariates_to_include))
            DataFrame(lambda = [mean(Float64.(collect(df.outcome_71X9yTx)))])
        end
    else
        return cell_lambdas_fwl!(fit, data, ccc, covariates_to_include, kept; warn = warn)
    end
end

function cell_lambdas_int!(fit::CovariateFit, data, covariates_to_include, kept)

    # ccc = "int": the slopes are specific to the cell, so each cell has its own regression of
    # the outcome on an intercept and the covariates that the cell keeps, and lambda is the
    # intercept. A covariate that does not vary in the cell, or that is collinear with
    # covariates listed before it, is not kept and has slope 0 there (see kept_covariates).
    return combine(groupby(data, CELL_COLUMNS)) do df
        y = Float64.(collect(df.outcome_71X9yTx))
        gamma = zeros(length(covariates_to_include))
        cell_kept = get(kept, (df.region_71X9yTx[1], df.time_71X9yTx[1]), Int[])
        if isempty(cell_kept)
            X = ones(nrow(df), 1)
            beta = X \ y
        else
            X = hcat(ones(nrow(df)), Matrix{Float64}(df[:, covariates_to_include[cell_kept]]))
            beta = X \ y
            gamma[cell_kept] = beta[2:end]
        end
        fit.slopes[(df.region_71X9yTx[1], df.time_dmG5fpM[1])] = gamma
        DataFrame(lambda = [beta[1]])
    end
end

function cell_lambdas_fwl!(fit::CovariateFit, data, ccc, covariates_to_include, kept; warn = true)

    # ccc = "hom", "region", "time" or "add": the slopes are shared across cells. By the
    # Frisch-Waugh-Lovell theorem they can be estimated from the outcome and the covariates
    # demeaned within cells (which removes the cell dummies), and then
    #   lambda_{r,t} = ybar_{r,t} - gamma_{r,t}' xbar_{r,t}
    # with gamma_{r,t} the slopes that apply to the cell: gamma ("hom"), gamma_r ("region"),
    # gamma_t ("time") or gamma_r + gamma_t ("add"). `data` holds the demeaned outcome and
    # covariates (see with_demeaned_columns).
    demeaned_covs = demeaned_name.(covariates_to_include)
    cell_means = combine(groupby(data, CELL_COLUMNS),
                         :time_dmG5fpM => first => :date,
                         :outcome_71X9yTx => (y -> mean(y)) => :cell_mean_y,
                         [Symbol(cov) => (x -> mean(skipmissing(x))) => Symbol("cell_mean_" * cov) for cov in covariates_to_include]...)

    # Slopes of one slope block ("hom", "region", "time"), from the regression of the demeaned
    # outcome on the block's kept covariates, demeaned; there is no intercept, as both sides
    # are demeaned. The kept covariates are linearly independent, so the least-squares
    # solution is unique. A covariate that is not kept has slope 0.
    function estimate_slopes(df)
        slopes = zeros(length(covariates_to_include))
        block_kept = kept[slope_block(ccc, df.region_71X9yTx[1], df.time_71X9yTx[1])]
        if !isempty(block_kept)
            slopes[block_kept] = qr(Matrix{Float64}(df[:, demeaned_covs[block_kept]])) \ df.outcome_demeaned_71X9yTx
        end
        return slopes
    end

    # cell_slopes(region, time) gives the slope vectors that apply to a cell (two for "add")
    if ccc == "hom"
        gamma = estimate_slopes(data)
        cell_slopes = (region, time) -> (gamma,)
    elseif ccc == "region"
        gamma_by_region = Dict(df.region_71X9yTx[1] => estimate_slopes(df) for df in groupby(data, :region_71X9yTx))
        cell_slopes = (region, time) -> (gamma_by_region[region],)
    elseif ccc == "time"
        gamma_by_time = Dict(df.time_71X9yTx[1] => estimate_slopes(df) for df in groupby(data, :time_71X9yTx))
        cell_slopes = (region, time) -> (gamma_by_time[time],)
    elseif ccc == "add"
        additive = estimate_additive_slopes(data, demeaned_covs; null_space = warn)
        cell_slopes = (region, time) -> (additive.gamma_regions[:, additive.region_idx[region]],
                                        additive.gamma_times[:, additive.time_idx[time]])
        # What the data leave undetermined beyond the split of the slopes between regions and periods
        warn && additive_lambda_shifts!(fit, additive, cell_means, covariates_to_include)
    end

    lambdas = Vector{Float64}(undef, nrow(cell_means))
    for (i, row) in enumerate(eachrow(cell_means))
        xmeans = Float64[row[Symbol("cell_mean_" * cov)] for cov in covariates_to_include]
        slopes = cell_slopes(row.region_71X9yTx, row.time_71X9yTx)
        lambdas[i] = foldl((lambda, gamma) -> lambda - dot(gamma, xmeans), slopes; init = row.cell_mean_y)
        fit.slopes[(row.region_71X9yTx, row.date)] = length(slopes) == 1 ? slopes[1] : slopes[1] .+ slopes[2]
    end
    lambda_df = select(cell_means, CELL_COLUMNS)
    lambda_df.lambda = lambdas
    return lambda_df
end

function estimate_additive_slopes(demeaned, demeaned_covs; null_space = true)

    # ccc = "add": region slopes gamma_r and period slopes gamma_t are estimated jointly, from the
    # regression of the demeaned outcome on a sparse design with one block of covariate columns
    # per region followed by one per period. An observation of region r in period t has its
    # demeaned covariates in the block of r and in the block of t.
    # This design is always rank deficient: adding a constant to every region's slope of a
    # covariate and subtracting it from every period's slope leaves the slope of every cell,
    # gamma_r + gamma_t, unchanged. Every least-squares solution therefore gives the same
    # lambdas, and no covariate is dropped. The system is solved by a sparse QR decomposition
    # (SuiteSparseQR, which is what `\` uses for a rectangular sparse matrix). For a rank
    # deficient design it returns a basic solution: the coefficients of the columns that it
    # finds linearly dependent on others are set to zero. It is not the minimum-norm solution.
    # Which columns those are depends on the order in which the solver takes the columns, and
    # it picks that order for speed. This only matters when the design has more dependent
    # columns than the split between regions and periods explains. The solution is then
    # converted to the one that takes the columns from left to right (see
    # take_columns_in_order), so that the estimates do not depend on the solver's choice.
    # Returns
    #   gamma_regions, gamma_times  the slopes, as matrices with one column per region and period
    #   region_idx, time_idx        the column of each region and period
    #   null_space                 a basis of the directions in which the solution can move
    #                              without changing the fit, one per column (only computed with
    #                              `null_space = true`; additive_lambda_shifts! uses it)
    #   rank, expected_rank        the rank of the design and the rank that the split between
    #                              regions and periods alone would leave
    regions = sort(unique(demeaned.region_71X9yTx))
    times = sort(unique(demeaned.time_71X9yTx))
    region_idx = Dict(r => i for (i, r) in enumerate(regions))
    time_idx = Dict(t => i for (i, t) in enumerate(times))
    n, ncovs = nrow(demeaned), length(demeaned_covs)

    row_region = [region_idx[r] for r in demeaned.region_71X9yTx]
    row_time = [time_idx[t] for t in demeaned.time_71X9yTx]
    rows = Int[]; cols = Int[]; vals = Float64[]
    for (j, cov) in enumerate(demeaned_covs)
        x = Float64.(demeaned[!, Symbol(cov)])
        append!(rows, 1:n); append!(cols, (row_region .- 1) .* ncovs .+ j);                          append!(vals, x)
        append!(rows, 1:n); append!(cols, length(regions) * ncovs .+ (row_time .- 1) .* ncovs .+ j); append!(vals, x)
    end
    n_columns = (length(regions) + length(times)) * ncovs
    Z = dropzeros!(sparse(rows, cols, vals, n, n_columns))

    # Without any within-cell variation in the covariates there is nothing to solve for (and
    # the sparse solver rejects an empty design): every slope is zero, and every direction
    # leaves the fit unchanged
    if nnz(Z) == 0
        gamma = zeros(n_columns)
        rank_found = 0
        components = count_panel_components(demeaned.region_71X9yTx, demeaned.time_71X9yTx)
        directions = null_space ? Matrix{Float64}(I, n_columns, n_columns) : zeros(n_columns, 0)
    else
        # The columns are scaled to unit length before the decomposition, and a column counts
        # as linearly dependent on the others when less than COLLINEARITY_RTOL of it is left
        # once they are removed: the same scale-free rule as prune_covariate_columns. (The
        # default tolerance of SuiteSparseQR is relative to the largest column and much smaller,
        # so rounding error in demeaning, for example of a covariate with a large mean that is
        # collinear with another, would count as a genuine covariate and its fit to that noise
        # would change from one platform to another.) Scaling the columns changes neither the
        # fitted values nor the lambdas; the slopes and the null space are scaled back.
        # (a column of zeros, a covariate without within-cell variation in that region or
        # period, keeps scale 1)
        column_norms = [norm(view(nonzeros(Z), nzrange(Z, j))) for j in 1:n_columns]
        column_scale = [column_norm > 0 ? 1 / column_norm : 1.0 for column_norm in column_norms]
        Zqr = qr(Z * Diagonal(column_scale); tol = COLLINEARITY_RTOL)
        gamma = column_scale .* (Zqr \ Float64.(demeaned.outcome_demeaned_71X9yTx))
        rank_found = rank(Zqr)
        # The split between regions and periods costs one rank per covariate and per connected
        # component of the graph that links each region to the periods it is observed in (one
        # component, unless the panel falls apart into groups of regions observed in disjoint
        # sets of periods). Without `null_space` the components are only needed, and counted,
        # if the rank is not the one of a connected panel.
        full_rank = rank_found == ncovs * (length(regions) + length(times) - 1)
        components = null_space || !full_rank ? count_panel_components(demeaned.region_71X9yTx, demeaned.time_71X9yTx) : 1
        deficient = rank_found < ncovs * (length(regions) + length(times) - components)
        directions = null_space || deficient ? sparse_qr_null_space(Zqr, n_columns) : zeros(n_columns, 0)
        if deficient
            gamma, directions = take_columns_in_order(gamma ./ column_scale, directions)
            gamma = column_scale .* gamma
        end
        directions = column_scale .* directions
    end
    expected_rank = ncovs * (length(regions) + length(times) - components)

    return (gamma_regions = reshape(gamma[1:length(regions)*ncovs], ncovs, length(regions)),
            gamma_times = reshape(gamma[length(regions)*ncovs+1:end], ncovs, length(times)),
            region_idx = region_idx, time_idx = time_idx, null_space = directions,
            rank = rank_found, expected_rank = expected_rank)
end

function sparse_qr_null_space(Zqr, n_columns)

    # A basis of the null space of the matrix Z behind the sparse QR decomposition Zqr, one
    # vector per column of the matrix returned. With k the rank that the decomposition found,
    # Z[:, pcol] = Q R with R = [R11 R12], R11 upper triangular of size k: the columns pcol[1:k]
    # are the ones the decomposition treats as independent (it calls a column dependent when
    # its norm, after removing the earlier columns, is at most the `tol` it was given), and
    # every other column is a combination of them. For each dependent column pcol[k + j] the basis vector has a one in
    # that position and -inv(R11) R12[:, j] in the positions pcol[1:k]. This is the null space
    # that goes with the solution that `\` returns, which sets the dependent columns'
    # coefficients to zero.
    k = rank(Zqr)
    basis = zeros(n_columns, n_columns - k)
    k == n_columns && return basis
    if k > 0
        basis[Zqr.pcol[1:k], :] = -(UpperTriangular(Matrix(Zqr.R[1:k, 1:k])) \ Matrix(Zqr.R[1:k, k+1:end]))
    end
    for (j, column) in enumerate(Zqr.pcol[k+1:end])
        basis[column, j] = 1.0
    end
    return basis
end

function take_columns_in_order(gamma, null_space)

    # A least-squares solution `gamma` and a basis of the null space of its design (whose
    # columns have unit length), converted to the solution and the basis that go with taking the
    # columns of the design from left to right: a column is dependent when it is a combination
    # of the columns before it, dependent columns have a coefficient of zero, and there is one
    # basis vector per dependent column, with a one in that position and zeros in the positions
    # of the other dependent columns.
    # A column is dependent if and only if some null-space vector has its last nonzero entry
    # there. The rows of an orthonormal basis N are therefore visited from the last to the
    # first. When the vectors that are left have a nonzero entry in the row, a Householder
    # reflection concentrates it in one of them, which is the vector of that dependent column.
    n_vectors = size(null_space, 2)
    N = Matrix(qr(null_space).Q)[:, 1:n_vectors]
    dependent = zeros(Int, n_vectors)
    left = n_vectors
    for column in size(N, 1):-1:1
        left == 0 && break
        reflector = N[column, 1:left]
        entry = norm(reflector)
        entry > COLLINEARITY_RTOL || continue
        reflector[left] += reflector[left] < 0 ? -entry : entry
        reflector ./= norm(reflector)
        N[:, 1:left] .-= 2 .* (N[:, 1:left] * reflector) .* reflector'
        N[column, 1:left-1] .= 0
        dependent[left] = column
        left -= 1
    end
    basis = N / UpperTriangular(N[dependent, :])
    basis[dependent, :] = Matrix{Float64}(I, n_vectors, n_vectors)
    solution = gamma .- basis * gamma[dependent]
    solution[dependent] .= 0
    return solution, basis
end

function additive_lambda_shifts!(fit::CovariateFit, additive, cell_means, covariates_to_include)

    # ccc = "add": find the directions in which the least-squares solution is undetermined and
    # that change the lambdas, and record them in `fit`.
    # Moving the solution along a null-space direction d changes the slopes of cell (r,t) by
    # d_r + d_t and its lambda by -(d_r + d_t)' xbar_{r,t}. For the split between regions and
    # periods d_r + d_t = 0 in every cell, so the lambdas do not change: that direction is
    # harmless and is skipped. Any other direction changes some lambdas; whether it changes
    # an ATT is checked once the ATT(r,t)'s are known (warn_additive_identification).
    # A lambda counts as changed when the change exceeds IDENTIFICATION_RTOL times
    # sum_i w_i scale_i, with w_i the largest entry of d for covariate i and scale_i the root
    # mean square of covariate i over the data. The covariates recorded as involved are those
    # whose own term of the change, (d_r + d_t)_i xbar_i, exceeds the same threshold in some cell.
    n_regions, p = length(additive.region_idx), length(covariates_to_include)
    # Covariate means of every cell (one column per cell), and each cell's region and period
    xbar = permutedims(Matrix{Float64}(cell_means[:, [Symbol("cell_mean_" * cov) for cov in covariates_to_include]]))
    region_of_cell = [additive.region_idx[r] for r in cell_means.region_71X9yTx]
    time_of_cell = [additive.time_idx[t] for t in cell_means.time_71X9yTx]
    for direction in eachcol(additive.null_space)
        d_regions = reshape(direction[1:n_regions*p], p, n_regions)
        d_times = reshape(direction[n_regions*p+1:end], p, :)
        weight = vec(max.(maximum(abs, d_regions, dims = 2), maximum(abs, d_times, dims = 2)))

        # Each covariate's term of the change in every cell's lambda, and the changes themselves
        terms = (d_regions[:, region_of_cell] .+ d_times[:, time_of_cell]) .* xbar
        shifts = -vec(sum(terms, dims = 1))
        threshold = IDENTIFICATION_RTOL * dot(weight, fit.covariate_scale)
        if maximum(abs, shifts) > threshold
            involved = covariates_to_include[vec(maximum(abs, terms, dims = 2)) .> threshold]
            shift = Dict(zip(zip(cell_means.region_71X9yTx, cell_means.date), shifts))
            push!(fit.lambda_shifts, (shift = shift, covariates = String.(involved)))
        end
    end
    if !isempty(fit.lambda_shifts)
        append!(fit.additive_rank, [additive.rank, additive.expected_rank])
    end
    return nothing
end

function count_panel_components(regions, times)

    # Number of connected components of the graph whose nodes are the regions and the periods,
    # with a link between a region and every period it is observed in (union-find)
    parent = Dict{Any, Any}()
    function root(node)
        while parent[node] != node
            node = parent[node]
        end
        return node
    end
    for (region, time) in unique(zip(regions, times))
        a = root(get!(parent, (:region, region), (:region, region)))
        b = root(get!(parent, (:time, time), (:time, time)))
        parent[a] = b
    end
    return count(node -> root(node) == node, collect(keys(parent)))
end

# Relative tolerance of the collinearity rule in prune_covariate_columns: a covariate is
# dropped when less than this share of it (in norm) is left after removing what the
# covariates before it explain. 1e-7 is also the tolerance of R's lm().
const COLLINEARITY_RTOL = 1e-7

# Name of the column that holds a covariate demeaned within cells (the suffix keeps it from
# clashing with a column of the user's data)
demeaned_name(covariate) = covariate * "_demeaned_71X9yTx"

function with_demeaned_columns(data, covariates)

    # `data` with two kinds of added columns: the outcome demeaned within cells (outcome_demeaned_71X9yTx)
    # and every covariate demeaned within cells (named by demeaned_name). The existing columns
    # are shared with `data`, not copied.
    # A covariate that does not vary within a cell (for example one measured at the region-period
    # level) is absorbed by the cell dummies. Its demeaned values are set to exactly zero:
    # subtracting the mean of identical values can leave rounding noise of about 1e-17, and a
    # regression on a column of pure rounding noise returns an arbitrary slope.
    cell_rows = [parentindices(cell)[1] for cell in groupby(data, CELL_COLUMNS)]
    function demean(x, exact_zero)
        demeaned = zeros(length(x))
        for rows in cell_rows
            values = view(x, rows)
            exact_zero && allequal(values) && continue
            demeaned[rows] .= values .- mean(values)
        end
        return demeaned
    end
    demeaned_data = copy(data, copycols = false)
    demeaned_data.outcome_demeaned_71X9yTx = demean(data.outcome_71X9yTx, false)
    for cov in covariates
        demeaned_data[!, demeaned_name(cov)] = demean(data[!, cov], true)
    end
    return demeaned_data
end

# The slope block of a cell: the observations that share one set of covariate slopes are all
# the data ("hom"), a region ("region"), a period ("time") or a cell ("int")
function slope_block(ccc, region, time)
    return ccc == "hom" ? ("", "") : ccc == "region" ? (region, "") : ccc == "time" ? ("", time) : (region, time)
end

function kept_covariates(data, ccc, covariates; warn = true)

    # The covariates that each slope block keeps under ccc = "hom", "region", "time" and "int",
    # as positions in `covariates`, keyed by slope_block. `data` holds the covariates demeaned
    # within cells (see with_demeaned_columns).
    # When the demeaned covariates of a block are linearly dependent, its slopes, and with them
    # the lambdas, are not determined by the data. The ATTs would only be unaffected if the
    # lambdas could change by amounts that are additive in region and period, which cancel in
    # the long differences; collinear covariates do not have that form in general. Redundant
    # covariates are therefore dropped, by the rule of prune_covariate_columns, and have slope
    # 0 in that block.
    # Under "hom", "region" and "time" a warning names every covariate that was dropped although
    # it varies within cells.
    # Under "int" the block is a cell and demeaning within the cell is centering at the cell
    # means, as needed for a regression with an intercept: covariates can be collinear with the
    # intercept without being collinear with each other (the dummies of a factor whose
    # reference category does not occur in the cell add up to one). No warning is given here:
    # whether a dropped covariate affects an ATT(r,t) depends on where the cell's slopes are
    # evaluated, which is checked once the ATT(r,t)'s are known (warn_dropped_covariates_int).
    # For that check the second value returned holds, for every cell that drops covariates,
    # a basis of the directions in which its slopes are undetermined (see null_space_basis).
    # ccc = "add" keeps every covariate (see estimate_additive_slopes).
    kept = Dict{Tuple{String, String}, Vector{Int}}()
    null_space = Dict{Tuple{String, String}, Matrix{Float64}}()
    ccc in ("hom", "region", "time", "int") || return kept, null_space

    X = Matrix{Float64}(data[:, demeaned_name.(covariates)])
    block_columns = ccc == "region" ? [:region_71X9yTx] : ccc == "time" ? [:time_71X9yTx] : CELL_COLUMNS
    blocks = ccc == "hom" ? [collect(1:nrow(data))] : [parentindices(block)[1] for block in groupby(data, block_columns)]
    collinear_blocks = [Tuple{String, String}[] for _ in covariates]
    for rows in blocks
        block = slope_block(ccc, data.region_71X9yTx[rows[1]], data.time_71X9yTx[rows[1]])
        kept[block], collinear = prune_covariate_columns(view(X, rows, :))
        for j in collinear
            push!(collinear_blocks[j], block)
        end
        if ccc == "int" && length(kept[block]) < length(covariates)
            null_space[block] = null_space_basis(view(X, rows, :), kept[block])
        end
    end
    warn && ccc != "int" && warn_collinear_covariates(covariates, collinear_blocks, ccc)
    return kept, null_space
end

function prune_covariate_columns(X)

    # Which columns of X (the covariates of one slope block, demeaned within cells) to keep,
    # going through them in order, which is the order in which the user listed the covariates
    # (with the dummies of a factor in its place). A column is kept if it is not, up to the
    # relative tolerance COLLINEARITY_RTOL, a linear combination of the columns kept before it:
    # the norm of what is left of it after projecting on those columns must exceed the
    # tolerance times its own norm. This is a Gram-Schmidt orthogonalization without column
    # pivoting, so the decision does not depend on the units of the covariates, only on their
    # order. (Each column is orthogonalized twice, which keeps the result accurate to rounding
    # error when columns are nearly dependent.)
    # Returns the kept columns and the columns dropped as collinear. A column of zeros (a
    # covariate without any within-cell variation in the block, which the cell dummies absorb)
    # is in neither.
    kept = Int[]
    collinear = Int[]
    basis = Vector{Float64}[]
    for j in axes(X, 2)
        column = X[:, j]
        column_norm = norm(column)
        column_norm == 0 && continue
        for _ in 1:2, q in basis
            column .-= dot(q, column) .* q
        end
        remainder = norm(column)
        if remainder > COLLINEARITY_RTOL * column_norm
            push!(kept, j)
            push!(basis, column ./ remainder)
        else
            push!(collinear, j)
        end
    end
    return kept, collinear
end

function null_space_basis(X, kept)

    # A basis of the null space of X (the covariates of one cell, centered at the cell means),
    # consistent with the columns that prune_covariate_columns keeps: one basis vector per
    # dropped column j, as the columns of the matrix returned. If column j is zero (the
    # covariate does not vary in the cell), the vector is the unit vector e_j. Otherwise
    # column j is a linear combination of the kept columns before it, x_j = sum_i c_i x_i, and
    # the vector is e_j - sum_i c_i e_i. Adding any multiple of a basis vector to the cell's
    # slopes leaves its fitted values on its own data unchanged.
    p = size(X, 2)
    dropped = setdiff(1:p, kept)
    basis = zeros(p, length(dropped))
    for (column, j) in enumerate(dropped)
        basis[j, column] = 1.0
        kept_before = filter(<(j), kept)
        if !isempty(kept_before) && !iszero(view(X, :, j))
            basis[kept_before, column] = -(qr(X[:, kept_before]) \ X[:, j])
        end
    end
    return basis
end

function warn_collinear_covariates(covariates, collinear_blocks, ccc)

    # One warning that names every covariate dropped as collinear and where it was dropped
    # (ccc = "hom", "region" and "time")
    any(!isempty, collinear_blocks) || return nothing
    where_label(block) = ccc == "region" ? "region $(block[1])" : "period $(block[2])"
    descriptions = String[]
    for (cov, blocks) in zip(covariates, collinear_blocks)
        isempty(blocks) && continue
        if ccc == "hom"
            push!(descriptions, cov)
        else
            shown = join(where_label.(first(blocks, 3)), ", ")
            more = length(blocks) > 3 ? " and $(length(blocks) - 3) more" : ""
            push!(descriptions, "$cov ($shown$more)")
        end
    end
    @warn "Under ccc = \"$ccc\", collinear covariates were dropped" *
          (ccc == "hom" ? "" : " where their slopes are estimated") * ": " * join(descriptions, "; ") *
          ". Which of the collinear covariates is dropped depends on the order in which they are entered in " *
          "'covariates', and the estimates can depend on that choice."
    return nothing
end


###########################################################################################
# Section 4: The first stage with covariances, for edge-case standard errors              #
#                                                                                         #
# An ATT(r,t) with a single control c is a combination of the lambdas of four cells,      #
# (r, g1), (r, t), (c, g1) and (c, t), and its edge-case standard error needs their       #
# covariances. Those come from regressions of the outcome on cell dummies and the         #
# covariates, in blocks that follow the ccc: one regression per cell ("int"), per region   #
# ("region"), per period ("time") or a single one ("hom").                                 #
###########################################################################################

function find_edgecase_cells(data_working, treated_regions, treatment_times, time_to_index, match_to_these_dates, use_pre_controls)

    # The cells (region, period) behind every ATT(r,t) that has exactly one valid control,
    # whatever the agg: for treated region r, period t and control c, the cells (r, g1), (r, t),
    # (c, g1) and (c, t). Returns nothing if there is no such ATT(r,t).
    observed = Set(zip(data_working.region_71X9yTx, data_working.time_dmG5fpM))
    regions = unique(data_working.region_71X9yTx)
    treated_time_map = Dict(region => treatment_times[i] for (i, region) in enumerate(treated_regions))
    out_regions = eltype(regions)[]
    out_times  = eltype(match_to_these_dates)[]
    for (i, trt_region) in enumerate(treated_regions)
        g = treatment_times[i]
        g1 = match_to_these_dates[time_to_index[g] - 1]
        for t in match_to_these_dates[match_to_these_dates .>= g]
            ((trt_region, t) in observed && (trt_region, g1) in observed) || continue

            # Valid controls: never-treated regions and, with use_pre_controls, regions not yet
            # treated at t, observed in both t and g1
            valid_controls = eltype(regions)[]
            for cs in regions
                cs_time = get(treated_time_map, cs, nothing)
                is_control = isnothing(cs_time) || (use_pre_controls && t < cs_time)
                if is_control && ((cs, t) in observed) && ((cs, g1) in observed)
                    push!(valid_controls, cs)
                end
            end
            if length(valid_controls) == 1
                cs = valid_controls[1]
                push!(out_regions, trt_region, trt_region, cs, cs)
                push!(out_times,  g1,        t,         g1, t)
            end
        end
    end
    return isempty(out_regions) ? nothing : unique(DataFrame(region = out_regions, time = out_times))
end

function find_edgecase_cells_common(data_working, treated_regions)

    # Under common adoption the ATT comes from one regression on region and period effects,
    # which has residuals to build a standard error from unless it has as many coefficients
    # as cells: one treated region, one control region, one period before treatment and one
    # after (see two_by_two_se). With policies there is one regression per policy, each on the
    # policy's treated regions and the controls. So the edge case can only arise when the data
    # have two periods and a single control region; every cell is then returned. Otherwise
    # returns nothing.
    regions = unique(data_working.region_71X9yTx)
    two_periods = length(unique(data_working.time_dmG5fpM)) == 2
    one_control = length(setdiff(regions, treated_regions)) == 1
    (two_periods && one_control) || return nothing
    return unique(DataFrame(region = data_working.region_71X9yTx, time = data_working.time_dmG5fpM))
end

function edgecase_rows(data_working, ccc, edgecase_cells)

    # Observations that go through first_stage_edgecase: those of the edge-case cells, and of
    # every cell that shares slopes with one of them (all cells under "hom", the cells of the
    # same region under "region", of the same period under "time")
    if ccc == "hom"
        return trues(nrow(data_working))
    elseif ccc == "region"
        return in.(data_working.region_71X9yTx, Ref(unique(edgecase_cells.region)))
    elseif ccc == "time"
        return in.(data_working.time_dmG5fpM, Ref(unique(edgecase_cells.time)))
    elseif ccc == "int"
        cells = Set(zip(edgecase_cells.region, edgecase_cells.time))
        return [cell in cells for cell in zip(data_working.region_71X9yTx, data_working.time_dmG5fpM)]
    end
end

function first_stage_edgecase(data_working, ccc, covariates_to_include, lambda_df, vcov_lambda, hc, fit::CovariateFit, kept)

    # Lambdas of the cells in `data_working` with their HC covariance matrix, from regressions
    # of the outcome on cell dummies and the covariates. Fills the rows of `lambda_df` and the
    # blocks of `vcov_lambda` that belong to those cells, and records the cells' slopes in `fit`.
    # Cells in different blocks are estimated separately, so their covariances stay zero.
    # The blocks are the slope blocks of the ccc, and each regression includes the covariates
    # that its block keeps (`kept`, see kept_covariates): the same covariates as the regular
    # procedure, so both give the same lambdas (the Frisch-Waugh-Lovell theorem).
    n_lambda = nrow(lambda_df)

    # Position of each cell in lambda_df and vcov_lambda (lambda_df.time is still a string here,
    # as is data_working.time_71X9yTx)
    cell_id_map = Dict((lambda_df.region[i], lambda_df.time[i]) =>
                       lambda_df.lambda_index[i] for i in 1:n_lambda)

    # Regression of one block. Returns the covariance matrix of its lambdas, their positions
    # and their values.
    function block_regression(sub_df; int = false)
        n_sub = nrow(sub_df)

        cells_seen = sort(unique([(sub_df.region_71X9yTx[i], sub_df.time_71X9yTx[i])
                                  for i in 1:n_sub]))
        local_idx  = Dict(c => i for (i, c) in enumerate(cells_seen))
        n_cells    = length(cells_seen)
        global_idx = [cell_id_map[c] for c in cells_seen]

        # Cell dummies
        D_block = zeros(n_sub, n_cells)
        for i in 1:n_sub
            ci = local_idx[(sub_df.region_71X9yTx[i], sub_df.time_71X9yTx[i])]
            D_block[i, ci] = 1.0
        end

        # Covariates in the regression: the ones that the block keeps. The others either do not
        # vary within any cell of the block (the cell dummies absorb them) or are collinear
        # with covariates listed before them.
        kept_positions = get(kept, slope_block(ccc, sub_df.region_71X9yTx[1], sub_df.time_71X9yTx[1]), Int[])
        Z = isempty(kept_positions) ? D_block :
            hcat(D_block, Matrix{Float64}(sub_df[:, covariates_to_include[kept_positions]]))

        y     = Float64.(sub_df.outcome_71X9yTx)
        β = Z \ y
        # Without residual degrees of freedom the covariance matrix (and so the edge-case SE)
        # cannot be computed. The design has full column rank, as the kept covariates are
        # linearly independent after removing the cell dummies; the rank is still checked, as
        # a guard against inverting a singular matrix.
        estimable = (size(Z, 1) > size(Z, 2)) && (rank(Z) == size(Z, 2))
        if estimable
            resid = y .- Z * β
            # A cell in which neither the outcome nor the covariates vary (such as a cell with
            # one observation) is fitted exactly by its dummy, and so is every cell if the outcome
            # varies within none of them. Such residuals are set to exactly zero: rounding
            # leaves about 1e-16, which edge_case_se would take for a variance.
            in_cells = [findall(!iszero, view(D_block, :, j)) for j in 1:n_cells]
            constant = [allequal(view(y, in_cell)) for in_cell in in_cells]
            for (j, in_cell) in enumerate(in_cells)
                if all(constant) || (constant[j] && all(allequal(view(Z, in_cell, l)) for l in n_cells+1:size(Z, 2)))
                    resid[in_cell] .= 0
                end
            end
            V     = compute_hc_covariance(Z, resid, hc)
        else
            V = fill(NaN, n_cells, n_cells)
        end

        # Record the slopes of every cell in the block: common to the block for "hom", "region"
        # and "time", the cell's own for "int"
        gamma = zeros(length(covariates_to_include))
        gamma[kept_positions] = β[n_cells+1:end]
        for cell in cells_seen
            fit.slopes[(cell[1], Date(cell[2]))] = gamma
        end

        # Under "int" with covariates the block is one cell. Keep the HC covariance of its
        # (lambda, gamma), with zero rows and columns for dropped covariates:
        # edge_case_se_integrated needs it.
        if int && !isempty(covariates_to_include)
            n_coef = 1 + length(covariates_to_include)
            positions = vcat(1, 1 .+ kept_positions)
            cell_vcov = estimable ? zeros(n_coef, n_coef) : fill(NaN, n_coef, n_coef)
            if estimable
                cell_vcov[positions, positions] = V
            end
            cell_key = (cells_seen[1][1], Date(cells_seen[1][2]))
            fit.cell_vcov[cell_key] = cell_vcov
        end
        return V[1:n_cells, 1:n_cells], global_idx, β[1:n_cells]
    end

    # Write a block's lambdas and their covariance matrix into lambda_df and vcov_lambda
    function place_block!(V_block, idx, lambda_vals)
        for j in 1:length(idx), i in 1:length(idx)
            vcov_lambda[idx[i], idx[j]] = V_block[i, j]
        end
        for i in 1:length(idx)
            lambda_df.lambda[idx[i]] = lambda_vals[i]
        end
    end

    if ccc == "int"
        for grp in groupby(data_working, CELL_COLUMNS)
            place_block!(block_regression(grp, int = true)...)
        end

    elseif ccc == "region"
        for grp in groupby(data_working, :region_71X9yTx)
            place_block!(block_regression(grp)...)
        end

    elseif ccc == "time"
        for grp in groupby(data_working, :time_71X9yTx)
            place_block!(block_regression(grp)...)
        end

    elseif ccc == "hom"
        place_block!(block_regression(data_working)...)

    end

    return lambda_df, vcov_lambda
end
