###########################################################################################
# common_adoption.jl: the second stage under common adoption                              #
#                                                                                         #
#   Section 1: The region-period cells                                                    #
#   Section 2: The regression on region effects, period effects and the treatment         #
#   Section 3: Second-stage outcomes and the ATT of an assignment                         #
#   Section 4: The estimates and their HC standard errors                                 #
#   Section 5: Jackknife                                                                  #
#   Section 6: Randomization inference                                                    #
#   Section 7: Warnings about what the first stage leaves undetermined                    #
#   Section 8: The whole second stage, as didint() calls it                               #
#                                                                                         #
# When every treated region is first treated in the same period g, the ATT is the         #
# coefficient beta of one regression of the first-stage estimates on region effects,      #
# period effects and the treatment indicator D_{j,t} = 1(j is treated, t >= g):           #
#   v_{j,t} = alpha_j + theta_t + beta D_{j,t} + u_{j,t}                                  #
# (Karim, Webb, Austin & Strumpf 2026, Section 5.1, eq. 42), weighted by the cells'       #
# numbers of observations (their eq. 41) unless weighting = "none". The outcome v_{j,t}   #
# is lambda_{j,t} for every ccc except "int" with covariates, where it is the cell's      #
# fitted outcome at covariate means of the treated regions (see second_stage_outcomes).   #
# The first stage is the same as under staggered adoption.                                #
#                                                                                         #
# Papers referred to in the comments:                                                     #
#   Karim, Webb, Austin & Strumpf (2026), "Difference-in-Differences with Unpoolable      #
#       Data" (the UN-DID paper)                                                          #
#   Karim & Webb (2025), "Good Controls Gone Bad: Difference-in-Differences with          #
#       Covariates" (the DID-INT paper)                                                   #
###########################################################################################


###########################################################################################
# Section 1: The region-period cells                                                      #
###########################################################################################

# First-stage estimates of every cell as (region x period) matrices: rows follow `regions`,
# columns `periods` (the periods that have data, in order). Entries of cells without data
# are zero and flagged in `observed`. `slopes` and `xbar` hold the covariate slopes
# gamma_{j,t} and covariate means xbar_{j,t}; their third dimension is empty unless the
# outcomes are integrated (ccc = "int" with covariates).
struct CommonAdoptionCells
    regions::Vector{String}
    periods::Vector{Date}
    post::BitVector                 # the period is the treatment period or later
    observed::BitMatrix
    lambda::Matrix{Float64}
    n::Matrix{Float64}              # observations n_{j,t}
    lambda_index::Matrix{Int}       # position of the lambda in the covariance matrix of the lambdas
    slopes::Array{Float64, 3}
    xbar::Array{Float64, 3}
end

function common_adoption_cells(lambda_df::DataFrame, data_copy, treatment_time::Date;
                               integration::Union{CovariateFit, Nothing} = nothing)

    # Arrange the lambdas of lambda_df, the cells' numbers of observations and, with
    # `integration`, their slopes and covariate means into the matrices of CommonAdoptionCells
    regions = String.(unique(lambda_df.region))
    periods = sort(unique(lambda_df.time))
    region_row = Dict(r => i for (i, r) in enumerate(regions))
    period_column = Dict(t => i for (i, t) in enumerate(periods))
    R, T = length(regions), length(periods)
    p = isnothing(integration) ? 0 : length(integration.covariates)

    observed = falses(R, T)
    lambda = zeros(R, T); n = zeros(R, T); lambda_index = zeros(Int, R, T)
    slopes = zeros(R, T, p); xbar = zeros(R, T, p)
    for row in eachrow(lambda_df)
        j, t = region_row[row.region], period_column[row.time]
        observed[j, t] = true
        lambda[j, t] = row.lambda
        lambda_index[j, t] = row.lambda_index
        if p > 0
            slopes[j, t, :] = integration.slopes[(row.region, row.time)]
            xbar[j, t, :] = integration.xbar[(row.region, row.time)]
        end
    end
    for cell in groupby(data_copy, [:region_71X9yTx, :time_dmG5fpM])
        n[region_row[cell.region_71X9yTx[1]], period_column[cell.time_dmG5fpM[1]]] = nrow(cell)
    end
    return CommonAdoptionCells(regions, periods, periods .>= treatment_time, observed, lambda, n, lambda_index, slopes, xbar)
end

function second_stage_weights(cells::CommonAdoptionCells, included::AbstractVector{Bool}, weighted::Bool)

    # Weight of every cell in the second-stage regression of the regions `included`: its
    # number of observations n_{j,t} (Karim, Webb, Austin & Strumpf 2026, eq. 41; the common
    # denominator of those weights does not affect the estimate), or 1 if not `weighted`.
    # Cells without data and cells of other regions have weight zero.
    return (weighted ? cells.n : Float64.(cells.observed)) .* included
end

# D_{j,t}: 1 in the cells of the `treated` regions from the treatment period on
treatment_indicator(cells::CommonAdoptionCells, treated::AbstractVector{Bool}) = Float64.(treated .* cells.post')


###########################################################################################
# Section 2: The regression on region effects, period effects and the treatment           #
#                                                                                         #
# The regression has one observation per cell and one dummy per region and per period,    #
# so it is never formed as a matrix. By the Frisch-Waugh-Lovell theorem                   #
#   beta = sum_{j,t} w_{j,t} Dres_{j,t} v_{j,t} / sum_{j,t} w_{j,t} Dres_{j,t} D_{j,t},   #
# where Dres is what is left of D after the weighted projection on the region and period  #
# effects. That projection solves the normal equations                                    #
#   a_j alpha_j + sum_t w_{j,t} theta_t = sum_t w_{j,t} y_{j,t}      (one per region)     #
#   sum_j w_{j,t} alpha_j + c_t theta_t = sum_j w_{j,t} y_{j,t}      (one per period)     #
# with a_j and c_t the sums of the weights of a region and of a period. Eliminating the   #
# alphas leaves a system in the thetas alone, H theta = b with                            #
# H = diag(c) - W' diag(1/a) W, of the size of the number of periods.                     #
###########################################################################################

# The weighted projection on region and period effects for the cell weights W (regions x
# periods, zero for cells that are not used). H is singular: within every group of regions
# and periods that are linked through cells, the period effects are only determined up to a
# constant. One period of every group has its effect set to zero (as does a period without
# cells) and the system is solved for the others (`free`), which loses nothing: every
# solution gives the same fitted values. `n_effects` is the number of independent region
# and period effects: regions + periods - groups.
struct TwoWayProjection
    W::Matrix{Float64}
    inverse_region_weight::Vector{Float64}     # 1 / a_j, 0 for a region without cells
    free::Vector{Int}
    H::Union{LU{Float64, Matrix{Float64}, Vector{Int}}, Nothing}     # factorization of H over the free periods
    n_effects::Int
end

function two_way_projection(W::AbstractMatrix{Float64})
    R, T = size(W)
    region_weight = vec(sum(W, dims = 2))
    period_weight = vec(sum(W, dims = 1))
    inverse_region_weight = [weight > 0 ? 1 / weight : 0.0 for weight in region_weight]

    # Groups of linked regions and periods (union-find over the nodes 1..R for the regions and
    # R+1..R+T for the periods, with a link for every cell that has weight)
    parent = collect(1:(R + T))
    function root(node)
        while parent[node] != node
            node = parent[node]
        end
        return node
    end
    for t in 1:T, j in 1:R
        W[j, t] > 0 && (parent[root(j)] = root(R + t))
    end

    # The first period of every group is its reference period; the others are free
    period_groups = [root(R + t) for t in 1:T]
    free = [t for t in 1:T if period_weight[t] > 0 && findfirst(==(period_groups[t]), period_groups) != t]
    n_groups = length(unique(period_groups[period_weight .> 0]))
    n_effects = count(>(0), region_weight) + count(>(0), period_weight) - n_groups

    H = Diagonal(period_weight) - W' * (inverse_region_weight .* W)
    factorization = isempty(free) ? nothing : lu(H[free, free]; check = false)
    return TwoWayProjection(Matrix{Float64}(W), inverse_region_weight, free, factorization, n_effects)
end

function fixed_effects_fit(projection::TwoWayProjection, Y::AbstractMatrix{Float64})

    # Fitted values alpha_j + theta_t of the weighted regression of Y (regions x periods) on
    # region and period effects. Y must be finite in every cell, used or not.
    W = projection.W
    region_sums = vec(sum(W .* Y, dims = 2))
    period_sums = vec(sum(W .* Y, dims = 1))
    theta = zeros(size(W, 2))
    if !isempty(projection.free)
        b = period_sums .- W' * (projection.inverse_region_weight .* region_sums)
        theta[projection.free] = projection.H \ b[projection.free]
    end
    alpha = projection.inverse_region_weight .* (region_sums .- W * theta)
    return alpha .+ theta'
end

# The treatment effect is identified when the region and period effects do not explain the
# treatment indicator: sum w Dres D must exceed this share of sum w D. Where the effects
# explain D exactly (no control region, no pre-treatment cell of the treated regions, ...) the
# ratio is rounding error, at most 1e-15 in the cases tried; where they do not, it was at
# least 1e-7 even when the cell weights differ by a factor of 1e6.
const TREATMENT_IDENTIFICATION_RTOL = 1e-11

function treatment_residual(projection::TwoWayProjection, D::AbstractMatrix{Float64})

    # Dres, what is left of the treatment indicator after the projection on region and period
    # effects, and sum w Dres D = sum w Dres^2, the denominator of beta. The denominator is NaN
    # when the treatment effect is not identified.
    Dres = D .- fixed_effects_fit(projection, D)
    denominator = sum(projection.W .* Dres .* D)
    identified = denominator > TREATMENT_IDENTIFICATION_RTOL * sum(projection.W .* D)
    return Dres, identified ? denominator : NaN
end

function second_stage_coefficient(projection::TwoWayProjection, Y::AbstractMatrix{Float64}, D::AbstractMatrix{Float64})

    # beta of the weighted regression of Y on region effects, period effects and D (Karim,
    # Webb, Austin & Strumpf 2026, eq. 42); NaN if it is not identified
    Dres, denominator = treatment_residual(projection, D)
    return sum(projection.W .* Dres .* Y) / denominator
end

function second_stage_regression(projection::TwoWayProjection, Y::AbstractMatrix{Float64}, D::AbstractMatrix{Float64},
                                 hc::AbstractString)

    # beta of the same regression with its HC standard error and its two-sided p-value from a
    # t distribution with n - k degrees of freedom: n cells and k = `n_effects` + 1
    # coefficients. The standard error and p-value are missing without residual degrees of
    # freedom, and all three when beta is not identified.
    # The variance is the element of the sandwich (X'X)^-1 X' Omega X (X'X)^-1 that belongs to
    # beta, with the rows of the regression scaled by the square roots of their weights. After
    # partialling out the region and period effects it is
    #   sum_i d_i^2 omega_i / (sum_i d_i^2)^2,   d_i = sqrt(w_i) Dres_i,
    # where omega_i is the squared scaled residual e_i^2 = w_i (Yres_i - beta Dres_i)^2 with the
    # adjustment of the chosen estimator (see compute_hc_covariance). HC2-HC4 use the
    # leverages, which are those of the region and period effects plus d_i^2 / sum d^2.
    failed = (att = missing, se = missing, pval = missing)
    W = projection.W
    Dres, denominator = treatment_residual(projection, D)
    isfinite(denominator) || return failed
    Yres = Y .- fixed_effects_fit(projection, Y)
    beta = sum(W .* Dres .* Yres) / denominator
    isfinite(beta) || return failed

    used = findall(>(0), W)
    n, k = length(used), projection.n_effects + 1
    n > k || return (att = beta, se = missing, pval = missing)

    w = W[used]
    d2 = w .* Dres[used] .^ 2
    e2 = w .* (Yres[used] .- beta .* Dres[used]) .^ 2
    if hc == "hc0"
        omega = e2
    elseif hc == "hc1"
        omega = (n / (n - k)) .* e2
    else
        h = fixed_effects_leverage(projection)[used] .+ d2 ./ denominator
        if hc == "hc2"
            omega = e2 ./ (1 .- h)
        elseif hc == "hc3"
            omega = e2 ./ ((1 .- h) .^ 2)
        else
            delta = min.(4, h ./ mean(h))
            omega = e2 ./ (max.(1 .- h, 0.0) .^ delta)
        end
        # A cell with leverage 1 leaves HC2-HC4 undefined (see compute_hc_covariance)
        omega[h .> 1 - 1e-10] .= NaN
    end
    se = sqrt(sum(d2 .* omega)) / denominator
    pval = 2 * (1 - cdf(TDist(n - k), abs(beta / se)))
    return (att = beta, se = se, pval = pval)
end

function fixed_effects_leverage(projection::TwoWayProjection)

    # Leverage of every cell in the weighted regression on region and period effects alone:
    # w_{j,t} z' (Z'WZ)^- z for the cell's row z of dummies. With G the inverse of H over the
    # free periods (zero elsewhere), the blocks of the inverse of the normal equations give
    #   z' (Z'WZ)^- z = 1/a_j + (W G W')_{jj} / a_j^2 - 2 (W G)_{j,t} / a_j + G_{t,t}.
    W = projection.W
    T = size(W, 2)
    G = zeros(T, T)
    if !isempty(projection.free)
        G[projection.free, projection.free] = inv(projection.H)
    end
    WG = W * G
    ainv = projection.inverse_region_weight
    return W .* (ainv .+ ainv .^ 2 .* vec(sum(WG .* W, dims = 2)) .- 2 .* ainv .* WG .+ diag(G)')
end


###########################################################################################
# Section 3: Second-stage outcomes and the ATT of an assignment                           #
###########################################################################################

function treated_covariate_means(cells::CommonAdoptionCells, treated::AbstractVector{Bool}, weighted::Bool)

    # Averages of the covariate means xbar_{r,t} of the treated regions' post-treatment cells,
    # weighted by the cells' observations if `weighted` and equally otherwise:
    #   own[r, :]        over the post-treatment periods of treated region r
    #   by_period[t, :]  over the treated regions, in post-treatment period t
    #   pooled           over all of those cells
    # A treated region without a post-treatment cell, and a period without a treated cell, get
    # the pooled means.
    R, T = size(cells.lambda)
    p = size(cells.xbar, 3)
    weight = weighted ? cells.n : Float64.(cells.observed)
    own = zeros(R, p); by_period = zeros(T, p); pooled = zeros(p)
    own_weight = zeros(R); period_weight = zeros(T)
    for t in findall(cells.post), r in findall(treated)
        cells.observed[r, t] || continue
        x = view(cells.xbar, r, t, :)
        own[r, :] .+= weight[r, t] .* x
        by_period[t, :] .+= weight[r, t] .* x
        pooled .+= weight[r, t] .* x
        own_weight[r] += weight[r, t]
        period_weight[t] += weight[r, t]
    end
    pooled ./= sum(own_weight)
    for r in 1:R
        own[r, :] = own_weight[r] > 0 ? own[r, :] ./ own_weight[r] : pooled
    end
    for t in 1:T
        by_period[t, :] = period_weight[t] > 0 ? by_period[t, :] ./ period_weight[t] : pooled
    end
    return (own = own, by_period = by_period, pooled = pooled)
end

function evaluation_point(cells::CommonAdoptionCells, means, j::Int, t::Int, treated::Bool)

    # Covariate values at which cell (j, t) is evaluated (see second_stage_outcomes)
    if treated
        return cells.post[t] ? view(cells.xbar, j, t, :) : view(means.own, j, :)
    end
    return cells.post[t] ? view(means.by_period, t, :) : means.pooled
end

function second_stage_outcomes(cells::CommonAdoptionCells, treated::AbstractVector{Bool}, included::AbstractVector{Bool},
                               weighted::Bool)

    # The outcome v_{j,t} of every cell in the second-stage regression. Without integration it
    # is lambda_{j,t}: for every ccc but "int" the covariate term gamma_{j,t}' x at any common x
    # is a region effect plus a period effect, which the regression absorbs.
    # Under ccc = "int" with covariates it is the cell's fitted outcome
    #   mu_{j,t}(x) = lambda_{j,t} + gamma_{j,t}' x
    # at covariate means of the treated regions after treatment, so that every comparison is
    # made for the population of the treated regions (Karim & Webb 2025, eqs. 46-47):
    #   treated region r, t >= g:   x = xbar_{r,t}, which gives the cell's mean outcome
    #   treated region r, t <  g:   x = the average of xbar_{r,t'} over r's periods t' >= g
    #   control region,   t >= g:   x = the average of xbar_{r,t} over the treated regions r
    #   control region,   t <  g:   x = the average of xbar_{r,t'} over all treated cells
    # Each cell gets the average of the covariate means it is compared at. As mu is linear in
    # x, without weights and with every region observed in every period beta is then exactly
    # the mean over treated regions r and periods t >= g of the integrated ATT(r,t) that takes
    # the average of the pre-treatment periods as its base.
    size(cells.slopes, 3) == 0 && return cells.lambda
    means = treated_covariate_means(cells, treated .& included, weighted)
    V = copy(cells.lambda)
    for t in axes(V, 2), j in axes(V, 1)
        (included[j] && cells.observed[j, t]) || continue
        V[j, t] += dot(view(cells.slopes, j, t, :), evaluation_point(cells, means, j, t, treated[j]))
    end
    return V
end

function common_adoption_att(cells::CommonAdoptionCells, treated::AbstractVector{Bool}, controls::AbstractVector{Bool},
                             weighted::Bool; projection::Union{TwoWayProjection, Nothing} = nothing)

    # The ATT of the `treated` regions against the `controls`: beta of the second-stage
    # regression on the cells of those regions (NaN if it is not identified). `projection` can
    # be passed when it has already been computed for these regions.
    included = treated .| controls
    if isnothing(projection)
        projection = two_way_projection(second_stage_weights(cells, included, weighted))
    end
    return second_stage_coefficient(projection, second_stage_outcomes(cells, treated, included, weighted),
                                    treatment_indicator(cells, treated))
end

function policy_pool_weight(cells::CommonAdoptionCells, treated::AbstractVector{Bool}, policy_weighting::AbstractString)

    # Weight of a policy with these treated regions in the pooled ATT across policies, from
    # its treated cells (as policy_pool_weights): 1, their observations, their number, or the
    # number of treated regions that have one
    policy_weighting == "equal" && return 1.0
    treated_cells = cells.observed .& treated .& cells.post'
    policy_weighting == "treated_obs" && return sum(cells.n[treated_cells])
    policy_weighting == "treated_cells" && return Float64(count(treated_cells))
    return Float64(count(any(treated_cells, dims = 2)))
end

function common_adoption_estimates(cells::CommonAdoptionCells, policy_code::AbstractVector{Int}, n_policies::Int,
                                   weighted::Bool, policy_weighting::AbstractString;
                                   active::AbstractVector{Bool} = trues(length(policy_code)),
                                   projection::Union{TwoWayProjection, Nothing} = nothing)

    # Every estimate for one assignment: `policy_code` gives each region the code of its policy
    # (1 when policies play no role) or 0 if it is a control, and `active` switches regions off
    # (the jackknife deletions). Each policy's ATT comes from the regression on its own treated
    # regions and the controls. Returns the policies' ATTs (NaN where not identified) and their
    # weighted mean over the policies that have one, the pooled ATT; with one policy that is
    # its ATT.
    controls = (policy_code .== 0) .& active
    att_p = fill(NaN, n_policies)
    omega = zeros(n_policies)
    for p in 1:n_policies
        treated = (policy_code .== p) .& active
        any(treated) || continue
        att_p[p] = common_adoption_att(cells, treated, controls, weighted; projection = projection)
        omega[p] = policy_pool_weight(cells, treated, policy_weighting)
    end
    defined = isfinite.(att_p)
    top = any(defined) ? sum(omega[defined] .* att_p[defined]) / sum(omega[defined]) : NaN
    return att_p, top
end


###########################################################################################
# Section 4: The estimates and their HC standard errors                                   #
###########################################################################################

function common_adoption_results(cells::CommonAdoptionCells, policy_code::AbstractVector{Int}, policy_names::Vector{String},
                                 by_policy::Bool, weighting::AbstractString, hc::AbstractString, policy;
                                 vcov_lambda = nothing, integration::Union{CovariateFit, Nothing} = nothing)

    # The table of results under common adoption, with the estimates and their HC standard
    # errors and p-values (the jackknife and the randomization inference fill their columns
    # later). Without policies it has one row, the aggregate ATT (agg_att). With a policy
    # aggregation it has the layout of agg = "policy": one row per policy with its ATT (att_p)
    # and, with `policy.pooled`, the pooled ATT across policies (att_pool) on the first row.
    weighted = weighting != "none"
    controls = policy_code .== 0
    estimates = map(eachindex(policy_names)) do p
        treated = policy_code .== p
        included = treated .| controls
        projection = two_way_projection(second_stage_weights(cells, included, weighted))
        estimate = second_stage_regression(projection, second_stage_outcomes(cells, treated, included, weighted),
                                           treatment_indicator(cells, treated), hc)
        if !ismissing(estimate.att) && ismissing(estimate.se)
            estimate = merge(estimate, (se = two_by_two_se(cells, treated, controls, vcov_lambda, integration),))
        end
        estimate
    end
    if all(e -> ismissing(e.att), estimates)
        error("Could not estimate the ATT: the regression on region and period effects does not identify the treatment effect. " *
              "It needs treated and control regions that are observed both before and from the treatment time.")
    end

    float_column() = Vector{Union{Missing, Float64}}(missing, 1)
    if !by_policy
        results = DataFrame([name => float_column() for name in ["agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att",
                                                                 "jknifepval_agg_att", "ri_pval_agg_att", "nperm"]])
        results.agg_att[1], results.se_agg_att[1], results.pval_agg_att[1] = estimates[1].att, estimates[1].se, estimates[1].pval
        return results
    end

    results = init_results("policy", length(policy_names); pooled = policy.pooled)
    results.policy = policy_names
    results.att_p = [e.att for e in estimates]
    results.se_att_p = [e.se for e in estimates]
    results.pval_att_p = [e.pval for e in estimates]

    # The pooled ATT across policies and its HC standard error, as under staggered adoption,
    # with the policies' weights from their treated cells
    treated_cells = findall(cells.observed .& (policy_code .> 0) .& cells.post')
    treated_table = DataFrame(region = cells.regions[getindex.(treated_cells, 1)],
                              policy = policy_names[policy_code[getindex.(treated_cells, 1)]],
                              n_t = cells.n[treated_cells])
    return policy_att_results(results, treated_table, "policy", weighting, hc, policy)
end

function two_by_two_se(cells::CommonAdoptionCells, treated::AbstractVector{Bool}, controls::AbstractVector{Bool},
                       vcov_lambda, integration::Union{CovariateFit, Nothing})

    # Edge-case standard error under common adoption. With one treated region, one control
    # region, one period before treatment and one after, the regression has four cells and
    # four coefficients and leaves no residuals. Its beta is then the difference in differences
    # of the four cells, the ATT(r,t) of the staggered case, and its variance can be recovered
    # from the first stage in the same way (see edge_case_se and edge_case_se_integrated).
    # Returns missing in any other case, and without the first-stage covariances (edgecase = false).
    isnothing(vcov_lambda) && return missing
    r, c = findall(treated), findall(controls)
    (length(r) == 1 && length(c) == 1 && length(cells.periods) == 2 && count(cells.post) == 1) || return missing
    all(cells.observed[[r[1], c[1]], :]) || return missing
    pre, post = findfirst(.!cells.post), findfirst(cells.post)
    if isnothing(integration)
        return edge_case_se([(cells.lambda_index[j, pre], cells.lambda_index[j, post]) for j in (r[1], c[1])], vcov_lambda)
    end
    return edge_case_se_integrated(integration, cells.regions[r[1]], cells.regions[c[1]], cells.periods[post], cells.periods[pre])
end


###########################################################################################
# Section 5: Jackknife                                                                    #
###########################################################################################

function common_adoption_jackknife(results::DataFrame, cells::CommonAdoptionCells, policy_code::AbstractVector{Int},
                                   policy_names::Vector{String}, by_policy::Bool, weighting::AbstractString, policy;
                                   refit::Union{Function, Nothing} = nothing)

    # Delete-one-region (cluster) jackknife of the second-stage regression (Karim, Webb, Austin
    # & Strumpf 2026, Section 5.1): each region is deleted in turn and every estimate is
    # recomputed without it, and the delete-one estimates give the CV3J standard error (see
    # jackknife_se_pval). Deleting a region leaves the other regions' first-stage estimates
    # unchanged under ccc = "int" and "region", or is taken to under truejack = false. With
    # truejack = true, `refit(h)` returns the cells from a first stage re-estimated without
    # region h (the regions in their order, without h).
    # As under staggered adoption, a jackknife needs at least 2 treated and 2 control regions,
    # and a policy's ATT at least 2 treated regions of that policy and an estimate for every
    # deletion. The aggregate and pooled ATTs use the deletions that leave them defined.
    n_treated, n_control = count(>(0), policy_code), count(==(0), policy_code)
    if n_control < 2 || n_treated < 2
        @warn "Need at least 2 treated regions and 2 control regions to do jackknife procedure."
        return results
    end

    weighted = weighting != "none"
    R, n_policies = length(cells.regions), length(policy_names)
    policy_jacks = fill(NaN, R, n_policies)
    top_jacks = fill(NaN, R)
    for h in 1:R
        if isnothing(refit)
            policy_jacks[h, :], top_jacks[h] = common_adoption_estimates(cells, policy_code, n_policies, weighted, policy.weighting;
                                                                         active = (1:R) .!= h)
        else
            policy_jacks[h, :], top_jacks[h] = common_adoption_estimates(refit(h), policy_code[(1:R) .!= h], n_policies, weighted,
                                                                         policy.weighting)
        end
    end

    if !by_policy
        results.jknifese_agg_att[1], results.jknifepval_agg_att[1] = jackknife_se_pval(filter(isfinite, top_jacks), results.agg_att[1])
        return results
    end
    for p in 1:n_policies
        (count(==(p), policy_code) >= 2 && !ismissing(results.att_p[p]) && all(isfinite, policy_jacks[:, p])) || continue
        results.jknifese_att_p[p], results.jknifepval_att_p[p] = jackknife_se_pval(policy_jacks[:, p], results.att_p[p])
    end
    if policy.pooled
        results.jknifese_att_pool[1], results.jknifepval_att_pool[1] = jackknife_se_pval(filter(isfinite, top_jacks), results.att_pool[1])
    end
    return results
end


###########################################################################################
# Section 6: Randomization inference                                                      #
###########################################################################################

function common_adoption_ri(results::DataFrame, cells::CommonAdoptionCells, policy_code::AbstractVector{Int},
                            policy_names::Vector{String}, by_policy::Bool, weighting::AbstractString, policy,
                            nperm::Int, ri_kernel_cutoff::Int, seed::Number)

    # Randomization inference (MacKinnon & Webb 2020) under common adoption: the treated
    # regions' labels (with their policies) are given to other regions, and every estimate is
    # recomputed for each alternative assignment. The draws, the statistic (the estimate
    # itself) and the p-values are those of the staggered case (see randomization_inference).
    # Under ccc = "int" with covariates the outcomes of the regression depend on which regions
    # are treated, so they are recomputed for every assignment; the first stage is not.
    weighted = weighting != "none"
    n_policies = length(policy_names)
    rng = Xoshiro(seed)
    L, P, _ = ri_assignment_draws(Int.(policy_code .> 0), collect(policy_code), nperm, rng)
    if size(L, 1) < nperm
        @warn "'nperm' was set to $nperm but only $(size(L, 1)) unique permutations exist. \n
                Setting 'nperm' to $(size(L, 1))."
        nperm = size(L, 1)
    end
    if nperm < 399
        @warn "'nperm' is less than 399!"
    end

    # With one policy every assignment uses all the regions, so the projection on region and
    # period effects is the same for all of them
    shared = n_policies == 1 ? two_way_projection(second_stage_weights(cells, trues(length(cells.regions)), weighted)) : nothing
    att_ri = Vector{Float64}(undef, nperm)
    att_ri_policy = Matrix{Float64}(undef, nperm, n_policies)
    for b in 1:nperm
        att_ri_policy[b, :], att_ri[b] = common_adoption_estimates(cells, P[b, :], n_policies, weighted, policy.weighting;
                                                                   projection = shared)
    end

    use_kernel = 2 <= nperm < ri_kernel_cutoff
    pvalue(placebos, observed) = ismissing(observed) ? missing :
                                 use_kernel ? ri_pvalue_kernel(placebos, observed) : ri_pvalue(placebos, observed)
    if !by_policy
        results.ri_pval_agg_att[1] = pvalue(att_ri, results.agg_att[1])
    else
        for p in 1:n_policies
            results.ri_pval_att_p[p] = pvalue(att_ri_policy[:, p], results.att_p[p])
        end
        if policy.pooled
            results.ri_pval_att_pool[1] = pvalue(att_ri, results.att_pool[1])
        end
    end
    results.nperm[1] = nperm
    return results
end

function check_prior_to_common_ri(cells::CommonAdoptionCells)

    # Randomization inference treats every region in turn, so every region needs data both
    # before and from the treatment time. Returns false, with a warning, if one does not.
    randomize = all(any(cells.observed[j, cells.post]) && any(cells.observed[j, .!cells.post]) for j in eachindex(cells.regions))
    if !randomize
        @warn "Randomization inference cannot be performed.\nNot every region has data both before and from the treatment time, which the randomization inference procedure needs."
    end
    return randomize
end


###########################################################################################
# Section 7: Warnings about what the first stage leaves undetermined                      #
###########################################################################################

function dropped_covariate_cells(fit::CovariateFit, cells::CommonAdoptionCells, policy_code::AbstractVector{Int},
                                 n_policies::Int, weighted::Bool)

    # ccc = "int": the cells whose second-stage outcome depends on which covariates the cell's
    # regression drops, the common adoption counterpart of dropped_covariate_effects. A cell k
    # that drops covariates has slopes that its data do not determine along the vectors n of
    # its null space, and its fitted outcome at x is the same for all of those slopes if and
    # only if n' (x - xbar_k) = 0 (within the same tolerance). A treated cell from the treatment
    # period on is evaluated at its own means and is never affected.
    # Returns one entry per affected cell with the covariates responsible and whether each was
    # dropped for being collinear with covariates entered before it (true) or for not varying
    # in the cell (false).
    effects = NamedTuple{(:cell, :covariates, :collinear), Tuple{Tuple{String, Date}, Vector{String}, Vector{Bool}}}[]
    isempty(fit.null_space) && return effects
    region_row = Dict(r => i for (i, r) in enumerate(cells.regions))
    period_column = Dict(t => i for (i, t) in enumerate(cells.periods))
    controls = policy_code .== 0
    for p in 1:n_policies
        treated = policy_code .== p
        means = treated_covariate_means(cells, treated, weighted)
        for (cell, basis) in fit.null_space
            j, t = region_row[cell[1]], period_column[cell[2]]
            (treated[j] || controls[j]) || continue
            (treated[j] && cells.post[t]) && continue
            x = evaluation_point(cells, means, j, t, treated[j])
            tolerance = IDENTIFICATION_RTOL .* (abs.(basis)' * fit.covariate_scale)
            fails = abs.(basis' * (x .- view(cells.xbar, j, t, :))) .> tolerance
            any(fails) || continue
            push!(effects, (cell = cell, covariates = [fit.covariates[findlast(!iszero, n)] for n in eachcol(basis)][fails],
                            collinear = [count(!iszero, n) > 1 for n in eachcol(basis)][fails]))
        end
    end
    return effects
end

function warn_dropped_covariates_common(fit::CovariateFit, cells::CommonAdoptionCells, policy_code::AbstractVector{Int},
                                        n_policies::Int, weighted::Bool)

    # One warning with the number of cells found by dropped_covariate_cells and the covariates
    # responsible, worded like warn_dropped_covariates_int
    effects = dropped_covariate_cells(fit, cells, policy_code, n_policies, weighted)
    isempty(effects) && return nothing
    n_cells = length(unique(e.cell for e in effects))
    responsible = unique(vcat([e.covariates for e in effects]...))
    covariate_list = join(fit.covariates[sort([findfirst(==(c), fit.covariates) for c in responsible])], ", ")
    any_constant = any(!c for e in effects for c in e.collinear)
    any_collinear = any(c for e in effects for c in e.collinear)
    reason = any_constant && any_collinear ? "do not vary within those cells or are collinear with other covariates there" :
             any_constant ? "do not vary within those cells" : "are collinear with other covariates within those cells"
    order = any_collinear ? " Which of the collinear covariates is dropped depends on the order in which they are " *
                            "entered in 'covariates'." : ""
    @warn "Under ccc = \"int\", the ATT estimate rests on the assumption that some covariates have no effect in " *
          "$n_cells region-period cell" * (n_cells == 1 ? "" : "s") * ": " * covariate_list *
          ". These covariates " * reason * ", so their effects there cannot be estimated, yet the cells are " *
          "evaluated at covariate means of the treated regions, where the covariates take other values." * order
    return nothing
end

function warn_additive_identification_common(fit::CovariateFit, cells::CommonAdoptionCells, policy_code::AbstractVector{Int},
                                             n_policies::Int, weighted::Bool)

    # ccc = "add": one warning if the first-stage regression leaves the ATT undetermined, the
    # common adoption counterpart of warn_additive_identification. The ATT is linear in the
    # lambdas, so its change when the lambdas move along one of the directions that the first
    # stage leaves open is the regression's beta for the shifts themselves. Nothing is said
    # when no direction changes an estimate by more than IDENTIFICATION_RTOL times the largest
    # shift of a lambda.
    isempty(fit.lambda_shifts) && return nothing
    region_row = Dict(r => i for (i, r) in enumerate(cells.regions))
    period_column = Dict(t => i for (i, t) in enumerate(cells.periods))
    controls = policy_code .== 0
    affecting = eltype(fit.lambda_shifts)[]
    for direction in fit.lambda_shifts
        shift = zeros(size(cells.lambda))
        for ((region, period), value) in direction.shift
            shift[region_row[region], period_column[period]] = value
        end
        for p in 1:n_policies
            treated = policy_code .== p
            projection = two_way_projection(second_stage_weights(cells, treated .| controls, weighted))
            change = second_stage_coefficient(projection, shift, treatment_indicator(cells, treated))
            if abs(change) > IDENTIFICATION_RTOL * maximum(abs, values(direction.shift))
                push!(affecting, direction)
                break
            end
        end
    end
    isempty(affecting) && return nothing
    text = additive_warning_text(fit)
    @warn text.opening * "The ATT estimate is affected: it depends on the solution used. Covariates involved: " *
          text.involved(affecting) * "." * text.causes
    return nothing
end


###########################################################################################
# Section 8: The whole second stage, as didint() calls it                                 #
###########################################################################################

function common_adoption_second_stage(lambda_df::DataFrame, covariate_fit::CovariateFit, vcov_lambda, data_copy,
                                      treatment_time::Date, policy, by_policy::Bool, ccc::AbstractString,
                                      covariates_to_include, weighting::AbstractString, hc::AbstractString, truejack::Bool,
                                      nperm::Int, ri_kernel_cutoff::Int, seed::Number)

    # The table of results under common adoption: the estimates with their HC standard errors,
    # then the jackknife and the randomization inference. `policy.labels` gives the policy of
    # every treated region; every other region is a control. Also returns whether the
    # randomization inference could be performed.
    integration = (ccc == "int" && !isempty(covariates_to_include)) ? covariate_fit : nothing
    cells = common_adoption_cells(lambda_df, data_copy, treatment_time; integration = integration)
    policy_names = sort(unique(String.(values(policy.labels))))
    code = Dict(name => p for (p, name) in enumerate(policy_names))
    policy_code = [haskey(policy.labels, r) ? code[policy.labels[r]] : 0 for r in cells.regions]
    weighted = weighting != "none"

    # Warn where the data leave the ATT undetermined, as under staggered adoption
    isnothing(integration) || warn_dropped_covariates_common(integration, cells, policy_code, length(policy_names), weighted)
    ccc == "add" && warn_additive_identification_common(covariate_fit, cells, policy_code, length(policy_names), weighted)

    results = common_adoption_results(cells, policy_code, policy_names, by_policy, weighting, hc, policy;
                                      vcov_lambda = vcov_lambda, integration = integration)

    # With truejack the first stage is re-estimated without the deleted region. That decides
    # anew which collinear covariates to drop and does not repeat the full sample's warnings.
    refit = !truejack ? nothing : function (h)
        data_h = data_copy[data_copy.region_71X9yTx .!= cells.regions[h], :]
        lambda_h, _, _ = first_stage(data_h, ccc, covariates_to_include, "hc0", false; warn = false)
        return common_adoption_cells(lambda_h, data_h, treatment_time)
    end
    results = common_adoption_jackknife(results, cells, policy_code, policy_names, by_policy, weighting, policy; refit = refit)

    randomize = check_prior_to_common_ri(cells)
    if randomize
        results = common_adoption_ri(results, cells, policy_code, policy_names, by_policy, weighting, policy,
                                     nperm, ri_kernel_cutoff, seed)
    end
    return results, randomize
end
