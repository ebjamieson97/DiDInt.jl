###########################################################################################
# batched_engine.jl: the estimates for many treatment assignments at once                 #
#                                                                                         #
#   Section 1: The engine's data                                                          #
#   Section 2: Permutations of the treatment assignment                                   #
#   Section 3: Estimates for every assignment                                             #
#   Section 4: Randomization inference for "region" and "rgt"                              #
#                                                                                         #
# The jackknife and the randomization inference recompute every estimate many times: once #
# per deleted region, once per permutation of the treatment assignment. Every estimate is  #
# a weighted mean of ATT(r,t)'s, and for any assignment of treatment times to regions      #
#   ATT(r,t) = Delta_{r,t} - sum_c v_c Delta_{c->r,t} / sum_c v_c                         #
# (Karim & Webb 2025, eq. 48) is built from first-stage quantities that do not depend on  #
# the assignment: the lambdas, the slopes and the covariate means. The engine stores      #
# those once, as (region x cell) matrices, and evaluates all assignments at once: one row  #
# of the assignment matrix `L` per assignment, a few matrix products per (g,t) cell.      #
###########################################################################################


###########################################################################################
# Section 1: The engine's data                                                            #
###########################################################################################

# Label of a never-treated region in an assignment matrix. Treated regions carry the code of
# their treatment period, which is positive and ordered like the dates.
const NEVER_TREATED = 0
period_code(date::Date) = Dates.value(date)

# First-stage quantities per region (rows, in the fixed order `regions`) and cell (columns, the
# rows of `cells`). Entries without a long difference are zero and flagged in `valid`.
struct EngineData
    regions::Vector{String}
    cells::DataFrame                  # gvar, t, g1, periods_post_treat of each (g,t) cell
    cohort::Vector{Int}               # period code of each cell's cohort g
    period::Vector{Int}               # period code of each cell's period t
    Dlambda::Matrix{Float64}          # intercept differences lambda_{r,t} - lambda_{r,g1}
    Dint::Matrix{Float64}             # a region's own integrated long difference (Karim & Webb 2025, eq. 46)
    DGamma::Vector{Matrix{Float64}}   # per cell, R x p: slope differences gamma_{r,t} - gamma_{r,g1}
    Xb::Vector{Matrix{Float64}}       # per cell, R x p: covariate means xbar_{r,t}
    V::Matrix{Float64}                # weight v of a region's long difference as a control
    U::Matrix{Float64}                # weight u of a region's ATT(r,t) in its sub-aggregate
    NT::Matrix{Float64}               # n_{r,t}, which weight the sub-aggregates in the aggregate
    valid::BitMatrix                  # the region has a long difference in the cell
end

function build_engine(long_diffs::AbstractDataFrame, cells::DataFrame, regions::AbstractVector,
                      weighting::AbstractString;
                      integration::Union{CovariateFit, Nothing} = nothing)

    # Precompute the engine's matrices from the long differences of every region in every cell.
    # `integration` is only given under ccc = "int" with covariates: for every other ccc the
    # covariate term of the integrated long differences cancels in ATT(r,t), so DGamma and Xb
    # stay empty and the engine skips them, which changes nothing in the results.
    lookup = long_difference_lookup(long_diffs)
    R, K = length(regions), nrow(cells)
    p = isnothing(integration) ? 0 : length(integration.covariates)
    Dlambda = zeros(R, K); Dint = zeros(R, K); N = zeros(R, K); NT = zeros(R, K)
    valid = falses(R, K)
    DGamma = [zeros(R, p) for _ in 1:(p > 0 ? K : 0)]
    Xb = [zeros(R, p) for _ in 1:(p > 0 ? K : 0)]
    for k in 1:K, (i, r) in enumerate(regions)
        t, g1 = cells.t[k], cells.g1[k]
        d = get(lookup, (r, t, g1), nothing)
        isnothing(d) && continue
        valid[i, k] = true
        Dlambda[i, k] = d.diff
        Dint[i, k] = d.diff
        N[i, k] = d.n
        NT[i, k] = d.n_t
        if p > 0
            DGamma[k][i, :] = integration.slopes[(r, t)] .- integration.slopes[(r, g1)]
            Xb[k][i, :] = integration.xbar[(r, t)]
            Dint[i, k] += dot(DGamma[k][i, :], Xb[k][i, :])
        end
    end

    # Control weights v = n under weighting = "diff"/"both", else 1, and the weights u of the
    # ATT(r,t)'s within their sub-aggregates (see treated_unit_weights)
    V = weighting in ["diff", "both"] ? copy(N) : ones(R, K)
    U = reshape(treated_unit_weights(DataFrame(n_t = vec(NT)), weighting), R, K)
    return EngineData(String.(regions), cells, period_code.(cells.gvar), period_code.(cells.t),
                      Dlambda, Dint, DGamma, Xb, V, U, NT, valid)
end

function assignment_row(regions::AbstractVector, treatment_time::AbstractDict, policy_label::AbstractDict,
                        policy_code::AbstractDict)

    # One assignment in the engine's coding: for each region its treatment period (NEVER_TREATED
    # if it has none) and the code of its policy (0 if it has none)
    L = [haskey(treatment_time, r) ? period_code(treatment_time[r]) : NEVER_TREATED for r in regions]
    P = [haskey(treatment_time, r) ? policy_code[policy_label[r]] : 0 for r in regions]
    return L, P
end

function policy_coding(results::DataFrame, agg::AbstractString, policy_labels::AbstractDict)

    # Integer codes of the policies. The policies that have estimates come first, in the order
    # of the results, so that code j is the j-th reported policy; a policy without any estimate
    # still gets its own code, so that the draws keep it apart from the others. A non-policy
    # aggregation has the single default policy (every treated region carries it).
    names = is_policy_agg(agg) ? unique(results.policy) : String[DEFAULT_POLICY]
    others = sort(setdiff(unique(values(policy_labels)), names))
    return names, Dict(name => code for (code, name) in enumerate(vcat(names, others)))
end


###########################################################################################
# Section 2: Permutations of the treatment assignment                                     #
#                                                                                         #
# An assignment gives every region a label: its (treatment period, policy), or "never      #
# treated". The alternative assignments are the distinct rearrangements of the observed   #
# labels across regions. They are numbered 0, 1, 2, ... in lexicographic order, so that    #
# drawing distinct integers gives distinct assignments: a multiset-permutation ranking    #
# (see Knuth, The Art of Computer Programming, Vol. 4A, Section 7.2.1.2).                 #
###########################################################################################

# Number of distinct arrangements of a multiset with these label counts (BigInt-safe)
n_arrangements(counts) = factorial(big(sum(counts))) ÷ prod(factorial(big(c)) for c in counts)

function unrank_arrangement(k::Integer, counts::AbstractVector{<:Integer})

    # The k-th arrangement (0-based, lexicographic order) of a multiset with counts[j] copies
    # of label j: a vector with the label of each position. Of the
    # `total` arrangements of what is left, total * counts[j] / remaining start with label j;
    # skip those blocks until k falls inside one. The arithmetic is done in Int128 when
    # total * counts[j] cannot overflow it, which is much faster than BigInt, and in BigInt
    # otherwise.
    counts = collect(counts)
    remaining = sum(counts)
    total = n_arrangements(counts)
    T = total <= typemax(Int128) ÷ max(remaining, 1) ? Int128 : BigInt
    k, total = T(k), T(total)
    arrangement = Vector{Int}(undef, remaining)
    for position in eachindex(arrangement)
        for j in eachindex(counts)
            counts[j] == 0 && continue
            block = total * counts[j] ÷ remaining
            if k < block
                arrangement[position] = j
                counts[j] -= 1
                total = block
                break
            end
            k -= block
        end
        remaining -= 1
    end
    return arrangement
end

function rank_arrangement(arrangement::AbstractVector{<:Integer}, counts::AbstractVector{<:Integer})

    # Position (0-based) of an arrangement in the order unrank_arrangement uses; needed once,
    # to exclude the observed assignment from the draws
    counts = collect(counts)
    remaining = sum(counts)
    total = n_arrangements(counts)
    position = big(0)
    for label in arrangement
        for j in 1:(label - 1)
            position += total * counts[j] ÷ remaining
        end
        total = total * counts[label] ÷ remaining
        counts[label] -= 1
        remaining -= 1
    end
    return position
end

function floyd_sample(M::Integer, B::Integer, rng::AbstractRNG)

    # B distinct integers drawn uniformly from 0:M-1 in exactly B steps (Bentley & Floyd 1987,
    # "Programming pearls: a sample of brilliance", CACM 30(9))
    chosen = Set{BigInt}()
    sample = BigInt[]
    for j in (M - B):(M - 1)
        candidate = rand(rng, big(0):big(j))
        value = candidate in chosen ? big(j) : candidate
        push!(chosen, value)
        push!(sample, value)
    end
    return sample
end

function ri_assignment_draws(L_observed::AbstractVector{Int}, P_observed::AbstractVector{Int}, nperm::Integer,
                             rng::AbstractRNG)

    # Alternative assignments for randomization inference: rearrangements of the regions' joint
    # (treatment period, policy) labels, so a region's policy and treatment time move together,
    # never equal to the observed assignment. If there are at most `nperm` alternatives they are
    # all enumerated (exact randomization inference); otherwise `nperm` distinct ones are drawn
    # uniformly, as integers by Floyd's algorithm (Bentley & Floyd 1987) that are then unranked
    # into arrangements. The numbering of arrangements is one-to-one, so uniform integers give
    # uniform assignments. The observed assignment is left out by drawing from one integer
    # fewer and adding 1 to every draw at or above the observed assignment's own number.
    # Returns the draws as matrices L and P (one row per draw, one column per region) and
    # whether every alternative was enumerated.
    observed = collect(zip(L_observed, P_observed))
    labels = sort(unique(observed))
    arrangement = [findfirst(==(label), labels) for label in observed]
    counts = [count(==(j), arrangement) for j in eachindex(labels)]
    n_alternatives = n_arrangements(counts) - 1
    observed_rank = rank_arrangement(arrangement, counts)

    exact = n_alternatives <= nperm
    ranks = exact ? collect(big(0):(n_alternatives - 1)) : floyd_sample(n_alternatives, nperm, rng)
    L = Matrix{Int}(undef, length(ranks), length(observed))
    P = Matrix{Int}(undef, length(ranks), length(observed))
    for (b, number) in enumerate(ranks)
        # ranks at or above the observed one are shifted past it
        drawn = unrank_arrangement(number + (number >= observed_rank), counts)
        L[b, :] = [labels[j][1] for j in drawn]
        P[b, :] = [labels[j][2] for j in drawn]
    end
    return L, P, exact
end

###########################################################################################
# Section 3: Estimates for every assignment                                               #
###########################################################################################

function engine_cell(engine::EngineData, k::Int, L::AbstractMatrix{Int}, active::Union{AbstractMatrix{Bool}, Nothing},
                     use_pre_controls::Bool)

    # ATT(r,t) in cell k = (g, t), for every assignment (row of L) and every region (column)
    # that the assignment treats in period g. Controls are the never-treated regions and, with
    # use_pre_controls, the regions not yet treated at t. The control
    # mean for a treated region r is a + bb' xbar_{r,t}: a is the weighted mean of the controls'
    # intercept differences, bb that of their slope differences, so integrating over r's
    # covariates (Karim & Webb 2025, eq. 47) costs one more matrix product. `active` switches
    # regions off as treated regions and as controls (the jackknife deletions).
    # Returns Tm, which marks the (assignment, region) pairs that have an ATT(r,t), and the
    # ATT(r,t)'s, set to 0 where Tm is false.
    g, t = engine.cohort[k], engine.period[k]
    valid = engine.valid[:, k]'
    controls = (use_pre_controls ? ((L .== NEVER_TREATED) .| (L .> t)) : (L .== NEVER_TREATED)) .& valid
    treated = (L .== g) .& valid
    if !isnothing(active)
        controls = controls .& active
        treated = treated .& active
    end

    Cm = Float64.(controls)
    v = engine.V[:, k]
    WC = Cm * v
    a = (Cm * (v .* engine.Dlambda[:, k])) ./ WC
    ATTst = engine.Dint[:, k]' .- a
    if !isempty(engine.DGamma)
        bb = (Cm * (v .* engine.DGamma[k])) ./ WC
        ATTst .-= bb * engine.Xb[k]'
    end

    # Without a control there is no ATT(r,t)
    Tm = treated .& (WC .> 0)
    return Tm, ifelse.(Tm, ATTst, 0.0)
end

function weighted_mean_of_defined(values::AbstractMatrix{Float64}, weights::AbstractMatrix{Float64})

    # Row by row, the weighted mean of the entries of `values` that are defined (not NaN);
    # NaN for a row without any
    defined = .!isnan.(values)
    w = weights .* defined
    return vec(sum(w .* ifelse.(defined, values, 0.0), dims = 2) ./ sum(w, dims = 2))
end

# Weights of the sub-aggregates in the aggregate ATT: their sums of n_t under weighting =
# "att"/"both", equal otherwise
level2_weights(nt::AbstractMatrix{Float64}, weighting::AbstractString) = weighting in ["att", "both"] ? nt : ones(size(nt))

function cell_groups(cells::DataFrame, agg::AbstractString)

    # Group of each (g,t) cell under a cell-based aggregation: its cohort, event time, calendar
    # period or the cell itself. For the policy aggregations these are the groups within a
    # policy ("policy" has a single one). Returns each cell's group index and the group keys.
    columns = filter(!=(:policy), group_columns(agg))
    cell_keys = [Tuple(cells[k, col] for col in columns) for k in 1:nrow(cells)]
    group_keys = unique(cell_keys)
    return [findfirst(==(key), group_keys) for key in cell_keys], group_keys
end

function grouped_estimates(engine::EngineData, results::DataFrame, agg::AbstractString, weighting::AbstractString,
                           use_pre_controls::Bool, L::AbstractMatrix{Int}, P::AbstractMatrix{Int},
                           active::Union{AbstractMatrix{Bool}, Nothing}, policy_names::AbstractVector,
                           policy_weighting::AbstractString)

    # Estimates of a cell-based aggregation ("simple", "cohort", "time", "calendar" and the
    # policy aggregations) for every assignment. An ATT(r,t) belongs to the
    # group of its cell within the policy of its region; the non-policy aggregations are the
    # one-policy case. Per group: num = sum of u ATT(r,t), den = sum of u, nt = sum of n_t.
    # Returns, with one row per assignment:
    #   sub    the sub-aggregates num / den, in the order of the rows of `results` (NaN if undefined)
    #   att_p  each policy's ATT, the weighted mean of its defined sub-aggregates
    #   top    the aggregate ATT, or for a policy aggregation the pooled ATT across policies
    B, R = size(L)
    cell_group, group_keys = cell_groups(engine.cells, agg)
    n_groups, n_policies = length(group_keys), length(policy_names)
    num = zeros(B, n_groups, n_policies)
    den = zeros(B, n_groups, n_policies)
    nt = zeros(B, n_groups, n_policies)
    n_att = zeros(B, n_groups, n_policies)
    has_att = falses(B, R)
    in_policy = [P .== p for p in 1:n_policies]
    for k in 1:nrow(engine.cells)
        Tm, ATTst = engine_cell(engine, k, L, active, use_pre_controls)
        has_att .|= Tm
        c = cell_group[k]
        for p in 1:n_policies
            Tp = Tm .& in_policy[p]
            u = Tp .* engine.U[:, k]'
            num[:, c, p] .+= vec(sum(u .* ATTst, dims = 2))
            den[:, c, p] .+= vec(sum(u, dims = 2))
            nt[:, c, p] .+= vec(sum(Tp .* engine.NT[:, k]', dims = 2))
            n_att[:, c, p] .+= vec(sum(Tp, dims = 2))
        end
    end
    sub_groups = ifelse.(den .> 0, num ./ den, NaN)

    # Each policy's ATT_p; with one policy, the aggregate ATT
    att_p = Matrix{Float64}(undef, B, n_policies)
    for p in 1:n_policies
        att_p[:, p] = weighted_mean_of_defined(sub_groups[:, :, p], level2_weights(nt[:, :, p], weighting))
    end

    # Pooled ATT across the policies that have an estimate, with the weights omega_p
    # recomputed from the assignment's own ATT(r,t)'s: equal, the policy's treated observations,
    # its number of ATT(r,t)'s, or its number of treated regions
    if is_policy_agg(agg)
        if policy_weighting == "equal"
            omega = ones(B, n_policies)
        elseif policy_weighting == "treated_obs"
            omega = dropdims(sum(nt, dims = 2), dims = 2)
        elseif policy_weighting == "treated_cells"
            omega = dropdims(sum(n_att, dims = 2), dims = 2)
        else
            omega = Float64.(hcat([vec(sum(has_att .& in_policy[p], dims = 2)) for p in 1:n_policies]...))
        end
        top = weighted_mean_of_defined(att_p, omega)
    else
        top = att_p[:, 1]
    end

    # Sub-aggregates in the order of the results rows
    sub = fill(NaN, B, nrow(results))
    for i in 1:nrow(results)
        key = result_key(results, i, agg)
        p = is_policy_agg(agg) ? findfirst(==(key[1]), policy_names) : 1
        c = findfirst(==(is_policy_agg(agg) ? key[2:end] : key), group_keys)
        (isnothing(p) || isnothing(c)) && continue
        sub[:, i] = sub_groups[:, c, p]
    end
    return (sub = sub, att_p = att_p, top = top)
end

function region_sums(engine::EngineData, L::AbstractMatrix{Int}, active::Union{AbstractMatrix{Bool}, Nothing},
                    use_pre_controls::Bool)

    # For every assignment (row) and region (column): the sums over the region's ATT(r,t)'s of
    # u ATT(r,t), of u and of n_t. A region has ATT(r,t)'s only in the cells of the cohort the
    # assignment gives it, so num / den is its u-weighted mean ATT (the "region" sub-aggregate).
    num = zeros(size(L)); den = zeros(size(L)); nt = zeros(size(L))
    for k in 1:nrow(engine.cells)
        Tm, ATTst = engine_cell(engine, k, L, active, use_pre_controls)
        u = Tm .* engine.U[:, k]'
        num .+= u .* ATTst
        den .+= u
        nt .+= Tm .* engine.NT[:, k]'
    end
    return num, den, nt
end

# Position of the region of each results row in the engine's region order (nothing if absent)
result_regions(engine::EngineData, results::DataFrame) = [findfirst(==(r), engine.regions) for r in results.region]

# Cell of each results row of agg = "rgt"
result_cells(engine::EngineData, results::DataFrame) =
    [findfirst((engine.cells.gvar .== results.gvar[i]) .& (engine.cells.t .== results.t[i])) for i in 1:nrow(results)]

function region_estimates(engine::EngineData, results::DataFrame, agg::AbstractString, weighting::AbstractString,
                         use_pre_controls::Bool, L::AbstractMatrix{Int}, active::Union{AbstractMatrix{Bool}, Nothing})

    # Estimates of the region-level aggregations for every assignment, each region keeping its
    # own estimates (used by the jackknife; randomization inference uses stand-in regions
    # instead, see region_level_ri_estimates). "region": a region's u-weighted mean ATT(r,t);
    # "rgt": the ATT(r,t) itself. Returns the sub-aggregates in the order of the results rows
    # (NaN if undefined) and the aggregate ATT, the weighted mean of all defined
    # sub-aggregates.
    B = size(L, 1)
    row_region = result_regions(engine, results)
    sub = fill(NaN, B, nrow(results))
    if agg == "region"
        num, den, nt = region_sums(engine, L, active, use_pre_controls)
        sub_regions = ifelse.(den .> 0, num ./ den, NaN)
        for i in 1:nrow(results)
            isnothing(row_region[i]) || (sub[:, i] = sub_regions[:, row_region[i]])
        end
        return (sub = sub, top = weighted_mean_of_defined(sub_regions, level2_weights(nt, weighting)))
    end

    row_cell = result_cells(engine, results)
    top_num = zeros(B); top_den = zeros(B)
    for k in 1:nrow(engine.cells)
        Tm, ATTst = engine_cell(engine, k, L, active, use_pre_controls)
        w = weighting in ["att", "both"] ? Tm .* engine.NT[:, k]' : Float64.(Tm)
        top_num .+= vec(sum(w .* ATTst, dims = 2))
        top_den .+= vec(sum(w, dims = 2))
        for i in 1:nrow(results)
            (row_cell[i] == k && !isnothing(row_region[i])) || continue
            sub[:, i] = ifelse.(Tm[:, row_region[i]], ATTst[:, row_region[i]], NaN)
        end
    end
    return (sub = sub, top = top_num ./ top_den)
end

function engine_estimates(engine::EngineData, results::DataFrame, agg::AbstractString, weighting::AbstractString,
                          use_pre_controls::Bool, L::AbstractMatrix{Int}, P::AbstractMatrix{Int};
                          active::Union{AbstractMatrix{Bool}, Nothing} = nothing,
                          policy_names::AbstractVector = String[DEFAULT_POLICY], policy_weighting::AbstractString = "equal")

    # Every estimate of the chosen aggregation for every assignment: row b of each output
    # belongs to row b of L (treatment periods) and P (policies). At the observed assignment
    # it reproduces the estimates of sub_aggregate_results, aggregate_att and policy_att_results.
    if agg in ["region", "rgt"]
        est = region_estimates(engine, results, agg, weighting, use_pre_controls, L, active)
        return (sub = est.sub, att_p = reshape(est.top, :, 1), top = est.top)
    end
    return grouped_estimates(engine, results, agg, weighting, use_pre_controls, L, P, active, policy_names, policy_weighting)
end

###########################################################################################
# Section 4: Randomization inference for "region" and "rgt"                                #
#                                                                                         #
# These aggregations have one treated region per sub-aggregate, and a permutation does not #
# say which region takes the place of which treated region. So in every permutation each    #
# observed treated region gets a stand-in: a region picked at random among those that the   #
# permutation gives its treatment time.                                                   #
###########################################################################################

function draw_stand_ins(L::AbstractMatrix{Int}, has_att::AbstractMatrix{Bool}, cohorts::AbstractVector{Int},
                        rng::AbstractRNG)

    # For each draw (row) and each observed treated region (column, with observed cohort
    # cohorts[j]): one region picked at random among those the draw assigns that cohort and
    # that have an ATT(r,t) in the draw; 0 if there is none. That region stands in for the
    # treated region in every period.
    picks = zeros(Int, size(L, 1), length(cohorts))
    for b in axes(L, 1), (j, g) in enumerate(cohorts)
        candidates = findall(r -> L[b, r] == g && has_att[b, r], axes(L, 2))
        isempty(candidates) || (picks[b, j] = rand(rng, candidates))
    end
    return picks
end

function region_level_ri_estimates(engine::EngineData, results::DataFrame, agg::AbstractString, weighting::AbstractString,
                                  use_pre_controls::Bool, L::AbstractMatrix{Int}, observed_cohort::AbstractDict,
                                  rng::AbstractRNG; picks::Union{AbstractMatrix{Int}, Nothing} = nothing)

    # Placebo statistics of agg = "region" and "rgt". For each observed
    # treated region i with cohort g_i, every draw picks one region at random among those it
    # assigns g_i; that region stands in for i in every period. The statistic is the stand-in's
    # u-weighted mean ATT(r,t) ("region") or its ATT(r,t) in each of i's periods ("rgt"), and the
    # aggregate is the weighted mean of the draw's statistics. `picks` fixes the
    # stand-ins instead of drawing them (for tests).
    B = size(L, 1)
    num, den, nt = region_sums(engine, L, nothing, use_pre_controls)
    treated = unique(results.region)
    if isnothing(picks)
        picks = draw_stand_ins(L, den .> 0, [period_code(observed_cohort[r]) for r in treated], rng)
    end
    row_treated = [findfirst(==(r), treated) for r in results.region]

    stats = fill(NaN, B, nrow(results))
    level2 = zeros(B, nrow(results))
    if agg == "region"
        for i in 1:nrow(results), b in 1:B
            r = picks[b, row_treated[i]]
            r == 0 && continue
            stats[b, i] = num[b, r] / den[b, r]
            level2[b, i] = nt[b, r]
        end
    else
        row_cell = result_cells(engine, results)
        for k in 1:nrow(engine.cells)
            Tm, ATTst = engine_cell(engine, k, L, nothing, use_pre_controls)
            for i in 1:nrow(results)
                row_cell[i] == k || continue
                for b in 1:B
                    r = picks[b, row_treated[i]]
                    (r == 0 || !Tm[b, r]) && continue
                    stats[b, i] = ATTst[b, r]
                    level2[b, i] = engine.NT[r, k]
                end
            end
        end
    end
    return (sub = stats, top = weighted_mean_of_defined(stats, level2_weights(level2, weighting)))
end
