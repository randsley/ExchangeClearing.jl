# Optimal clearing by integer programming.

"""
    Clearing

The result of [`optimal_clearing`](@ref). Fields:

* `cycles`: the chosen exchange cycles, each from its smallest pair (as in
  [`cycles`](@ref)), sorted lexicographically.
* `matched::BitVector`: whether each pair is in a chosen cycle.
* `objective`: the value of the clearing: the number of matched pairs
  (`:cardinality`) or the total weight of the chosen cycles (`:weight`).
* `bound`: the solver's proved upper bound on the optimum; `gap` the relative gap
  `(bound - objective) / max(|objective|, 1)` (0 when proved optimal).
* `optimal::Bool`: whether the solver proved the clearing optimal.
* `status`: the solver's termination status (`MOI.TerminationStatusCode`); `OPTIMAL`
  without a solve when there is no cycle to choose.
* `solver`: the solver's name; `solve_time`: seconds spent in the solver, summed over
  every solve (tie-breaking solves included).
* `maxcycle`: the cycle-length cap, or `nothing` (uncapped).
* `objective_kind`: `:cardinality` or `:weight`.
* `tiebreak`: `:solver` or `:lexicographic` (see [`optimal_clearing`](@ref)).
* `ncandidates`: the number of candidate cycles (capped), or of candidate edges
  (uncapped).
"""
struct Clearing{V <: Real}
    cycles::Vector{Vector{Int}}
    matched::BitVector
    objective::V
    bound::Float64
    gap::Float64
    optimal::Bool
    status::MOI.TerminationStatusCode
    solver::String
    solve_time::Float64
    maxcycle::Union{Nothing, Int}
    objective_kind::Symbol
    tiebreak::Symbol
    ncandidates::Int
end

function Base.show(io::IO, c::Clearing)
    print(io, "Clearing(", length(c.cycles), " cycles, ", count(c.matched), " of ",
          length(c.matched), " pairs matched, objective = ", c.objective,
          c.optimal ? ", optimal" : ", NOT proved optimal (status $(c.status), gap $(c.gap))", ")")
end

"""
    optimal_clearing(compat; maxcycle, objective = :cardinality,
                     optimizer = HiGHS.Optimizer, time_limit = Inf,
                     allow_suboptimal = false, tiebreak = :solver, seed = 0,
                     maxcycles = 10^7) -> Clearing

An optimal set of vertex-disjoint exchange cycles in `compat` (or a [`Pool`](@ref)).
`maxcycle` must be given: the largest number of pairs in one cycle, or `nothing` for no
cap. `objective = :cardinality` maximises the number of matched pairs; `:weight` the
total weight, a cycle weighing the sum of its edge weights ([`cycle_weight`](@ref)).

* **Capped** (`maxcycle` an integer): the cycle formulation (Roth, Sönmez & Ünver
  2007; Abraham, Blum & Sandholm 2007): one binary variable per cycle of length at
  most `maxcycle` (from [`cycles`](@ref)), each pair in at most one chosen cycle.
* **Uncapped** (`maxcycle = nothing`): an assignment on the support of ``I + A``: each
  pair is sent to itself (unmatched) or to a compatible pair, each pair receiving from
  exactly one; the cycles are those of the resulting permutation. The constraint matrix
  is totally unimodular, so this is solved at the root.

`optimizer` is any JuMP optimizer constructor (`optimizer_with_attributes` works). The
solver runs silently; with HiGHS, its `random_seed` is set to `seed`, so a run is
reproducible for the same inputs, settings and solver version.

**Ties.** With `tiebreak = :solver` the solver's optimum is returned. With
`tiebreak = :lexicographic` (capped only), among all optimal clearings the one whose
sorted list of cycles is lexicographically smallest is returned, independent of the
solver: the cycles are tried in lexicographic order, each kept if some optimal clearing
contains it together with those already kept. This costs up to one solve per candidate
cycle. For `:weight`, "optimal" means within `1e-9` (relative) of the optimum.

A clearing not proved optimal (time limit reached, say) throws an `ArgumentError`
naming the status and gap, unless `allow_suboptimal = true`, when it is returned with
`optimal = false`. With no feasible solution at all it always throws.

A clearing is the solution of an optimisation model; it is not a clinical
recommendation.

# Examples

```jldoctest
julia> C = [0 1 0 0; 1 0 1 0; 0 0 0 1; 0 1 0 0];   # 1↔2 and the 3-cycle 2→3→4→2

julia> optimal_clearing(C; maxcycle = 3).cycles
1-element Vector{Vector{Int64}}:
 [2, 3, 4]

julia> optimal_clearing(C; maxcycle = 2).cycles
1-element Vector{Vector{Int64}}:
 [1, 2]
```
"""
function optimal_clearing(compat; maxcycle, objective::Symbol = :cardinality,
                          optimizer = HiGHS.Optimizer, time_limit::Real = Inf,
                          allow_suboptimal::Bool = false, tiebreak::Symbol = :solver,
                          seed::Integer = 0, maxcycles::Integer = 10^7)
    A = _compat(compat)
    objective in (:cardinality, :weight) || throw(ArgumentError(
        "objective must be :cardinality or :weight; got :$objective"))
    tiebreak in (:solver, :lexicographic) || throw(ArgumentError(
        "tiebreak must be :solver or :lexicographic; got :$tiebreak"))
    time_limit > 0 || throw(ArgumentError("time_limit must be positive; got $time_limit"))
    if maxcycle === nothing
        tiebreak === :lexicographic && throw(ArgumentError(
            "tiebreak = :lexicographic needs a cycle cap; give maxcycle (maxcycle = n is " *
            "the uncapped problem, by cycles)"))
        return _clear_uncapped(A, objective, optimizer, time_limit, allow_suboptimal, seed)
    end
    L = _check_maxcycle(maxcycle, size(A, 1))
    return _clear_capped(A, L, objective, optimizer, time_limit, allow_suboptimal, seed,
                         tiebreak, maxcycles)
end

function _model(optimizer, time_limit, seed)
    model = Model(optimizer)
    set_silent(model)
    isfinite(time_limit) && set_time_limit_sec(model, Float64(time_limit))
    solver_name(model) == "HiGHS" && set_attribute(model, "random_seed", Int(seed))
    return model
end

# Value type of an objective: Int for cardinality, the weights' type otherwise.
_valtype(A, objective) = objective === :cardinality ? Int : promote_type(eltype(A), Int)

function _check_status(model, allow_suboptimal)
    st = termination_status(model)
    has = primal_status(model) == MOI.FEASIBLE_POINT
    has || throw(ArgumentError("the solver found no clearing (status $st)"))
    optimal = st == MOI.OPTIMAL
    if !optimal && !allow_suboptimal
        g = try
            relative_gap(model)
        catch
            NaN
        end
        throw(ArgumentError("the clearing was not proved optimal (status $st, relative gap " *
                            "$g); raise time_limit, or pass allow_suboptimal = true to " *
                            "accept it marked as not optimal"))
    end
    return st, optimal
end

function _bound(model, value)
    b = try
        Float64(objective_bound(model))
    catch
        NaN
    end
    return b, (isnan(b) ? NaN : max(0.0, (b - Float64(value)) / max(abs(Float64(value)), 1.0)))
end

function _clear_capped(A, L, objective, optimizer, time_limit, allow_suboptimal, seed,
                       tiebreak, maxcycles)
    n = size(A, 1)
    cyc = cycles(A; maxcycle = L, maxcycles)
    V = _valtype(A, objective)
    vals = V[objective === :cardinality ? length(c) : cycle_weight(A, c) for c in cyc]
    model = _model(optimizer, time_limit, seed)
    if isempty(cyc)      # nothing to choose (solvers reject an empty model): clear nothing
        return Clearing{V}(Vector{Int}[], falses(n), zero(V), 0.0, 0.0, true, MOI.OPTIMAL,
                           solver_name(model), 0.0, L, objective, tiebreak, 0)
    end
    @variable(model, x[1:length(cyc)], Bin)
    bycycle = [Int[] for _ in 1:n]
    for (k, c) in enumerate(cyc), v in c
        push!(bycycle[v], k)
    end
    for v in 1:n
        isempty(bycycle[v]) || @constraint(model, sum(x[k] for k in bycycle[v]) <= 1)
    end
    obj = @expression(model, sum(Float64(vals[k]) * x[k] for k in eachindex(cyc)))  # linear-time build
    @objective(model, Max, obj)
    optimize!(model)
    t = solve_time(model)
    st, optimal = _check_status(model, allow_suboptimal)
    chosen = [k for k in eachindex(cyc) if value(x[k]) > 0.5]
    b, g = _bound(model, sum(vals[chosen]; init = zero(V)))   # before the model changes
    if tiebreak === :lexicographic
        optimal || throw(ArgumentError(
            "tiebreak = :lexicographic needs a proved optimum; the solve ended with status $st"))
        best = sum(vals[chosen]; init = zero(V))
        tol = objective === :cardinality ? 0.5 : 1e-9 * max(abs(Float64(best)), 1.0)
        @constraint(model, obj >= Float64(best) - tol)
        chosen, t2 = _lexicographic!(model, x, cyc, bycycle)
        t += t2
    end
    sort!(chosen)                  # cyc is sorted, so this sorts the cycles too
    value_ = sum(vals[chosen]; init = zero(V))
    optimal && (b = Float64(value_); g = 0.0)
    matched = falses(n)
    for k in chosen, v in cyc[k]
        matched[v] = true
    end
    return Clearing{V}(cyc[chosen], matched, value_, b, g, optimal, st, solver_name(model), t,
                       L, objective, tiebreak, length(cyc))
end

# Given the model constrained to optimal clearings, keep the cycles in lexicographic
# order whenever some optimal clearing contains them and those already kept.
function _lexicographic!(model, x, cyc, bycycle)
    nc = length(cyc)
    decided = falses(nc)
    kept = Int[]
    t = 0.0
    for k in 1:nc
        decided[k] && continue
        fix(x[k], 1.0; force = true)
        optimize!(model)
        t += solve_time(model)
        st = termination_status(model)
        if st == MOI.OPTIMAL
            push!(kept, k)
            decided[k] = true
            for v in cyc[k], j in bycycle[v]       # cycles sharing a pair are now out
                if !decided[j]
                    fix(x[j], 0.0; force = true)
                    decided[j] = true
                end
            end
        elseif st == MOI.INFEASIBLE || st == MOI.INFEASIBLE_OR_UNBOUNDED
            fix(x[k], 0.0; force = true)
            decided[k] = true
        else
            throw(ArgumentError("lexicographic tie-breaking: a solve ended with status $st"))
        end
    end
    return kept, t
end

function _clear_uncapped(A, objective, optimizer, time_limit, allow_suboptimal, seed)
    n = size(A, 1)
    succ = _successors(A)
    edges = [(i, j) for i in 1:n for j in succ[i]]
    V = _valtype(A, objective)
    model = _model(optimizer, time_limit, seed)
    @variable(model, y[1:length(edges)], Bin)      # i → j used
    @variable(model, idle[1:n], Bin)               # i unmatched
    outs = [Int[] for _ in 1:n]
    ins = [Int[] for _ in 1:n]
    for (k, (i, j)) in enumerate(edges)
        push!(outs[i], k)
        push!(ins[j], k)
    end
    for v in 1:n
        @constraint(model, idle[v] + sum(y[k] for k in outs[v]; init = AffExpr(0.0)) == 1)
        @constraint(model, idle[v] + sum(y[k] for k in ins[v]; init = AffExpr(0.0)) == 1)
    end
    w(i, j) = objective === :cardinality ? 1.0 : Float64(A[i, j])
    @objective(model, Max, sum(w(i, j) * y[k] for (k, (i, j)) in enumerate(edges);
                               init = AffExpr(0.0)))
    optimize!(model)
    st, optimal = _check_status(model, allow_suboptimal)
    nxt = collect(1:n)
    for (k, (i, j)) in enumerate(edges)
        value(y[k]) > 0.5 && (nxt[i] = j)
    end
    cyc = Vector{Vector{Int}}()
    seen = falses(n)
    for s in 1:n
        (seen[s] || nxt[s] == s) && continue
        c = [s]
        seen[s] = true
        v = nxt[s]
        while v != s
            push!(c, v)
            seen[v] = true
            v = nxt[v]
        end
        push!(cyc, c)                 # s is the smallest pair of its cycle
    end
    sort!(cyc)
    value_ = objective === :cardinality ? sum(length, cyc; init = 0) :
             sum((cycle_weight(A, c) for c in cyc); init = zero(V))
    b, g = _bound(model, value_)
    optimal && (b = Float64(value_); g = 0.0)
    matched = falses(n)
    for c in cyc, v in c
        matched[v] = true
    end
    return Clearing{V}(cyc, matched, V(value_), b, g, optimal, st, solver_name(model),
                       solve_time(model), nothing, objective, :solver, length(edges))
end
