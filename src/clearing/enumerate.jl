# Every optimal clearing, by enumeration (small pools).

"""
    maximum_clearings(compat; maxcycle, objective = :cardinality, maxpairs = 20,
                      maxpackings = 10^7) -> (; objective, clearings)

Every optimal clearing of `compat` (or a [`Pool`](@ref)) with cycles of at most
`maxcycle` pairs (`nothing`: no cap), by enumerating all sets of vertex-disjoint cycles:
the pairs are decided in increasing order, each left unmatched or covered by a cycle of
which it is the smallest pair. Returns the optimal value and the optimal clearings,
each a lexicographically sorted list of cycles, the list sorted. No solver is involved,
so this is the reference for [`optimal_clearing`](@ref). For `:weight`, values within
`1e-9` (relative) of the optimum count as optimal when the weights are floating point,
and must be equal otherwise.

Pools of more than `maxpairs` pairs, or more than `maxpackings` packings enumerated,
throw an `ArgumentError`.

# Examples

```jldoctest
julia> C = [0 1 1; 1 0 1; 1 1 0];

julia> r = maximum_clearings(C; maxcycle = 2);   # three ways to match 2 of 3 pairs

julia> r.objective, r.clearings
(2, [[[1, 2]], [[1, 3]], [[2, 3]]])
```
"""
function maximum_clearings(compat; maxcycle, objective::Symbol = :cardinality,
                           maxpairs::Integer = 20, maxpackings::Integer = 10^7)
    A = _compat(compat)
    n = size(A, 1)
    n <= maxpairs || throw(ArgumentError(
        "maximum_clearings enumerates every packing; $n pairs is above maxpairs = $maxpairs"))
    objective in (:cardinality, :weight) || throw(ArgumentError(
        "objective must be :cardinality or :weight; got :$objective"))
    L = maxcycle === nothing ? n : _check_maxcycle(maxcycle, n)
    cyc = n >= 2 ? cycles(A; maxcycle = max(L, 2)) : Vector{Vector{Int}}()
    V = _valtype(A, objective)
    vals = V[objective === :cardinality ? length(c) : cycle_weight(A, c) for c in cyc]
    bystart = [Int[] for _ in 1:n]
    for (k, c) in enumerate(cyc)
        push!(bystart[c[1]], k)
    end
    close_(a, b) = V <: AbstractFloat ? isapprox(a, b; rtol = 1e-9) : a == b
    best = Ref(zero(V))
    found = Vector{Vector{Int}}[]
    count = Ref(0)
    used = falses(n)
    chosen = Int[]
    function rec(v, val)
        while v <= n && used[v]
            v += 1
        end
        if v > n
            count[] += 1
            count[] <= maxpackings || throw(ArgumentError(
                "more than $maxpackings packings: the pool is too large to enumerate"))
            if val > best[] && !close_(val, best[])
                best[] = val
                empty!(found)
            end
            close_(val, best[]) && push!(found, [cyc[k] for k in sort(chosen)])
            return
        end
        rec(v + 1, val)                                  # v unmatched
        for k in bystart[v]
            c = cyc[k]
            any(u -> used[u], c) && continue
            for u in c
                used[u] = true
            end
            push!(chosen, k)
            rec(v + 1, val + vals[k])
            pop!(chosen)
            for u in c
                used[u] = false
            end
        end
    end
    rec(1, zero(V))
    # Clearings found before the optimum was reached were discarded; keep the optimum's.
    filter!(cl -> close_(sum((vals[findfirst(==(c), cyc)] for c in cl); init = zero(V)), best[]), found)
    return (; objective = best[], clearings = sort!(found))
end
