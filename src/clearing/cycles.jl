# Enumeration of the simple directed cycles up to a length cap.

function _check_maxcycle(maxcycle, n)
    maxcycle isa Integer || throw(ArgumentError(
        "maxcycle must be an integer cycle-length cap (≥ 2), or nothing for no cap; got $(repr(maxcycle))"))
    maxcycle >= 2 || throw(ArgumentError("maxcycle must be at least 2; got $maxcycle"))
    return min(Int(maxcycle), n)
end

"""
    cycles(compat; maxcycle, maxcycles = 10^7) -> Vector{Vector{Int}}

Every simple directed cycle of `compat` (or a [`Pool`](@ref)) with between 2 and
`maxcycle` pairs, each listed once, starting from its smallest pair and following the
edges: `[i₁, i₂, …, i_k]` is the exchange `i₁ → i₂ → ⋯ → i_k → i₁`. The list is
sorted lexicographically. Found by depth-first search from each pair `s` through pairs
larger than `s` only, so each cycle is found exactly once, from its smallest pair.

More than `maxcycles` cycles throws an `ArgumentError` (the count grows quickly with the
cap and the density).

# Examples

```jldoctest
julia> C = [0 1 1; 1 0 1; 1 1 0];    # complete on 3 pairs

julia> cycles(C; maxcycle = 3)
5-element Vector{Vector{Int64}}:
 [1, 2]
 [1, 2, 3]
 [1, 3]
 [1, 3, 2]
 [2, 3]
```
"""
function cycles(compat; maxcycle, maxcycles::Integer = 10^7)
    A = _compat(compat)
    n = size(A, 1)
    L = _check_maxcycle(maxcycle, n)
    succ = _successors(A)
    out = Vector{Vector{Int}}()
    path = Int[]
    onpath = falses(n)
    for s in 1:n
        push!(path, s)
        onpath[s] = true
        _extend!(out, path, onpath, succ, s, L, maxcycles)
        onpath[s] = false
        pop!(path)
    end
    sort!(out)
    return out
end

function _extend!(out, path, onpath, succ, s, L, maxcycles)
    v = path[end]
    for w in succ[v]
        if w == s
            if length(path) >= 2
                length(out) < maxcycles || throw(ArgumentError(
                    "more than $maxcycles cycles of length ≤ $L: lower maxcycle or raise maxcycles"))
                push!(out, copy(path))
            end
        elseif w > s && !onpath[w] && length(path) < L
            push!(path, w)
            onpath[w] = true
            _extend!(out, path, onpath, succ, s, L, maxcycles)
            onpath[w] = false
            pop!(path)
        end
    end
    return nothing
end

"""
    cycle_weight(compat, c) -> Real

The weight of the cycle `c = [i₁, …, i_k]`: the sum of its edge weights
`compat[i₁, i₂] + ⋯ + compat[i_k, i₁]`. This is what `objective = :weight` maximises
(the usual convention in kidney exchange, where edge weights score transplants).

```jldoctest
julia> cycle_weight([0 2 0; 0 0 3; 1 0 0], [1, 2, 3])
6
```
"""
function cycle_weight(compat, c::AbstractVector{<:Integer})
    A = compat isa Pool ? compat.compat : compat
    k = length(c)
    k >= 2 || throw(ArgumentError("a cycle has at least 2 pairs; got $(repr(c))"))
    s = zero(promote_type(eltype(A), Int))
    for t in 1:k
        a = A[c[t], c[mod1(t + 1, k)]]
        iszero(a) && throw(ArgumentError(
            "$(c[t]) → $(c[mod1(t + 1, k)]) is not an edge, so $(repr(c)) is not a cycle"))
        s += a
    end
    return s
end
