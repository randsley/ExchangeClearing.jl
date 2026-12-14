# Independent references: plain enumeration of permutations, no package code.

function all_perms(n::Int)
    n == 0 && return [Int[]]
    out = Vector{Vector{Int}}()
    for p in all_perms(n - 1), k in 1:n
        q = copy(p)
        insert!(q, k, n)
        push!(out, q)
    end
    return out
end

# The cycles of a permutation (fixed points dropped), each from its smallest element.
function perm_cycles(σ)
    n = length(σ)
    seen = falses(n)
    cyc = Vector{Vector{Int}}()
    for s in 1:n
        (seen[s] || σ[s] == s) && continue
        c = Int[]
        v = s
        while !seen[v]
            push!(c, v)
            seen[v] = true
            v = σ[v]
        end
        push!(cyc, c)
    end
    return sort!(cyc)
end

# Every clearing is a permutation whose moved points use edges; its value is the
# number of moved points or the sum of the edge weights used.
function ref_clearings(A, cap, objective)
    n = size(A, 1)
    T = objective === :cardinality ? Int : promote_type(eltype(A), Int)
    best = nothing
    opt = Vector{Vector{Vector{Int}}}()
    for σ in all_perms(n)
        all(i -> σ[i] == i || A[i, σ[i]] > 0, 1:n) || continue
        cyc = perm_cycles(σ)
        all(c -> length(c) <= cap, cyc) || continue
        v = objective === :cardinality ? count(i -> σ[i] != i, 1:n) :
            sum((A[i, σ[i]] for i in 1:n if σ[i] != i); init = zero(T))
        if best === nothing || (v > best && !(v ≈ best))
            best = v
            empty!(opt)
        end
        v ≈ best && push!(opt, cyc)
    end
    return best, sort!(opt)
end

# Count simple cycles of length 2..cap: closed walks on distinct vertices, by brute
# force over ordered tuples, each cycle counted k times (once per starting vertex).
function ref_cycle_count(A, cap)
    n = size(A, 1)
    total = 0
    function rec(path)
        k = length(path)
        if k >= 2 && A[path[end], path[1]] > 0
            total += 1
        end
        k < cap || return
        for w in 1:n
            (w in path || A[path[end], w] == 0) && continue
            rec([path; w])
        end
    end
    for s in 1:n
        rec([s])
    end
    return total   # Σ_k k · (number of k-cycles)
end

rand_pool(rng, n; p = 0.35, wmax = 1) =
    [i != j && rand(rng) < p ? rand(rng, 1:wmax) : 0 for i in 1:n, j in 1:n]

# Maximum-weight matching on the reciprocated pairs (weight A_ij + A_ji), by recursion.
function ref_matching(A)
    n = size(A, 1)
    function rec(free)
        isempty(free) && return 0
        u, rest = free[1], free[2:end]
        best = rec(rest)
        for v in rest
            A[u, v] > 0 && A[v, u] > 0 &&
                (best = max(best, A[u, v] + A[v, u] + rec(filter(!=(v), rest))))
        end
        return best
    end
    return rec(collect(1:n))
end
