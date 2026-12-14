# Input checks and the Pool wrapper.

"""
    validate_compatibility(compat) -> compat

Check that `compat` is a compatibility matrix this package accepts and return it
unchanged. `compat[i, j] > 0` means the donor of pair `i` can give to the patient of pair
`j` (the edge `i → j`), with that weight. `compat` must be square with at least one
pair, with real, finite, non-negative entries (dense or sparse) and a zero diagonal (a
pair's own donor is incompatible with its patient, which is why it is in the pool).
Throws an `ArgumentError` naming the first offending entry.

# Examples

```jldoctest
julia> validate_compatibility([0 1; 1 0])
2×2 Matrix{Int64}:
 0  1
 1  0

julia> validate_compatibility([1 1; 1 0])
ERROR: ArgumentError: compat[1, 1] = 1: the diagonal must be zero (a pair is not compatible with itself)
[...]
```
"""
function validate_compatibility(compat::AbstractMatrix{<:Real})
    Base.require_one_based_indexing(compat)
    m, n = size(compat)
    m == n || throw(ArgumentError("compat must be square; got a $m×$n matrix"))
    n >= 1 || throw(ArgumentError("compat must have at least one pair; got a 0×0 matrix"))
    for j in 1:n, i in 1:n
        a = compat[i, j]
        (isfinite(a) && a >= 0) || throw(ArgumentError(
            "compat[$i, $j] = $a: entries must be finite and non-negative"))
        i == j && !iszero(a) && throw(ArgumentError(
            "compat[$i, $i] = $a: the diagonal must be zero (a pair is not compatible with itself)"))
    end
    return compat
end
validate_compatibility(compat::AbstractMatrix) =
    throw(ArgumentError("compat must have real entries; got element type $(eltype(compat))"))
validate_compatibility(compat) =
    throw(ArgumentError("compat must be a matrix; got $(typeof(compat))"))

"""
    Pool(compat; pair_ids = 1:n, attributes = (;), provenance = (;))

An exchange pool: the compatibility matrix (see [`validate_compatibility`](@ref)), an
identifier per pair, per-pair `attributes` (a `NamedTuple` of vectors of length `n`, for
example blood types) and `provenance` (a `NamedTuple`: source, generator, parameters,
seed, version, licence). Every function taking a compatibility matrix also takes a
`Pool`.

# Examples

```jldoctest
julia> p = Pool([0 1; 1 0]; pair_ids = ["a", "b"], attributes = (blood = ['O', 'A'],))
Pool(2 pairs, 2 compatibilities)
```
"""
struct Pool{T <: AbstractMatrix{<:Real}, I, A <: NamedTuple, P <: NamedTuple}
    compat::T
    pair_ids::I
    attributes::A
    provenance::P
end

function Pool(compat::AbstractMatrix; pair_ids = nothing, attributes::NamedTuple = (;),
              provenance::NamedTuple = (;))
    validate_compatibility(compat)
    n = size(compat, 1)
    ids = pair_ids === nothing ? (1:n) : pair_ids
    length(ids) == n || throw(ArgumentError("pair_ids has $(length(ids)) entries for $n pairs"))
    allunique(ids) || throw(ArgumentError("pair_ids must be unique"))
    for (k, v) in pairs(attributes)
        length(v) == n || throw(ArgumentError(
            "attribute $k has $(length(v)) entries for $n pairs"))
    end
    return Pool(compat, ids, attributes, provenance)
end

Base.size(p::Pool) = (size(p.compat, 1),)

function Base.show(io::IO, p::Pool)
    print(io, "Pool(", size(p.compat, 1), " pairs, ", count(!iszero, p.compat), " compatibilities)")
end

_compat(p::Pool) = p.compat
_compat(c::AbstractMatrix) = validate_compatibility(c)
_compat(x) = validate_compatibility(x)

# Successor lists of the edges i → j, in increasing j.
function _successors(compat::AbstractMatrix)
    n = size(compat, 1)
    return [[j for j in 1:n if !iszero(compat[i, j])] for i in 1:n]
end

function _successors(compat::SparseMatrixCSC)
    n = size(compat, 1)
    out = [Int[] for _ in 1:n]
    rows, vals = rowvals(compat), nonzeros(compat)
    for j in 1:n, k in nzrange(compat, j)
        iszero(vals[k]) || push!(out[rows[k]], j)
    end
    return out
end
