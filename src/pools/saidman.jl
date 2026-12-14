# The pool generator of Saidman et al. (2006).

const _SAIDMAN_SOURCE =
    "Saidman SL, Roth AE, Sönmez T, Ünver MU, Delmonico FL (2006). Increasing the " *
    "opportunity of live kidney donation by matching for two- and three-way exchanges. " *
    "Transplantation 81(5):773-782. doi:10.1097/01.tp.0000195775.77081.25. Table 5 and " *
    "Methods, 'Simulation With OPTN/SRTR Patient Data' (p. 774-775)."

"""
    SAIDMAN_2006

The parameters of the first OPTN/SRTR simulation of Saidman et al. (2006), as a
`NamedTuple` (probabilities, not percentages):

* `patient_blood`: patient ABO type, `(O = 0.4814, A = 0.3373, B = 0.1428, AB = 0.0385)`
  (Table 5).
* `donor_blood`: donor ABO type. The paper does not tabulate it; the patient
  distribution is used, which reproduces the paper's own pool compositions (Table 6)
  and the number of pairs drawn per pool (Methods); both are checked in the tests.
* `female`: probability the patient is female, `0.4090` (Table 5).
* `spouse`: probability the (unrelated) donor is the patient's spouse, `0.4897`
  (Table 5).
* `pra`: patient PRA band, `(low = 0.7019, medium = 0.2000, high = 0.0981)` (Table 5).
* `crossmatch`: probability of a positive crossmatch with a random donor, by PRA band,
  `(low = 0.05, medium = 0.45, high = 0.90)` (Methods).
* `spouse_negative_factor`: for a female patient and her husband, the probability of a
  negative crossmatch is this factor times that with a random donor, `0.75`
  (Methods: PRA* = 100 − 0.75(100 − PRA)).
* `source`: the citation.
"""
const SAIDMAN_2006 = (
    patient_blood = (O = 0.4814, A = 0.3373, B = 0.1428, AB = 0.0385),
    donor_blood = (O = 0.4814, A = 0.3373, B = 0.1428, AB = 0.0385),
    female = 0.4090,
    spouse = 0.4897,
    pra = (low = 0.7019, medium = 0.2000, high = 0.0981),
    crossmatch = (low = 0.05, medium = 0.45, high = 0.90),
    spouse_negative_factor = 0.75,
    source = _SAIDMAN_SOURCE,
)

# ABO compatibility of a donor with a patient (red-cell compatibility: O gives to all,
# A to A and AB, B to B and AB, AB to AB).
_abo_compatible(donor::Symbol, patient::Symbol) =
    donor === :O || patient === :AB || donor === patient

function _draw(rng, probs::NamedTuple)
    u = rand(rng)
    acc = 0.0
    ks = keys(probs)
    for k in ks
        acc += probs[k]
        u < acc && return k
    end
    return last(ks)        # rounding: the probabilities sum to 1 within 1e-12
end

function _check_probs(name, probs::NamedTuple)
    all(p -> p isa Real && 0 <= p <= 1, values(probs)) ||
        throw(ArgumentError("params.$name: every probability must lie in [0, 1]"))
    abs(sum(values(probs)) - 1) <= 1e-9 ||
        throw(ArgumentError("params.$name sums to $(sum(values(probs))), not 1"))
    return nothing
end

function _check_saidman(params)
    for k in (:patient_blood, :donor_blood, :female, :spouse, :pra, :crossmatch,
              :spouse_negative_factor, :source)
        haskey(params, k) || throw(ArgumentError("params has no field $k"))
    end
    keys(params.patient_blood) == keys(params.donor_blood) == (:O, :A, :B, :AB) ||
        throw(ArgumentError("blood type distributions must have keys (O, A, B, AB)"))
    keys(params.pra) == keys(params.crossmatch) == (:low, :medium, :high) ||
        throw(ArgumentError("pra and crossmatch must have keys (low, medium, high)"))
    _check_probs(:patient_blood, params.patient_blood)
    _check_probs(:donor_blood, params.donor_blood)
    _check_probs(:pra, params.pra)
    for (k, p) in pairs((female = params.female, spouse = params.spouse,
                         spouse_negative_factor = params.spouse_negative_factor))
        (p isa Real && 0 <= p <= 1) || throw(ArgumentError("params.$k must lie in [0, 1]; got $p"))
    end
    all(p -> 0 <= p <= 1, values(params.crossmatch)) ||
        throw(ArgumentError("params.crossmatch: probabilities must lie in [0, 1]"))
    return nothing
end

# One patient–donor pair, and whether it is incompatible.
function _draw_pair(rng, params)
    patient = _draw(rng, params.patient_blood)
    donor = _draw(rng, params.donor_blood)
    pra = _draw(rng, params.pra)
    female = rand(rng) < params.female
    spouse = rand(rng) < params.spouse
    pxm = params.crossmatch[pra]
    female && spouse && (pxm = 1 - params.spouse_negative_factor * (1 - pxm))
    positive_xm = rand(rng) < pxm
    incompatible = !_abo_compatible(donor, patient) || positive_xm
    return (; patient, donor, pra, female, spouse, incompatible)
end

"""
    saidman_pool(n; seed, params = SAIDMAN_2006) -> Pool

A synthetic pool of `n` incompatible patient–donor pairs from the generator of Saidman
et al. (2006) (their first OPTN/SRTR simulation: one unrelated donor per patient), with
the parameters [`SAIDMAN_2006`](@ref) unless `params` gives others (same fields).

Pairs are drawn independently: patient and donor ABO types, the patient's PRA band and
sex, and whether the donor is the spouse. A positive crossmatch has the probability of
the patient's PRA band, raised for a female patient and her husband as in the paper. A
pair enters the pool if it is incompatible (ABO or positive crossmatch); pairs are drawn
until there are `n`. Then for each ordered pair `i ≠ j`, `compat[i, j] = 1` if the
donor of `i` is ABO compatible with the patient of `j` and an independent crossmatch
with the random-donor probability of patient `j`'s PRA band is negative.

All randomness comes from one `Random.Xoshiro(seed)` stream, in a fixed order (pairs,
then edges row by row), so the pool depends only on `n`, `seed` and `params`. `seed`
must be given.

The pool's `attributes` hold `patient_blood`, `donor_blood`, `pra`, `female` and
`spouse` per pair; its `provenance` the generator, `source`, `params`, `seed`, the
number of pairs drawn (`ndrawn`) and the package version.

This is a model of a pool for simulation; it describes no real patients.

# Examples

```jldoctest
julia> p = saidman_pool(25; seed = 1);

julia> size(p.compat), p.provenance.seed
((25, 25), 1)

julia> saidman_pool(25; seed = 1).compat == p.compat
true
```
"""
function saidman_pool(n::Integer; seed::Integer, params::NamedTuple = SAIDMAN_2006)
    n >= 1 || throw(ArgumentError("n must be at least 1; got $n"))
    _check_saidman(params)
    rng = Random.Xoshiro(seed)
    pairs_ = NamedTuple[]
    ndrawn = 0
    while length(pairs_) < n
        pr = _draw_pair(rng, params)
        ndrawn += 1
        pr.incompatible && push!(pairs_, pr)
        ndrawn < 10_000 * n || throw(ArgumentError(
            "params give almost no incompatible pairs: $(length(pairs_)) in $ndrawn draws"))
    end
    compat = zeros(Int, n, n)
    for i in 1:n, j in 1:n
        i == j && continue
        ok = _abo_compatible(pairs_[i].donor, pairs_[j].patient)
        neg = rand(rng) >= params.crossmatch[pairs_[j].pra]   # drawn for every (i, j)
        compat[i, j] = ok && neg ? 1 : 0
    end
    attributes = (patient_blood = [p.patient for p in pairs_],
                  donor_blood = [p.donor for p in pairs_],
                  pra = [p.pra for p in pairs_],
                  female = [p.female for p in pairs_],
                  spouse = [p.spouse for p in pairs_])
    provenance = (generator = "saidman_pool", source = params.source, params, seed = Int(seed),
                  ndrawn, package = "ExchangeClearing.jl", version = string(pkgversion(@__MODULE__)))
    return Pool(compat; attributes, provenance)
end
