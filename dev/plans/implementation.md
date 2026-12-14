# ExchangeClearing.jl — implementation plan

Work one phase at a time, committing straight to `main` (no feature branches);
commit and push only when asked. Where this plan and the code differ, note the
difference in the commit message and `NEWS.md`.

---

## Context

ExchangeClearing.jl clears exchange pools: given a directed compatibility graph on
incompatible patient–donor pairs (kidney exchange) or on traders (barter and credit
rings), it finds an optimal set of vertex-disjoint exchange cycles, each of length at
most a cap `maxcycle`, and generates synthetic pools with seeds.

It is the clearing baseline for PermanentalNetworks.jl
(github.com/randsley/PermanentalNetworks.jl), which reaches it through a weak
dependency and the extension `PermanentalNetworksExchangeClearingExt` (that package's
Phase 4). ExchangeClearing.jl must not depend on PermanentalNetworks.jl.

It is unrelated to Arslan & Omer's KidneyExchange.jl
(github.com/jeremyomer/KidneyExchange.jl), which is unregistered and therefore
cannot be a weak dependency of a registered package. Never use that name here.

**Terminology.** Vertex `i` is a pair (or trader). `compat[i, j] > 0` means the donor
of `i` can give to the patient of `j`: the edge `i → j`. A **cycle** `i₁ → i₂ → ⋯ →
i_k → i₁` is an exchange among `k` pairs; `k ≥ 2`. A **clearing** is a set of
vertex-disjoint cycles; its pairs are **matched**, the others **unmatched**.

## Ground rules (all phases)

1. **Dependencies.** Hard: `JuMP`, `HiGHS`, `Random`, `SparseArrays`. Nothing else
   without asking. Any JuMP-compatible optimizer can be passed in; HiGHS is the
   default.
2. **Inputs.** Accept any `AbstractMatrix{<:Real}` with non-negative, finite entries,
   dense or sparse, square, zero diagonal; validate with `ArgumentError`s naming the
   first offending entry.
3. **Honest results.** A clearing records the solver, its termination status, the
   objective, the best bound and the gap. A clearing not proved optimal is never
   returned as optimal: throw unless the caller passes `allow_suboptimal = true`, and
   then mark it.
4. **Determinism.** Same inputs, seed and solver settings give the same result on any
   thread count: HiGHS with a fixed `random_seed`; generators use one
   `Random.Xoshiro(seed)` stream per pool. A canonical choice among optimal clearings
   (the lexicographically smallest sorted cycle list, independent of the solver) is
   available as `tiebreak = :lexicographic` (opt-in: it costs extra solves; changed
   from the default in Phase 2, see `NEWS.md`).
5. **Provenance.** Every generated pool carries its generator, parameters (with their
   source), seed and package version.
6. **Quality gates.** `Pkg.test()` passes with Aqua and JET; documentation builds with
   Documenter and its doctests pass; CI on Linux, macOS and Windows for the Julia LTS
   and current release.
7. **Documentation.** Every exported function has a docstring with a `jldoctest`;
   `NEWS.md` is updated with every phase; every formulation is stated in
   `docs/src/theory.md` with a reference.
8. **Interpretation.** Nothing here is a clinical allocation tool. Docstrings never
   describe a clearing as a clinical recommendation or a priority for a patient.

---

## Phase 0 — Repository (done)

Package skeleton, MIT licence, `CITATION.cff`, README with scope and the status line
"Pre-release: API will change", tests with Aqua and JET, Documenter, CI.

## Phase 1 — Pools and cycles (release v0.1, done)

- `validate_compatibility(compat)`.
- `cycles(compat; maxcycle)`: every simple directed cycle of length `2 ≤ k ≤ maxcycle`,
  each once, listed from its smallest vertex (Johnson's algorithm with a depth cap,
  or depth-first search from each vertex over larger vertices only). Return the
  vertex lists and their weights (product or sum: see Phase 2's objective). Refuse,
  with an error naming the count reached, when the number of cycles exceeds
  `maxcycles` (default `10^7`).
- `Pool(compat; pair_ids, attributes, provenance)`: a light wrapper holding the
  matrix, identifiers and per-pair attributes (a `NamedTuple` of vectors).

**Acceptance.** Cycle counts against brute-force enumeration of vertex sequences on
random digraphs with n ≤ 9 and every cap; complete digraph counts
`Σ_{k=2}^{L} n!/((n−k)!·k)`.

## Phase 2 — Optimal clearing (release v0.2, done)

`optimal_clearing(compat; maxcycle, objective = :cardinality, optimizer =
HiGHS.Optimizer, time_limit = Inf, allow_suboptimal = false, seed = 0) -> Clearing`

- **Capped** (`maxcycle` an integer): the cycle formulation (Roth, Sönmez & Ünver
  2007; Abraham, Blum & Sandholm 2007): a binary variable per cycle of length
  ≤ `maxcycle`, each vertex in at most one chosen cycle, maximise the number of
  matched pairs (`:cardinality`) or the total edge weight (`:weight`).
- **Uncapped** (`maxcycle = nothing`): a maximum-weight assignment on the support of
  `I + A` (each vertex maps to itself, unmatched, or to a successor), whose LP
  relaxation is integral, solved as an LP; the cycles are read off the permutation.
- `Clearing` holds `cycles`, `matched::BitVector`, `objective`, `bound`, `gap`,
  `status` (the MOI termination status), `optimal::Bool`, `solver`, `solve_time`,
  `maxcycle` and the tie-breaking rule used.
- `maximum_clearings(compat; maxcycle)`: every optimal clearing, by enumeration, for
  pools up to about 20 pairs (refuse larger ones); used as the test reference and by
  PermanentalNetworks.jl's zero-temperature tests.

**Acceptance.** On random pools with n ≤ 12 the solver's optimum equals brute-force
enumeration over cycle packings for every cap; `maxcycle = 2` equals a maximum
matching on the reciprocated pairs; `maxcycle = n` equals the uncapped assignment;
the tie-breaking rule gives the same clearing across thread counts and repeated runs.

## Phase 3 — Synthetic pools (release v0.3, done)

`saidman_pool(n; seed, params = SAIDMAN_2006) -> Pool`: the generator of Saidman et
al. (2006), as used throughout the kidney-exchange literature. Patients and donors
are drawn with blood types, patient sex, spousal relationship and panel-reactive
antibody (PRA) level; a pair enters the pool only if it is incompatible (ABO or
positive crossmatch); `compat[i, j]` is drawn from ABO compatibility and the
patient's crossmatch probability. Attributes recorded per pair: blood types, PRA
band, sex, spousal donor.

- The parameter values (blood-type frequencies, PRA bands and their crossmatch
  probabilities, the female and spousal probabilities and the spousal PRA factor)
  must be taken from Saidman et al. (2006) itself and pinned in tests with the table
  they come from. Values quoted second-hand (for example in Dickerson, Procaccia &
  Sandholm) are a cross-check, not the source. If the paper cannot be read, stop and
  say so rather than guess.
- `params` is a `NamedTuple` so studies can vary it; the pool's provenance records
  the parameter set and its source.

**Acceptance.** Over many seeded pools, the empirical frequencies of blood types,
PRA bands and edges match the parameters within sampling error; the same seed gives
the same pool on any thread count.

## Phase 4 — Chains (release v0.4, only if asked)

Non-directed donors and chains (PICEF formulation, Dickerson et al. 2016) with a chain
cap. PermanentalNetworks.jl v0.4 rejects chains, so this phase waits for a request.

## Interface used by PermanentalNetworks.jl

The extension calls `optimal_clearing(compat; maxcycle)` and reads `matched`,
`cycles`, `optimal` and `status`; it calls `maximum_clearings` in tests and
`saidman_pool` from `experiments/`. Changes to these names or fields are breaking
for that package: record them in `NEWS.md`.

## Out of scope

Clinical allocation, priority or policy advice; real patient data; identification of
individuals.

## References

- Roth, Sönmez & Ünver (2004), Q. J. Econ. 119(2), 457–488.
- Roth, Sönmez & Ünver (2007), Am. Econ. Rev. 97(3), 828–851.
- Abraham, Blum & Sandholm (2007), ACM EC, 295–304.
- Saidman et al. (2006), Transplantation 81(5), 773–782.
- Dickerson, Manlove, Plaut, Sandholm & Trimble (2016), ACM EC, 25–42.
- Benedek et al. (2023), arXiv:2312.16653.
- Huangfu & Hall (2018), Math. Program. Comput. 10(1), 119–142 (HiGHS).
