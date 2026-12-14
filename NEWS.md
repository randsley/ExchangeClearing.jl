# News

## Unreleased

### New

* **Synthetic pools (Phase 3).** `saidman_pool(n; seed, params = SAIDMAN_2006)`: the
  pool generator of Saidman et al. (2006), with the parameters of the paper's Table 5
  and Methods in `SAIDMAN_2006`. Attributes per pair (ABO types, PRA band, sex, spousal
  donor) and provenance (source, parameters, seed, pairs drawn). Tested against the
  paper's own simulation output (Tables 6 and 8).
* `optimal_clearing` builds its objective in linear time (`@expression`), which matters
  for pools with thousands of candidate cycles.
* **Optimal clearing (Phase 2).** `optimal_clearing(compat; maxcycle, objective)` →
  `Clearing`: the cycle formulation under a cap, or an assignment without one
  (`maxcycle = nothing`), through JuMP with HiGHS by default (any JuMP optimizer).
  Records the termination status, bound, gap, solver and solve time; a clearing not
  proved optimal throws unless `allow_suboptimal = true`. `tiebreak = :lexicographic`
  returns the lexicographically smallest optimal clearing, independent of the solver.
  `maximum_clearings` enumerates every optimal clearing of a small pool, with no
  solver.
* **Pools and cycles (Phase 1).** `validate_compatibility`, `Pool` (pair identifiers,
  attributes, provenance), `cycles(compat; maxcycle)` (each simple cycle once, from its
  smallest pair) and `cycle_weight` (the sum of the edge weights).
* Package skeleton: project layout, JuMP and HiGHS dependencies, tests with Aqua and
  JET, Documenter set-up and CI on Linux, macOS and Windows for the Julia LTS and
  current release; implementation plan in `dev/plans/implementation.md`.

### Differences from the implementation plan

* `maxcycle` is a required keyword (`nothing` for no cap), so no cap is assumed.
* `cycles` returns the vertex lists only; `cycle_weight` gives a cycle's weight, fixed
  as the sum of its edge weights (the plan left sum or product open).
* Tie-breaking between optimal clearings: the default, `tiebreak = :solver`, returns the
  solver's optimum, reproducible for the same inputs, settings and solver version
  (HiGHS runs silently with `random_seed = seed`). The canonical rule (the
  lexicographically smallest sorted cycle list) is `tiebreak = :lexicographic`, opt-in
  because it costs up to one solve per candidate cycle. The plan made the canonical rule
  the default.
* The uncapped assignment is solved with binary variables rather than as an LP: the
  constraint matrix is totally unimodular, so it solves at the root either way, and no
  rounding of a non-vertex LP solution can arise.
* The donors' ABO distribution is not tabulated in Saidman et al. (2006);
  `SAIDMAN_2006.donor_blood` is the patients' distribution, and the tests check that it
  reproduces the paper's pool compositions and matching results.
* A pool with no cycle under the cap is cleared to nothing without calling the solver
  (solvers reject models with no variables).
