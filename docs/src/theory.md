# Theory

Every formulation the code relies on, with a reference. Throughout, `compat` is the
``n × n`` matrix ``A`` with ``A_{ij} > 0`` when the donor of pair ``i`` can give to the
patient of pair ``j`` (the edge ``i → j``), and a zero diagonal.

## Clearings are permutations

A clearing is a set of vertex-disjoint directed cycles of length at least 2. Mapping
each matched pair to its successor in its cycle and each unmatched pair to itself gives
a permutation ``σ`` with ``A_{iσ(i)} > 0`` whenever ``σ(i) ≠ i``; conversely the cycles
of such a permutation (its fixed points dropped) form a clearing. Under a cap ``L``,
every cycle of ``σ`` has length at most ``L``. The tests enumerate clearings this way,
independently of the code.

## Enumerating cycles

`cycles` lists each simple cycle once, from its smallest pair ``s``: a depth-first
search from ``s`` through pairs larger than ``s``, of depth at most ``L``, records a
cycle whenever the current pair has an edge back to ``s``. A cycle ``(i_1, …, i_k)``
with ``i_1`` smallest is found exactly once, along its own edge order. On the complete
digraph there are ``n!/((n-k)!\,k)`` cycles of length ``k``.

## Capped clearing: the cycle formulation

With ``𝒞_L`` the cycles of length at most ``L`` and ``v_c`` the value of cycle ``c``
(its length for `:cardinality`; the sum of its edge weights for `:weight`):

```math
\max \sum_{c ∈ 𝒞_L} v_c x_c
\quad\text{s.t.}\quad \sum_{c ∋ i} x_c ≤ 1 \;\; (i = 1, …, n), \qquad x_c ∈ \{0, 1\}
```

(Roth, Sönmez & Ünver 2007; Abraham, Blum & Sandholm 2007). Clearing is NP-hard for
``L ≥ 3`` (Abraham, Blum & Sandholm 2007), solvable in polynomial time for ``L = 2``
(it is then a maximum-weight matching on the reciprocated pairs, the 2-cycle ``\{i, j\}``
weighing ``A_{ij} + A_{ji}``) and for ``L = ∞``.

## Uncapped clearing: an assignment

Without a cap, a clearing is any permutation supported on ``I + A`` (above), so
optimal clearing is a maximum-weight assignment: binary ``y_{ij}`` for the edges and
``u_i`` for "unmatched",

```math
\max \sum_{(i,j)} w_{ij} y_{ij}
\quad\text{s.t.}\quad u_i + \sum_j y_{ij} = 1, \quad u_j + \sum_i y_{ij} = 1,
```

with ``w_{ij} = 1`` for `:cardinality` and ``A_{ij}`` for `:weight`. This is a bipartite
perfect-matching problem (row copy ``i`` to column copy ``j``, the diagonal being the
``u_i``), whose constraint matrix is totally unimodular, so the LP relaxation is
integral (see also Benedek et al. 2023).

## Ties

Optimal clearings are often not unique. With `tiebreak = :lexicographic`, the result is
the optimal clearing whose sorted list of cycles is lexicographically smallest, found
greedily: add the constraint that the objective is optimal, then go through the cycles
in lexicographic order, fixing ``x_c = 1`` when the constrained model stays feasible
(and fixing every cycle sharing a pair with ``c`` to 0), else ``x_c = 0``. The first
cycle kept is the smallest cycle in any optimal clearing, which is the first entry of
the lexicographically smallest one; by induction each kept cycle is the next entry, and
when every cycle is decided the kept set is itself an optimal clearing. The result does
not depend on the solver.

## Synthetic pools

[`saidman_pool`](@ref) is the generator of Saidman et al. (2006), first simulation (one
unrelated donor per patient). For each pair it draws the patient's and the donor's ABO
types, the patient's PRA band (low < 10%, medium 10–80%, high > 80%) and sex, and
whether the donor is the spouse. A crossmatch is positive with probability 0.05, 0.45 or
0.90 by PRA band; for a female patient and her husband the probability of a negative
crossmatch is 0.75 times that, since pregnancy can sensitise a woman to her husband's
antigens. The pair joins the pool if ABO incompatible or crossmatch positive, and pairs
are drawn until there are ``n``. An edge ``i → j`` needs ABO compatibility of donor
``i`` with patient ``j`` and a negative crossmatch, drawn afresh with the random-donor
probability of ``j``'s band.

The frequencies in [`SAIDMAN_2006`](@ref) are those of the paper's Table 5 (OPTN/SRTR
2003 Annual Report, 1993–2002) and the crossmatch probabilities those of its Methods.
The paper does not tabulate the donors' ABO types; the patients' distribution is used.
The test suite checks the result against the paper's own simulation output (for
``n = 25``, over the paper's 500 pools): the patient–donor ABO and PRA–donor ABO
compositions of the pools (Tables 6 and 8), the number of pairs drawn per pool
(Methods: 48 on average) and the mean number of patients matched by two-way, two- and
three-way and unrestricted exchanges (Table 6: 8.86, 11.27, 11.99) all agree within
sampling error.

## References


* A. E. Roth, T. Sönmez, M. U. Ünver (2004). Kidney exchange. *Q. J. Econ.* 119(2),
  457–488.
* A. E. Roth, T. Sönmez, M. U. Ünver (2007). Efficient kidney exchange: coincidence of
  wants in markets with compatibility-based preferences. *Am. Econ. Rev.* 97(3),
  828–851.
* D. J. Abraham, A. Blum, T. Sandholm (2007). Clearing algorithms for barter exchange
  markets: enabling nationwide kidney exchanges. *ACM EC*, 295–304.
* M. Benedek et al. (2023). arXiv:2312.16653.
* S. L. Saidman, A. E. Roth, T. Sönmez, M. U. Ünver, F. L. Delmonico (2006). Increasing
  the opportunity of live kidney donation by matching for two- and three-way exchanges.
  *Transplantation* 81(5), 773–782. doi:10.1097/01.tp.0000195775.77081.25.
* Q. Huangfu, J. A. J. Hall (2018). Parallelizing the dual revised simplex method.
  *Math. Program. Comput.* 10(1), 119–142 (HiGHS).
