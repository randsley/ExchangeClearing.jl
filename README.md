# ExchangeClearing.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://randsley.github.io/ExchangeClearing.jl/dev/)
[![Build Status](https://github.com/randsley/ExchangeClearing.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/randsley/ExchangeClearing.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

**Status:** early release (0.x); the API may change between minor versions.

ExchangeClearing.jl clears exchange pools. Given a directed compatibility graph on
incompatible patient–donor pairs (kidney exchange) or on traders (barter and credit
rings), it finds an optimal set of vertex-disjoint exchange cycles, each no longer
than a chosen cap, by integer programming through
[JuMP](https://jump.dev) with [HiGHS](https://highs.dev) as the default solver (any
JuMP-compatible solver can be passed in). It also generates seeded synthetic pools,
starting with the generator of Saidman et al. (2006). Every clearing records the
solver's status, bound and gap, and a clearing not proved optimal is never reported
as optimal. It is the clearing baseline for
[PermanentalNetworks.jl](https://github.com/randsley/PermanentalNetworks.jl), and is
not a clinical allocation tool.

## Installation

```julia
julia> using Pkg; Pkg.add("ExchangeClearing")
```

## Example

`compat[i, j] > 0` means that the donor of pair `i` can give to the patient of pair `j`.

```julia
julia> using ExchangeClearing

julia> compat = [0 1 0 0; 1 0 1 0; 0 0 0 1; 0 1 0 0];   # 1↔2 and 2→3→4→2

julia> cycles(compat; maxcycle = 3)
2-element Vector{Vector{Int64}}:
 [1, 2]
 [2, 3, 4]

julia> optimal_clearing(compat; maxcycle = 3)
Clearing(1 cycles, 3 of 4 pairs matched, objective = 3, optimal)

julia> saidman_pool(20; seed = 1)   # a synthetic kidney-exchange pool
Pool(20 pairs, 114 compatibilities)
```

See the [documentation](https://randsley.github.io/ExchangeClearing.jl/dev/) for the
theory and the full API.
