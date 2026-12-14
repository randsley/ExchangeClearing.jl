# ExchangeClearing.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://randsley.github.io/ExchangeClearing.jl/dev/)
[![Build Status](https://github.com/randsley/ExchangeClearing.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/randsley/ExchangeClearing.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

**Status: Pre-release: API will change.**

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
