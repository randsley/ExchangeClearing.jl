# ExchangeClearing.jl

*Early release (0.x): the API may change between minor versions.*

ExchangeClearing.jl clears exchange pools. Vertex `i` is an incompatible
patient–donor pair (or a trader); `compat[i, j] > 0` means the donor of `i` can give to
the patient of `j`. A clearing is a set of vertex-disjoint directed cycles, each of
length at most a cap, chosen to maximise the number of matched pairs or the total
weight, by integer programming through [JuMP](https://jump.dev) with
[HiGHS](https://highs.dev) by default.

It is the clearing baseline for
[PermanentalNetworks.jl](https://github.com/randsley/PermanentalNetworks.jl). It is not
a clinical allocation tool.
