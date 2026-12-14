"""
    ExchangeClearing

Optimal clearing of exchange pools (kidney exchange, barter and credit rings): sets of
vertex-disjoint exchange cycles under a cycle-length cap, found by integer programming
through JuMP (HiGHS by default), and seeded synthetic pool generators.

Pre-release: the API will change.
"""
module ExchangeClearing

using JuMP
using HiGHS
using Random
using SparseArrays

end # module ExchangeClearing
