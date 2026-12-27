"""
    ExchangeClearing

Optimal clearing of exchange pools (kidney exchange, barter and credit rings): sets of
vertex-disjoint exchange cycles under a cycle-length cap, found by integer programming
through JuMP (HiGHS by default), and seeded synthetic pool generators.

Early release (0.x): the API may change between minor versions.
"""
module ExchangeClearing

using JuMP
using JuMP: MOI
using HiGHS
using Random
using SparseArrays

export validate_compatibility, Pool
export cycles, cycle_weight
export optimal_clearing, Clearing, maximum_clearings
export saidman_pool, SAIDMAN_2006

include("pools/pool.jl")
include("clearing/cycles.jl")
include("clearing/optimal.jl")
include("clearing/enumerate.jl")
include("pools/saidman.jl")

end # module ExchangeClearing
