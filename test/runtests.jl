using ExchangeClearing
using Test
using Aqua
using JET
using LinearAlgebra
using Random
using SparseArrays

include("helpers.jl")

@testset "ExchangeClearing.jl" begin

include("clearing.jl")
include("saidman.jl")

@testset "Code quality (Aqua.jl)" begin
    Aqua.test_all(ExchangeClearing)
end

@testset "Code linting (JET.jl)" begin
    JET.test_package(ExchangeClearing; target_modules = (ExchangeClearing,))
end

end
