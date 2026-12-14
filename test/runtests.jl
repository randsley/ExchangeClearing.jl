using ExchangeClearing
using Test
using Aqua
using JET

@testset "ExchangeClearing.jl" begin

@testset "loads" begin
    @test isdefined(ExchangeClearing, :JuMP)
    @test isdefined(ExchangeClearing, :HiGHS)
end

@testset "Code quality (Aqua.jl)" begin
    Aqua.test_all(ExchangeClearing)
end

@testset "Code linting (JET.jl)" begin
    JET.test_package(ExchangeClearing; target_modules = (ExchangeClearing,))
end

end
