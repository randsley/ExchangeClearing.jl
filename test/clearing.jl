@testset "validation and Pool" begin
    @test_throws "must be square" validate_compatibility([0 1 0; 1 0 0])
    @test_throws "diagonal must be zero" validate_compatibility([1 0; 0 0])
    @test_throws "non-negative" validate_compatibility([0 -1; 1 0])
    @test_throws "real entries" validate_compatibility([0 im; 1 0])
    @test_throws "at least one pair" validate_compatibility(zeros(0, 0))
    @test validate_compatibility(sparse([0 1; 1 0])) isa SparseMatrixCSC
    p = Pool([0 1; 1 0]; pair_ids = [:a, :b], attributes = (blood = ['O', 'A'],),
             provenance = (source = "test",))
    @test p.pair_ids == [:a, :b] && p.provenance.source == "test"
    @test_throws "2 entries for 3 pairs" Pool(zeros(Int, 3, 3); pair_ids = [1, 2])
    @test_throws "unique" Pool(zeros(Int, 2, 2); pair_ids = [1, 1])
    @test_throws "attribute blood" Pool(zeros(Int, 2, 2); attributes = (blood = ['O'],))
    @test optimal_clearing(p; maxcycle = 2).cycles == [[1, 2]]
end

@testset "cycles" begin
    rng = Xoshiro(1)
    for trial in 1:30, cap in 2:6
        n = rand(rng, 2:8)
        A = rand_pool(rng, n; p = rand(rng, (0.2, 0.4, 0.7)))
        cyc = cycles(A; maxcycle = cap)
        @test issorted(cyc) && allunique(cyc)
        @test all(c -> c[1] == minimum(c) && 2 <= length(c) <= cap && allunique(c), cyc)
        @test all(c -> all(t -> A[c[t], c[mod1(t + 1, length(c))]] > 0, eachindex(c)), cyc)
        @test sum(length, cyc; init = 0) == ref_cycle_count(A, cap)
    end
    # Complete digraph: Σ_{k=2}^{L} n!/((n−k)!·k) cycles.
    for n in 2:7, L in 2:n
        K = [Int(i != j) for i in 1:n, j in 1:n]
        @test length(cycles(K; maxcycle = L)) ==
              sum(factorial(n) ÷ (factorial(n - k) * k) for k in 2:L)
    end
    @test cycles(sparse([0 1; 1 0]); maxcycle = 2) == [[1, 2]]
    @test cycles([0 1; 1 0]; maxcycle = 10) == [[1, 2]]      # cap above n is n
    @test_throws "at least 2" cycles([0 1; 1 0]; maxcycle = 1)
    @test_throws "integer" cycles([0 1; 1 0]; maxcycle = 2.5)
    @test_throws "more than 3 cycles" cycles(ones(Int, 4, 4) - I; maxcycle = 3, maxcycles = 3)
    @test_throws UndefKeywordError cycles([0 1; 1 0])
    @test cycle_weight([0 2; 5 0], [1, 2]) == 7
    @test_throws "not an edge" cycle_weight([0 1 0; 0 0 1; 0 0 0], [1, 2, 3])
end

@testset "optimal clearing against enumeration" begin
    rng = Xoshiro(2)
    for trial in 1:40
        n = rand(rng, 2:7)
        wmax = rand(rng, (1, 5))
        A = rand_pool(rng, n; p = rand(rng, (0.3, 0.5)), wmax)
        for cap in (2, 3, n), objective in (:cardinality, :weight)
            best, opt = ref_clearings(A, cap, objective)
            mc = maximum_clearings(A; maxcycle = cap, objective)
            @test mc.objective == best
            @test mc.clearings == opt
            c = optimal_clearing(A; maxcycle = cap, objective)
            @test c.optimal && c.objective == best && c.gap == 0
            @test c.cycles in opt
            @test c.matched == [any(v in cy for cy in c.cycles) for v in 1:n]
            lex = optimal_clearing(A; maxcycle = cap, objective, tiebreak = :lexicographic)
            @test lex.cycles == first(opt) && lex.objective == best
        end
        # Uncapped equals maxcycle = n.
        for objective in (:cardinality, :weight)
            u = optimal_clearing(A; maxcycle = nothing, objective)
            best, opt = ref_clearings(A, n, objective)
            @test u.optimal && u.objective == best && u.cycles in opt
            @test u.maxcycle === nothing
            @test maximum_clearings(A; maxcycle = nothing, objective).clearings == opt
        end
    end
end

@testset "maxcycle = 2 is matching on reciprocated pairs" begin
    rng = Xoshiro(3)
    for trial in 1:20
        A = rand_pool(rng, rand(rng, 4:10); p = 0.5, wmax = 4)
        @test optimal_clearing(A; maxcycle = 2, objective = :weight).objective == ref_matching(A)
        B = Int.(A .> 0)
        @test optimal_clearing(B; maxcycle = 2).objective == ref_matching(B)
    end
end

@testset "floating-point weights" begin
    rng = Xoshiro(4)
    for trial in 1:10
        A = [i != j && rand(rng) < 0.5 ? rand(rng) : 0.0 for i in 1:6, j in 1:6]
        best, opt = ref_clearings(A, 3, :weight)
        c = optimal_clearing(A; maxcycle = 3, objective = :weight)
        @test c.objective ≈ best
        @test maximum_clearings(A; maxcycle = 3, objective = :weight).objective ≈ best
        @test optimal_clearing(A; maxcycle = 3, objective = :weight,
                               tiebreak = :lexicographic).cycles == first(opt)
    end
end

@testset "reproducibility and refusals" begin
    rng = Xoshiro(5)
    A = rand_pool(rng, 60; p = 0.06)
    a = optimal_clearing(A; maxcycle = 3)
    b = optimal_clearing(A; maxcycle = 3)
    @test a.cycles == b.cycles
    @test optimal_clearing(A; maxcycle = 3, tiebreak = :lexicographic).cycles ==
          optimal_clearing(A; maxcycle = 3, tiebreak = :lexicographic, seed = 99).cycles
    @test_throws UndefKeywordError optimal_clearing(A)
    @test_throws "objective must be" optimal_clearing(A; maxcycle = 3, objective = :lives)
    @test_throws "needs a cycle cap" optimal_clearing(A; maxcycle = nothing, tiebreak = :lexicographic)
    @test_throws "time_limit must be positive" optimal_clearing(A; maxcycle = 3, time_limit = 0)
    @test_throws "maxpairs" maximum_clearings(zeros(Int, 21, 21); maxcycle = 2)
    big = rand_pool(Xoshiro(6), 250; p = 0.06)
    @test_throws ArgumentError optimal_clearing(big; maxcycle = 4, time_limit = 1e-6)
    e = optimal_clearing([0 0; 0 0]; maxcycle = 2)
    @test isempty(e.cycles) && e.objective == 0 && e.optimal
    @test optimal_clearing([0;;]; maxcycle = nothing).objective == 0
    @test maximum_clearings([0;;]; maxcycle = nothing).clearings == [Vector{Int}[]]
end
