# Saidman et al. (2006), Transplantation 81(5):773-782, doi:10.1097/01.tp.0000195775.77081.25.
# Values below are typed from the paper (Table 5, Methods p. 775, Tables 6 and 8).

using Statistics: mean, var

@testset "Saidman generator: parameters pinned to the paper" begin
    P = SAIDMAN_2006
    @test P.patient_blood == (O = 0.4814, A = 0.3373, B = 0.1428, AB = 0.0385)   # Table 5
    @test P.female == 0.4090                                                     # Table 5
    @test P.spouse == 0.4897                                                     # Table 5
    @test P.pra == (low = 0.7019, medium = 0.2000, high = 0.0981)                # Table 5
    @test P.crossmatch == (low = 0.05, medium = 0.45, high = 0.90)               # Methods
    @test P.spouse_negative_factor == 0.75                                       # Methods
    @test P.donor_blood == P.patient_blood     # not tabulated; checked against Table 6 below
    @test occursin("10.1097/01.tp.0000195775.77081.25", P.source)
end

@testset "Saidman generator: draws follow the parameters" begin
    P = SAIDMAN_2006
    rng = Xoshiro(71)
    N = 200_000
    d = [ExchangeClearing._draw_pair(rng, P) for _ in 1:N]
    within(k, p) = abs(k / N - p) <= 5 * sqrt(p * (1 - p) / N)
    for b in (:O, :A, :B, :AB)
        @test within(count(x -> x.patient === b, d), P.patient_blood[b])
        @test within(count(x -> x.donor === b, d), P.donor_blood[b])
    end
    for r in (:low, :medium, :high)
        @test within(count(x -> x.pra === r, d), P.pra[r])
    end
    @test within(count(x -> x.female, d), P.female)
    @test within(count(x -> x.spouse, d), P.spouse)
    # Crossmatch among ABO-compatible pairs: positive with the band's probability, raised
    # for a female patient and her husband to 1 - 0.75 (1 - p).
    for r in (:low, :medium, :high), fs in (false, true)
        sel = filter(x -> ExchangeClearing._abo_compatible(x.donor, x.patient) && x.pra === r &&
                          (x.female && x.spouse) == fs, d)
        p = fs ? 1 - 0.75 * (1 - P.crossmatch[r]) : P.crossmatch[r]
        k = count(x -> x.incompatible, sel)
        @test abs(k / length(sel) - p) <= 5 * sqrt(p * (1 - p) / length(sel))
    end
    @test all(x -> x.incompatible, filter(x -> !ExchangeClearing._abo_compatible(x.donor, x.patient), d))
end

@testset "Saidman generator: pools" begin
    p = saidman_pool(40; seed = 3)
    @test p.compat == saidman_pool(40; seed = 3).compat
    @test p.compat != saidman_pool(40; seed = 4).compat
    @test all(iszero, (p.compat[i, i] for i in 1:40))
    @test p.provenance.seed == 3 && p.provenance.ndrawn >= 40
    @test p.provenance.params === SAIDMAN_2006
    a = p.attributes
    # Every pair in the pool is incompatible: ABO, or (ABO compatible) a positive crossmatch,
    # which cannot be seen afterwards; so check only that ABO-compatible pairs occur.
    @test any(i -> ExchangeClearing._abo_compatible(a.donor_blood[i], a.patient_blood[i]), 1:40)
    # Edges only where ABO compatible.
    @test all(p.compat[i, j] == 0 || ExchangeClearing._abo_compatible(a.donor_blood[i], a.patient_blood[j])
              for i in 1:40, j in 1:40)
    # Edge frequency given ABO compatibility: 1 - crossmatch probability of j's band.
    pools = [saidman_pool(40; seed = s) for s in 1:200]
    for r in (:low, :medium, :high)
        k = n = 0
        for q in pools, i in 1:40, j in 1:40
            (i == j || q.attributes.pra[j] !== r ||
             !ExchangeClearing._abo_compatible(q.attributes.donor_blood[i], q.attributes.patient_blood[j])) && continue
            n += 1
            k += q.compat[i, j]
        end
        pe = 1 - SAIDMAN_2006.crossmatch[r]
        @test abs(k / n - pe) <= 5 * sqrt(pe * (1 - pe) / n)
    end
    @test_throws UndefKeywordError saidman_pool(10)
    bad = merge(SAIDMAN_2006, (pra = (low = 0.5, medium = 0.2, high = 0.2),))
    @test_throws "sums to" saidman_pool(10; seed = 1, params = bad)
    @test_throws "no field" saidman_pool(10; seed = 1, params = (patient_blood = SAIDMAN_2006.patient_blood,))
end

@testset "Saidman generator reproduces the paper (n = 25)" begin
    # Mean and SD over the paper's 500 simulations; ours over N pools. Agreement within
    # 4 combined standard errors of the two means.
    agree(v, m, sd) = abs(mean(v) - m) <= 4 * sqrt(sd^2 / 500 + var(v) / length(v))
    N = 2000
    pools = [saidman_pool(25; seed = s) for s in 1:N]
    # Table 6, "No. of pairs": patient–donor ABO composition.
    t6 = ((:O, :O, 2.86, 1.6229), (:O, :A, 7.66, 2.4618), (:O, :B, 3.372, 1.6158),
          (:O, :AB, 0.896, 0.8915), (:A, :O, 1.892, 1.2472), (:A, :A, 1.352, 1.0911),
          (:A, :B, 2.366, 1.4602), (:A, :AB, 0.604, 0.7902), (:B, :O, 0.802, 0.9013),
          (:B, :A, 2.278, 1.5289), (:B, :B, 0.212, 0.4935), (:B, :AB, 0.262, 0.5195),
          (:AB, :O, 0.212, 0.4555), (:AB, :A, 0.156, 0.3949), (:AB, :B, 0.058, 0.234),
          (:AB, :AB, 0.018, 0.1474))
    for (pb, db, m, sd) in t6
        v = [count(i -> q.attributes.patient_blood[i] === pb && q.attributes.donor_blood[i] === db, 1:25)
             for q in pools]
        @test agree(v, m, sd)
    end
    # Table 8, "No. of pairs": patient PRA band – donor ABO composition.
    t8 = ((:low, :O, 1.578, 1.209), (:low, :A, 7.428, 2.379), (:low, :B, 4.094, 1.777),
          (:low, :AB, 1.238, 1.049), (:medium, :O, 2.070, 1.377), (:medium, :A, 2.526, 1.459),
          (:medium, :B, 1.242, 1.107), (:medium, :AB, 0.364, 0.597), (:high, :O, 2.118, 1.424),
          (:high, :A, 1.492, 1.195), (:high, :B, 0.672, 0.806), (:high, :AB, 0.178, 0.413))
    for (r, db, m, sd) in t8
        v = [count(i -> q.attributes.pra[i] === r && q.attributes.donor_blood[i] === db, 1:25)
             for q in pools]
        @test agree(v, m, sd)
    end
    # Methods: "On average, 48 ... pairs were needed to produce 25" (a rounded figure).
    @test 47 <= mean(q.provenance.ndrawn for q in pools) <= 49
    # Table 6, "Total": patients matched with two-way, two- and three-way, and
    # unrestricted exchanges (maximum cardinality).
    M = 500
    two = [optimal_clearing(q.compat; maxcycle = 2).objective for q in pools[1:M]]
    three = [optimal_clearing(q.compat; maxcycle = 3).objective for q in pools[1:M]]
    unr = [optimal_clearing(q.compat; maxcycle = nothing).objective for q in pools[1:M]]
    @test agree(two, 8.86, 3.4866)
    @test agree(three, 11.272, 4.0003)
    @test agree(unr, 11.992, 3.9536)
end
