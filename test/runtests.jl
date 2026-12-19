using BlockBoots
using Random
using Statistics
using Test

# Exact block Jackknife variance of the mean with non-overlapping blocks of
# length b, after dropping the initial remainder (BlockJackknife's layout).
function jk_block_var_of_mean(x, b)
    n = length(x)
    first_kept = mod(n, b) + 1
    k = div(n - first_kept + 1, b)
    means = [mean(view(x, s:s+b-1)) for s in first_kept:b:n]
    return sum(abs2, means .- mean(means)) / (k * (k - 1)), k
end

diag_of(M) = [M[i, i] for i in axes(M, 1)]

function ar1(rng, n, phi)
    x = zeros(n)
    x[1] = randn(rng) / sqrt(1 - phi^2)
    for i in 2:n
        x[i] = phi * x[i-1] + randn(rng)
    end
    return x
end

@testset "BlockBoots" begin
    @testset "input checks" begin
        x = randn(Xoshiro(1), 20)
        @test_throws ArgumentError bs_meanerror(x; block=0)
        @test_throws ArgumentError bs_meanerror(x; block=11)
        @test_throws ArgumentError bs_meanerror(x; block=true)
        @test_throws ArgumentError bs_meanerror(x; nboot=1)
        @test_throws ArgumentError bs_meanerror(x; method=:foo)
        @test_throws ArgumentError bs_meanerror(x, "foo")
        @test_throws ArgumentError bs_meanerror([1.0])
        @test_throws ArgumentError bs_meanerror((a, b) -> mean(a), x, x[1:10])
        @test_throws ArgumentError bs_confint([1.0, 2.0]; level=1.0)
    end

    @testset "reproducible with a seeded rng" begin
        x = randn(Xoshiro(2), 200)
        for method in (:mbb, :nbb, :sb)
            a = bs_meanerror(x, "binder"; block=4, rng=Xoshiro(7), method=method)
            b = bs_meanerror(x, "binder"; block=4, rng=Xoshiro(7), method=method)
            @test a == b
        end
        @test bs_replicas(x; rng=Xoshiro(3)).replicas == bs_replicas(x; rng=Xoshiro(3)).replicas
    end

    @testset "fast mean path equals the general path" begin
        x = randn(Xoshiro(4), 103) .+ 5
        C = randn(Xoshiro(5), 103, 4)
        for method in (:mbb, :nbb, :sb), block in (nothing, 1, 5)
            fast = bs_replicas(x; block=block, nboot=50, rng=Xoshiro(9), method=method)
            slow = bs_replicas(v -> sum(v) / length(v), x; block=block, nboot=50, rng=Xoshiro(9), method=method)
            @test fast.central ≈ slow.central
            @test fast.replicas ≈ slow.replicas
            fastC = bs_replicas(C; block=block, nboot=20, rng=Xoshiro(9), method=method)
            slowC = bs_replicas(c -> vec(sum(c; dims=1)) ./ size(c, 1), C; block=block, nboot=20, rng=Xoshiro(9), method=method)
            @test fastC.replicas ≈ slowC.replicas
        end
    end

    @testset "keys, block API, and aliases" begin
        x = randn(Xoshiro(6), 120)
        kw = (nboot=200, method=:nbb)
        @test bs_meanerror(x, "binder"; rng=Xoshiro(1), kw...) == bs_meanerror(x, :bin; rng=Xoshiro(1), kw...)
        @test bs_meanerror(x, "sus"; rng=Xoshiro(1), kw...)[1] ≈ var(x, corrected=false)
        @test bs_block_meanerror(x, 4; rng=Xoshiro(1), kw...) == bs_meanerror(x; block=4, rng=Xoshiro(1), kw...)
        @test bs_block_meanerror(x, 4, "binder"; rng=Xoshiro(1), kw...) == bs_meanerror(x, "binder"; block=4, rng=Xoshiro(1), kw...)
        @test bs_meanerror(x; method=:moving, rng=Xoshiro(1)) == bs_meanerror(x; method=:mbb, rng=Xoshiro(1))
        @test bs_meanerror(x; method="sb", rng=Xoshiro(1)) == bs_meanerror(x; method=:stationary, rng=Xoshiro(1))
    end

    @testset "remainder is dropped as in BlockJackknife" begin
        x = collect(1.0:10.0)
        c, _ = bs_meanerror(x; block=4)
        @test c == mean(x[3:10])
        for method in (:mbb, :nbb, :sb)
            idx = bs_index(x; block=4, nboot=20, rng=Xoshiro(1), method=method)
            @test all(r -> length(r) == 8 && all(in(3:10), r), idx)
        end
        nbb = bs_block_index(x, 4; nboot=50, rng=Xoshiro(2), method=:nbb)
        @test all(r -> r[1:4] in ([3, 4, 5, 6], [7, 8, 9, 10]) && r[5:8] in ([3, 4, 5, 6], [7, 8, 9, 10]), nbb)
        @test bs_index_set(10:13; nboot=3, rng=Xoshiro(1)) isa Vector{Vector{Int}}
        @test all(r -> all(in(10:13), r), bs_block_index_set(10:13, 2; nboot=5, rng=Xoshiro(1)))
    end

    @testset "stationary bootstrap block lengths" begin
        x = collect(1.0:1000.0)
        idx = bs_index(x; block=10, nboot=200, rng=Xoshiro(3), method=:sb)
        @test all(r -> length(r) == 1000, idx)
        # Count segment starts: a new segment starts where the index is not the
        # successor of the previous one (mod the kept length).
        nseg = sum(r -> 1 + count(i -> r[i] != mod(r[i-1], 1000) + 1, 2:1000), idx)
        @test 1000 * 200 / nseg ≈ 10 rtol = 0.1
    end

    @testset "ordinary bootstrap, independent data" begin
        x = randn(Xoshiro(10), 4000)
        sem = std(x) / sqrt(length(x))
        _, err = bs_meanerror(x; nboot=4000, rng=Xoshiro(11))
        @test err ≈ sem rtol = 0.06
        # Block size does not matter for independent data.
        for method in (:mbb, :nbb, :sb)
            _, errb = bs_meanerror(x; block=20, nboot=4000, rng=Xoshiro(12), method=method)
            @test errb ≈ sem rtol = 0.12
        end
    end

    @testset "non-overlapping blocks reproduce block Jackknife" begin
        x = ar1(Xoshiro(13), 3000, 0.5)
        for b in (1, 5, 30)
            jkvar, k = jk_block_var_of_mean(x, b)
            _, err = bs_meanerror(x; block=b, nboot=20000, rng=Xoshiro(14), method=:nbb)
            # Var*(mean*) = (k - 1) / k * jackknife variance, exactly in expectation.
            @test err^2 ≈ (k - 1) / k * jkvar rtol = 0.05
        end
    end

    @testset "blocks capture autocorrelation" begin
        phi = 0.9
        x = ar1(Xoshiro(15), 100_000, phi)
        # Exact asymptotic error of the mean of an AR(1) process.
        exact = sqrt((1 / (1 - phi^2)) * (1 + phi) / (1 - phi) / length(x))
        _, err1 = bs_meanerror(x; nboot=1000, rng=Xoshiro(16))
        @test err1 < 0.4 * exact
        for method in (:mbb, :nbb, :sb)
            _, err = bs_meanerror(x; block=400, nboot=2000, rng=Xoshiro(17), method=method)
            @test err ≈ exact rtol = 0.15
        end
        scan = bs_block_scan(x; blocks=[1, 10, 100, 400], nboot=500, rng=Xoshiro(18))
        @test issorted(scan.errors[1:3])
        @test scan.block_sizes == [1, 10, 100, 400]
        tau = bs_tau_int(x)
        @test tau.tau_int ≈ (1 + phi) / (2 * (1 - phi)) rtol = 0.15
    end

    @testset "several series and do syntax" begin
        rng = Xoshiro(20)
        a = 2 .+ randn(rng, 500)
        b = 4 .+ randn(rng, 500) .+ 0.5 .* a
        f = (u, v) -> mean(u) / mean(v)
        r1 = bs_meanerror(f, a, b; block=5, rng=Xoshiro(21))
        r2 = bs_meanerror(a, b; block=5, rng=Xoshiro(21)) do u, v
            mean(u) / mean(v)
        end
        @test r1 == r2
        @test r1[1] ≈ mean(a) / mean(b)
        rep = bs_replicas(a, b; nboot=300, rng=Xoshiro(22)) do u, v
            [mean(u), mean(v)]
        end
        @test length(rep.replicas) == 300
        @test bs_error(rep.replicas) ≈ sqrt.(diag_of(bs_cov(rep.replicas)))
        c, cov = bs_meancov((u, v) -> [mean(u), mean(v)], a, b; rng=Xoshiro(23))
        @test size(cov) == (2, 2)
        @test cov[1, 2] > 0
    end

    @testset "matrix, complex, and vector-of-vector data" begin
        C = randn(Xoshiro(30), 200, 3)
        c, e = bs_meanerror(C; rng=Xoshiro(31))
        @test c ≈ vec(mean(C; dims=1))
        @test length(e) == 3
        z = randn(Xoshiro(32), ComplexF64, 400)
        cz, ez = bs_meanerror(z; nboot=2000, rng=Xoshiro(33))
        @test cz ≈ mean(z)
        @test real(ez) ≈ std(real(z)) / 20 rtol = 0.15
        @test imag(ez) ≈ std(imag(z)) / 20 rtol = 0.15
        vv = [randn(Xoshiro(i), 2) for i in 1:100]
        cv, ev = bs_meanerror(vv; rng=Xoshiro(34))
        @test cv ≈ mean(vv)
        @test length(ev) == 2
        @test_throws ArgumentError bs_cov([1.0 + 0im, 2.0 + 0im])
    end

    @testset "confidence intervals" begin
        reps = randn(Xoshiro(40), 20000)
        ci = bs_confint(reps)
        @test ci.lower ≈ -1 atol = 0.05
        @test ci.upper ≈ 1 atol = 0.05
        civ = bs_confint([[r, 2r] for r in reps[1:2000]])
        @test civ.upper[2] ≈ 2 * civ.upper[1]
    end

    @testset "histogram" begin
        x = rand(Xoshiro(50), 1000)
        h = bs_hist(x; bins=5, rng=Xoshiro(51))
        @test h.values ≈ [count(v -> (i - 1) / 5 <= v < i / 5 || (i == 5 && v == 1), x) for i in 1:5] ./ 1000 atol = 0.02
        @test sum(h.values) ≈ 1
        @test all(>(0), h.errors)
        hd = bs_histogram(x, 0:0.25:1; density=true, block=10, rng=Xoshiro(52))
        @test sum(hd.values .* 0.25) ≈ 1
        @test bs_block_hist(x, 10; bins=4, rng=Xoshiro(53)) == bs_hist(x; bins=4, block=10, rng=Xoshiro(53))
    end

    @testset "help" begin
        io = IOBuffer()
        bs_help(io)
        @test occursin("bs_meanerror", String(take!(io)))
    end
end
