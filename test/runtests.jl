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

# Exact bootstrap variance of the mean over the random draws, for fixed data:
# a replica mean is the average of k independent draws of a block mean, taken
# from the k non-overlapping blocks (:nbb) or the m - b + 1 moving blocks (:mbb).
function block_means(x, b, method)
    y = x[mod(length(x), b)+1:end]
    m = length(y)
    starts = method === :nbb ? (1:b:m) : (1:m-b+1)
    return [mean(view(y, s:s+b-1)) for s in starts], m ÷ b
end

function exact_var_of_mean(x, b, method)
    means, k = block_means(x, b, method)
    return var(means; corrected=false) / k
end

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
        # Block size does not matter for independent data. The block estimate
        # of the data fluctuates by about 1 / sqrt(2k) = 5% for k = 200 blocks,
        # so compare the replicas with the exact value for these data.
        for method in (:mbb, :nbb)
            exact = sqrt(exact_var_of_mean(x, 20, method))
            @test exact ≈ sem rtol = 0.15
            _, errb = bs_meanerror(x; block=20, nboot=4000, rng=Xoshiro(12), method=method)
            @test errb ≈ exact rtol = 0.05
        end
        _, errsb = bs_meanerror(x; block=20, nboot=4000, rng=Xoshiro(12), method=:sb)
        @test errsb ≈ sqrt(exact_var_of_mean(x, 20, :mbb)) rtol = 0.1
    end

    @testset "non-overlapping blocks reproduce block Jackknife" begin
        x = ar1(Xoshiro(13), 3000, 0.5)
        for b in (1, 5, 30)
            jkvar, k = jk_block_var_of_mean(x, b)
            exact = exact_var_of_mean(x, b, :nbb)
            # In expectation over the draws, Var*(mean*) = (k - 1) / k * jackknife variance.
            @test exact ≈ (k - 1) / k * jkvar rtol = 1e-10
            _, err = bs_meanerror(x; block=b, nboot=20000, rng=Xoshiro(14), method=:nbb)
            # Relative spread of err^2 for nboot = 20000 is about 1%.
            @test err^2 ≈ exact rtol = 0.04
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
        c, cov = bs_meancov((u, v) -> [mean(u), mean(v)], a, b; nboot=20000, rng=Xoshiro(23))
        @test size(cov) == (2, 2)
        n = length(a)
        exact_ab = mean((a .- mean(a)) .* (b .- mean(b)))
        @test cov[1, 1] ≈ var(a; corrected=false) / n rtol = 0.05
        @test cov[2, 2] ≈ var(b; corrected=false) / n rtol = 0.05
        @test cov[1, 2] ≈ exact_ab / n rtol = 0.1
        @test cov[1, 2] == cov[2, 1]
    end

    @testset "matrix, complex, and vector-of-vector data" begin
        C = randn(Xoshiro(30), 200, 3)
        c, e = bs_meanerror(C; rng=Xoshiro(31))
        @test c ≈ vec(mean(C; dims=1))
        @test length(e) == 3
        # Real and imaginary parts with different spreads, so a swap is seen.
        zrng = Xoshiro(32)
        z = randn(zrng, 400) .+ 3im .* randn(zrng, 400)
        cz, ez = bs_meanerror(z; nboot=20000, rng=Xoshiro(33))
        @test cz ≈ mean(z)
        @test real(ez) ≈ std(real(z); corrected=false) / 20 rtol = 0.03
        @test imag(ez) ≈ std(imag(z); corrected=false) / 20 rtol = 0.03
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
        # Known replicas: Statistics.quantile of 1:101 at p is 1 + 100p.
        r = collect(1.0:101.0)
        @test bs_confint(r; level=0.5) == (lower=26.0, upper=76.0)
        @test bs_confint(r).lower ≈ 1 + 100 * (1 - 0.6827) / 2
        @test bs_confint(r).upper ≈ 1 + 100 * (1 + 0.6827) / 2
        @test bs_confint([[v, -v] for v in r]; level=0.5) == (lower=[26.0, -76.0], upper=[76.0, -26.0])
    end

    @testset "error and covariance of known replicas" begin
        @test bs_error([1.0, 2.0, 3.0, 4.0]) ≈ std([1.0, 2.0, 3.0, 4.0])
        @test bs_error([[1.0, 10.0], [2.0, 30.0], [4.0, 20.0]]) ≈ [std([1.0, 2.0, 4.0]), std([10.0, 30.0, 20.0])]
        @test bs_error(ComplexF64[1 + 10im, 2 + 30im, 4 + 20im]) ≈ complex(std([1.0, 2.0, 4.0]), std([10.0, 30.0, 20.0]))
        @test bs_cov([[1.0, 10.0], [2.0, 30.0], [4.0, 20.0]]) ≈ cov([1.0 10.0; 2.0 30.0; 4.0 20.0])
        @test bs_cov([1.0, 2.0, 4.0]) ≈ fill(var([1.0, 2.0, 4.0]), 1, 1)
        @test bs_cov([[1 2; 3 4], [2 2; 3 5], [0 1; 3 4]]) ≈ cov([1 3 2 4; 2 3 2 5; 0 3 1 4])
    end

    @testset "exact expectation over the draws" begin
        x = [3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0, 5.0, 3.0, 5.0, 8.0, 9.0]
        for b in (1, 3)
            nbb = exact_var_of_mean(x, b, :nbb)
            mbb = exact_var_of_mean(x, b, :mbb)
            b == 1 && @test nbb ≈ mbb ≈ var(x; corrected=false) / length(x)
            b == 3 && @test abs(mbb / nbb - 1) > 0.1  # the two methods differ here
            for (method, exact) in ((:nbb, nbb), (:mbb, mbb))
                rep = bs_replicas(x; block=b, nboot=200_000, rng=Xoshiro(60 + b), method=method)
                @test var(rep.replicas) ≈ exact rtol = 0.02
                # Expected replica mean: the mean of the block means.
                means, _ = block_means(x, b, method)
                @test mean(rep.replicas) ≈ mean(means) atol = 0.01
            end
        end
    end

    @testset "block starts, wrapping, and lengths" begin
        # 14 samples, block 4: samples 3..14 are kept, m = 12, k = 3.
        x = collect(1.0:14.0)
        function segment_starts(r)
            [r[j] - 2 for j in 1:4:12 if all(t -> r[j+t] == r[j] + t, 1:3)]
        end
        mbb = bs_index(x; block=4, nboot=500, rng=Xoshiro(70), method=:mbb)
        @test all(r -> length(segment_starts(r)) == 3, mbb)
        @test Set(reduce(vcat, segment_starts.(mbb))) == Set(1:9)
        nbb = bs_index(x; block=4, nboot=500, rng=Xoshiro(71), method=:nbb)
        @test Set(reduce(vcat, segment_starts.(nbb))) == Set([1, 5, 9])

        # Stationary bootstrap: starts anywhere in 1:m and segments wrap.
        plan = BlockBoots._Plan(14, 4, Xoshiro(72), :sb)
        starts = Set{Int}()
        wrapped = false
        lengths_ok = true
        for _ in 1:500
            BlockBoots._draw!(plan)
            lengths_ok &= sum(plan.lens) == 12
            union!(starts, plan.starts)
            wrapped |= any(s + len - 1 > 12 for (s, len) in zip(plan.starts, plan.lens))
        end
        @test lengths_ok
        @test starts == Set(1:12)
        @test wrapped
        empty!(plan.starts); empty!(plan.lens)
        push!(plan.starts, 11, 2); push!(plan.lens, 4, 8)
        @test BlockBoots._fill_index!(zeros(Int, 12), plan) == [13, 14, 3, 4, 4, 5, 6, 7, 8, 9, 10, 11]
        y = collect(1.0:14.0)
        prefix = BlockBoots._centered_prefix(y[3:14], 8.5)
        @test BlockBoots._linear_mean_replica(prefix, 8.5, plan) ≈ mean(y[[13, 14, 3, 4, 4, 5, 6, 7, 8, 9, 10, 11]])

        # Geometric lengths with mean b: P(L = 1) = 1 / b.
        grng = Xoshiro(73)
        lens = [BlockBoots._geometric_length(grng, 0.1) for _ in 1:1_000_000]
        @test minimum(lens) == 1
        @test mean(lens) ≈ 10 rtol = 0.005
        @test count(==(1), lens) / length(lens) ≈ 0.1 atol = 0.002
        # The same through _draw!: the segments of a long series, without the
        # truncated last one, have mean length b.
        big = BlockBoots._Plan(100_000, 10, Xoshiro(74), :sb)
        drawn = Int[]
        for _ in 1:20
            BlockBoots._draw!(big)
            append!(drawn, big.lens[1:end-1])
        end
        @test mean(drawn) ≈ 10 rtol = 0.02
    end

    @testset "predefined keys" begin
        x = randn(Xoshiro(80), 50)
        central(key) = bs_meanerror(x, key; nboot=2, rng=Xoshiro(1))[1]
        @test central("mean") ≈ mean(x)
        @test central("average") ≈ mean(x)
        @test central("sus") ≈ var(x; corrected=false)
        @test central(:susceptibility) ≈ var(x; corrected=false)
        @test central("binder") ≈ mean(x .^ 4) / mean(x .^ 2)^2
        @test central("bin") ≈ mean(x .^ 4) / mean(x .^ 2)^2
        binder = v -> mean(v .^ 4) / mean(v .^ 2)^2
        @test bs_replicas(x, "binder"; block=5, nboot=50, rng=Xoshiro(2)).replicas ≈
              bs_replicas(x, binder; block=5, nboot=50, rng=Xoshiro(2)).replicas
    end

    @testset "every call form" begin
        x = randn(Xoshiro(90), 200)
        f = v -> mean(v .^ 2)
        kw = (block=4, nboot=100)
        same(a, b) = a == b
        @test same(bs_meanerror(x, f; rng=Xoshiro(1), kw...), bs_meanerror(f, x; rng=Xoshiro(1), kw...))
        @test same(bs_replicas(x, f; rng=Xoshiro(1), kw...), bs_replicas(f, x; rng=Xoshiro(1), kw...))
        @test bs_replicas(x, "sus"; rng=Xoshiro(1), kw...).replicas ≈ bs_replicas(v -> var(v; corrected=false), x; rng=Xoshiro(1), kw...).replicas
        e = bs_meanerror(x; rng=Xoshiro(2), kw...)[2]
        @test bs_meancov(x; rng=Xoshiro(2), kw...)[2] ≈ fill(e^2, 1, 1)
        @test bs_meancov(x, f; rng=Xoshiro(3), kw...)[2] ≈ fill(bs_meanerror(x, f; rng=Xoshiro(3), kw...)[2]^2, 1, 1)
        @test bs_meancov(x, "mean"; rng=Xoshiro(2), kw...)[2] ≈ fill(e^2, 1, 1)
        @test same(bs_block_meanerror(x, 4, f; rng=Xoshiro(4), nboot=100), bs_meanerror(x, f; block=4, rng=Xoshiro(4), nboot=100))
        # Integer data work and give the same numbers as Float64 data.
        xi = collect(1:100)
        @test all(bs_meanerror(xi; block=5, rng=Xoshiro(5)) .≈ bs_meanerror(Float64.(xi); block=5, rng=Xoshiro(5)))
        @test all(bs_meanerror(xi, "binder"; rng=Xoshiro(6)) .≈ bs_meanerror(Float64.(xi), "binder"; rng=Xoshiro(6)))
        s1 = bs_block_scan(x, f; blocks=[1, 5], nboot=50, rng=Xoshiro(7))
        s2 = bs_block_scan(f, x; blocks=[1, 5], nboot=50, rng=Xoshiro(7))
        @test s1 == s2
        s3 = bs_block_scan(x, "sus"; blocks=[1, 5], nboot=50, rng=Xoshiro(7))
        @test s3.values ≈ [var(x; corrected=false), var(x; corrected=false)]
    end

    @testset "block keyword and argument checks" begin
        x = randn(Xoshiro(95), 40)
        edges = [-3.0, 0.0, 3.0]
        @test_throws ArgumentError bs_block_meanerror(x, 4; block=5)
        @test_throws ArgumentError bs_block_meanerror(x, 4, "binder"; block=5)
        @test_throws ArgumentError bs_block_meanerror(x, 4, mean; block=5)
        @test_throws ArgumentError bs_block_index(x, 4; block=5)
        @test_throws ArgumentError bs_block_index_set(1:8, 2; block=4)
        @test_throws ArgumentError bs_block_histogram(x, edges, 4; block=5)
        @test_throws ArgumentError bs_block_histogram(x, 4; bins=3, block=5)
        @test_throws ArgumentError bs_block_index_set(1:4, nothing)
        @test_throws ArgumentError bs_block_meanerror(x, nothing)
        err = try
            bs_block_index_set(1:4, 0)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("block_size", err.msg)
        @test_throws ArgumentError bs_meanerror(x; nboot=100.0)
        @test_throws ArgumentError bs_index(x; nboot=100.0)
        @test_throws ArgumentError bs_meanerror(x; block=2.0)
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
        edges = [0.0, 0.2, 0.5, 1.0]
        widths = diff(edges)
        @test bs_block_histogram(x, edges, 10; rng=Xoshiro(54)) == bs_histogram(x, edges; block=10, rng=Xoshiro(54))
        base = bs_histogram(x, edges; nboot=20000, rng=Xoshiro(55))
        # Ordinary bootstrap error of a bin fraction p: sqrt(p (1 - p) / N).
        @test base.errors ≈ sqrt.(base.values .* (1 .- base.values) ./ 1000) rtol = 0.03
        scaled = bs_histogram(x, edges; scale=-2, nboot=20000, rng=Xoshiro(55))
        @test scaled.values ≈ -2 .* base.values
        @test scaled.errors ≈ 2 .* base.errors
        dens = bs_histogram(x, edges; density=true, nboot=20000, rng=Xoshiro(55))
        @test dens.values ≈ base.values ./ widths
        @test dens.errors ≈ base.errors ./ widths
        @test dens.centers ≈ [0.1, 0.35, 0.75]
    end

    @testset "autocorrelation and block scan" begin
        @test bs_autocorr([1.0, -1.0, 1.0, -1.0, 1.0, -1.0], 2) ≈ [1.0, -1.0, 1.0]
        # x = 1:4: centered (-1.5, -0.5, 0.5, 1.5), C(0) = 5/4, C(1) = (5/4)/3.
        @test bs_autocorr([1.0, 2.0, 3.0, 4.0], 1) ≈ [1.0, 1 / 3]
        t = bs_tau_int([1.0, 2.0, 3.0, 4.0]; window=1, max_lag=2)
        @test t.window == 1
        @test t.tau_int ≈ 0.5 + 1 / 3
        @test t.error ≈ (0.5 + 1 / 3) * sqrt(2 * 3 / 4)
        alt = bs_tau_int([1.0, -1.0, 1.0, -1.0, 1.0, -1.0]; window=:first_nonpositive)
        @test alt.window == 0
        @test alt.tau_int ≈ 0.5
        x = randn(Xoshiro(56), 1000)
        scan = bs_block_scan(x; nboot=20, rng=Xoshiro(57))
        @test scan.block_sizes == [1, 2, 3, 6, 10, 18, 32, 56, 100]
        @test scan.nblocks == div.(1000, scan.block_sizes)
        @test bs_block_scan(x[1:15]; nboot=20).block_sizes == [1]
        @test bs_block_scan(x; blocks=[3, 600], nboot=20).block_sizes == [3]
    end

    @testset "help" begin
        io = IOBuffer()
        bs_help(io)
        @test occursin("bs_meanerror", String(take!(io)))
    end
end
