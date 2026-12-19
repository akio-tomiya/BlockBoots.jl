# 2D Ising tutorial for BlockBoots. The update and the measurements are the
# same as in BlockJackknife's tutorial (tutorials/ising2d_jackknife.jl), so the
# numbers can be compared line by line.

module Ising2DBootstrapTutorial

using BlockBoots
using Random
using Statistics

export analyze_measurements, main, run_ising2d, suggested_block_size, write_summary

mutable struct XorShift64Star
    state::UInt64
end

function XorShift64Star(seed::Integer)
    state = UInt64(seed)
    state == 0 && (state = 0x9e3779b97f4a7c15)
    return XorShift64Star(state)
end

function rand_uint!(rng::XorShift64Star)
    x = rng.state
    x = xor(x, x >> 12)
    x = xor(x, x << 25)
    x = xor(x, x >> 27)
    rng.state = x
    return x * 0x2545f4914f6cdd1d
end

function rand_float!(rng::XorShift64Star)
    return Float64(rand_uint!(rng) >> 11) / 9007199254740992.0
end

function rand_int!(rng::XorShift64Star, n::Integer)
    n >= 1 || throw(ArgumentError("n must be positive"))
    return Int((rand_uint!(rng) >> 32) % UInt64(n)) + 1
end

function initial_spins(L::Integer, rng::XorShift64Star)
    L >= 2 || throw(ArgumentError("L must be at least 2"))
    spins = Matrix{Int8}(undef, L, L)
    for i in 1:L, j in 1:L
        spins[i, j] = rand_float!(rng) < 0.5 ? Int8(-1) : Int8(1)
    end
    return spins
end

function energy_per_spin(spins::AbstractMatrix{<:Integer})
    Lx, Ly = size(spins)
    Lx == Ly || throw(ArgumentError("spins must be a square matrix"))

    energy = 0
    for i in 1:Lx
        ip = i == Lx ? 1 : i + 1
        for j in 1:Ly
            jp = j == Ly ? 1 : j + 1
            energy -= spins[i, j] * (spins[ip, j] + spins[i, jp])
        end
    end

    return energy / length(spins)
end

function magnetization_per_spin(spins::AbstractMatrix{<:Integer})
    return sum(spins) / length(spins)
end

function heat_bath_sweep!(spins::AbstractMatrix{Int8}, beta::Real, rng::XorShift64Star)
    L = size(spins, 1)
    size(spins, 2) == L || throw(ArgumentError("spins must be a square matrix"))

    for _ in 1:length(spins)
        i = rand_int!(rng, L)
        j = rand_int!(rng, L)
        ip = i == L ? 1 : i + 1
        im = i == 1 ? L : i - 1
        jp = j == L ? 1 : j + 1
        jm = j == 1 ? L : j - 1

        neighbor_sum = spins[ip, j] + spins[im, j] + spins[i, jp] + spins[i, jm]
        probability_plus = 1 / (1 + exp(-2 * beta * neighbor_sum))

        spins[i, j] = rand_float!(rng) < probability_plus ? Int8(1) : Int8(-1)
    end

    return spins
end

function run_ising2d(;
    L::Integer=16,
    beta::Real=0.44,
    therm_sweeps::Integer=500,
    sweeps::Integer=200000,
    measure_every::Integer=5,
    seed::Integer=20260515,
)
    L >= 2 || throw(ArgumentError("L must be at least 2"))
    beta > 0 || throw(ArgumentError("beta must be positive"))
    therm_sweeps >= 0 || throw(ArgumentError("therm_sweeps must be non-negative"))
    sweeps >= 1 || throw(ArgumentError("sweeps must be positive"))
    measure_every >= 1 || throw(ArgumentError("measure_every must be positive"))
    seed >= 0 || throw(ArgumentError("seed must be non-negative"))

    rng = XorShift64Star(seed)
    spins = initial_spins(L, rng)

    for _ in 1:therm_sweeps
        heat_bath_sweep!(spins, beta, rng)
    end

    nmeasure = div(sweeps, measure_every)
    nmeasure >= 2 || throw(ArgumentError("at least two measurements are required"))

    energies = Float64[]
    magnetizations = Float64[]
    sizehint!(energies, nmeasure)
    sizehint!(magnetizations, nmeasure)

    for sweep in 1:sweeps
        heat_bath_sweep!(spins, beta, rng)
        if sweep % measure_every == 0
            push!(energies, energy_per_spin(spins))
            push!(magnetizations, magnetization_per_spin(spins))
        end
    end

    return (
        L=Int(L),
        beta=Float64(beta),
        therm_sweeps=Int(therm_sweeps),
        sweeps=Int(sweeps),
        measure_every=Int(measure_every),
        energies=energies,
        magnetizations=magnetizations,
        abs_magnetizations=abs.(magnetizations),
    )
end

# The block bootstrap error of a mean is biased low by a relative amount of
# order tau_int / b, as for block Jackknife, so the block size should be many
# times tau_int. The default takes 20 tau_int and keeps at least 50 blocks.
# Check the choice with bs_block_scan.
function suggested_block_size(tau_int::Real, nsamples::Integer)
    nsamples >= 2 || throw(ArgumentError("at least two samples are required"))
    max_block_size = max(1, div(nsamples, 50))
    return min(max(2, ceil(Int, 20 * tau_int)), max_block_size)
end

function analyze_measurements(measurements; block_size=nothing, hist_bins::Integer=12, nboot::Integer=2000, seed::Integer=1)
    energies = measurements.energies
    magnetizations = measurements.magnetizations
    abs_magnetizations = measurements.abs_magnetizations
    nspins = measurements.L^2
    beta = measurements.beta

    # One seeded generator for the whole analysis: the output is reproducible.
    rng = Xoshiro(seed)
    kw = (nboot=nboot, rng=rng)

    tau_abs_m = bs_tau_int(abs_magnetizations)
    tau_energy = bs_tau_int(energies)
    chosen_block_size = block_size === nothing ?
        suggested_block_size(max(tau_abs_m.tau_int, tau_energy.tau_int), length(abs_magnetizations)) :
        block_size
    b = chosen_block_size

    susceptibility = x -> nspins * beta * var(x, corrected=false)
    specific_heat = x -> nspins * beta^2 * var(x, corrected=false)
    dabsm_dbeta = (m, e) -> -nspins * (mean(m .* e) - mean(m) * mean(e))

    # Replicas of the Binder ratio, kept for the percentile interval.
    binder_rep = bs_replicas(magnetizations, "binder"; block=b, kw...)

    return (
        nboot=nboot,
        seed=seed,
        ordinary=(
            energy=bs_meanerror(energies; kw...),
            abs_magnetization=bs_meanerror(abs_magnetizations; kw...),
            specific_heat=bs_meanerror(energies, specific_heat; kw...),
        ),
        autocorrelation=(abs_magnetization=tau_abs_m, energy=tau_energy),
        block_size=b,
        block=(
            energy=bs_meanerror(energies; block=b, kw...),
            abs_magnetization=bs_meanerror(abs_magnetizations; block=b, kw...),
            susceptibility=bs_meanerror(abs_magnetizations, susceptibility; block=b, kw...),
            specific_heat=bs_meanerror(energies, specific_heat; block=b, kw...),
            binder_ratio=(binder_rep.central, bs_error(binder_rep.replicas)),
        ),
        methods=map((:mbb, :nbb, :sb)) do method
            method => bs_meanerror(abs_magnetizations; block=b, method=method, kw...)
        end,
        binder_interval=bs_confint(binder_rep.replicas),
        multi=(
            dabsm_dbeta=bs_meanerror(dabsm_dbeta, abs_magnetizations, energies; block=b, kw...),
        ),
        scan=bs_block_scan(abs_magnetizations; blocks=[1, 2, 5, 10, 20, 50, 100, 200, 400, 800], kw...),
        histogram=bs_hist(abs_magnetizations; bins=hist_bins, block=b, density=true, kw...),
    )
end

fmt(x::Real; digits::Integer=6) = string(round(Float64(x); sigdigits=digits))

function print_estimate(io::IO, label::AbstractString, estimate)
    println(io, rpad(label, 34), " ", fmt(estimate[1]), " +/- ", fmt(estimate[2]; digits=3))
end

function write_summary(io::IO, measurements, analysis)
    println(io, "2D Ising block bootstrap tutorial")
    println(io, "L = $(measurements.L), beta = $(measurements.beta), update = heat bath")
    println(io, "measurements = $(length(measurements.energies)), measure_every = $(measurements.measure_every)")
    println(io, "nboot = $(analysis.nboot), rng = Xoshiro($(analysis.seed)), method = :mbb unless stated")
    println(io)

    println(io, "Ordinary bootstrap (ignores autocorrelation)")
    print_estimate(io, "energy per spin", analysis.ordinary.energy)
    print_estimate(io, "abs magnetization per spin", analysis.ordinary.abs_magnetization)
    print_estimate(io, "specific heat", analysis.ordinary.specific_heat)
    println(io)

    for (label, tau) in (("|m|", analysis.autocorrelation.abs_magnetization), ("energy", analysis.autocorrelation.energy))
        println(io, rpad("tau_int of $label", 34), " ", fmt(tau.tau_int; digits=3), " +/- ", fmt(tau.error; digits=2),
            " (window = ", tau.window, ")")
    end
    println(io, "block size = $(analysis.block_size)")
    println(io)

    println(io, "Block bootstrap")
    print_estimate(io, "energy per spin", analysis.block.energy)
    print_estimate(io, "abs magnetization per spin", analysis.block.abs_magnetization)
    print_estimate(io, "susceptibility chi'", analysis.block.susceptibility)
    print_estimate(io, "specific heat", analysis.block.specific_heat)
    print_estimate(io, "Binder ratio", analysis.block.binder_ratio)
    println(io, rpad("Binder ratio, 68% interval", 34), " [", fmt(analysis.binder_interval.lower), ", ", fmt(analysis.binder_interval.upper), "]")
    print_estimate(io, "d<|m|>/d beta (two series)", analysis.multi.dabsm_dbeta)
    println(io)

    println(io, "<|m|> with the three block methods")
    for (method, est) in analysis.methods
        print_estimate(io, "  method = :$method", est)
    end
    println(io)

    println(io, "Block scan of <|m|> (block, number of blocks, error)")
    for (b, k, e) in zip(analysis.scan.block_sizes, analysis.scan.nblocks, analysis.scan.errors)
        println(io, "  ", lpad(b, 4), "  ", lpad(k, 6), "  ", fmt(e; digits=3))
    end
    return nothing
end

function main()
    measurements = run_ising2d()
    analysis = analyze_measurements(measurements)
    write_summary(stdout, measurements, analysis)
    return nothing
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Ising2DBootstrapTutorial.main()
end
