# Cross-check of BlockBoots against BlockJackknife and linear error propagation
# (Gamma method) on 2D Ising measurements.
#
# The data are generated exactly as in BlockJackknife's tutorial
# (tutorials/ising2d_jackknife.jl: heat bath, L = 16, beta = 0.44, 200000
# sweeps, measurement every 5 sweeps, seed 20260515), so the Jackknife numbers
# can be compared with that tutorial directly.
#
# Usage (from the repository root):
#   julia --project=checks checks/ising_compare.jl [path/to/BlockJackknife] [outdir]
# Writes CSV files into outdir (default: results/).

using BlockBoots
using BlockJackknife
using Random
using Statistics

const JK_ROOT = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "..", "ref_BlockJackknife")
const OUTDIR = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "..", "results")
const NBOOT = 2000
const BLOCKS = [1, 2, 5, 10, 20, 50, 100, 200, 400, 800]
const METHODS = (:mbb, :nbb, :sb)

include(joinpath(JK_ROOT, "tutorials", "ising2d_jackknife.jl"))
using .Ising2DTutorial: run_ising2d, suggested_block_size

mkpath(OUTDIR)

t0 = time()
meas = run_ising2d()
println("generated $(length(meas.energies)) measurements in $(round(time() - t0; digits=1)) s")

N = meas.L^2
beta = meas.beta
e = meas.energies
m = meas.magnetizations
a = meas.abs_magnetizations
n = length(e)

# Observables. One-series observables are (name, data, f, influence), where the
# influence function u_i gives the linearized observable: f ≈ f̄ + mean(u - ū).
# Its error is the Gamma-method error sqrt(2 tau_int(u) var(u) / n).
sus(x) = N * beta * var(x, corrected=false)
heat(x) = N * beta^2 * var(x, corrected=false)
binder(x) = mean(x .^ 4) / mean(x .^ 2)^2
dabsm(x, y) = -N * (mean(x .* y) - mean(x) * mean(y))

function influence_binder(x)
    m2, m4 = mean(x .^ 2), mean(x .^ 4)
    return x .^ 4 ./ m2^2 .- 2 * m4 / m2^3 .* x .^ 2
end

observables = [
    (name="energy", series=(e,), f=mean, u=e, kind="linear"),
    (name="abs_magnetization", series=(a,), f=mean, u=a, kind="linear"),
    (name="susceptibility", series=(a,), f=sus, u=N * beta .* (a .- mean(a)) .^ 2, kind="nonlinear"),
    (name="specific_heat", series=(e,), f=heat, u=N * beta^2 .* (e .- mean(e)) .^ 2, kind="nonlinear"),
    (name="binder_ratio", series=(m,), f=binder, u=influence_binder(m), kind="nonlinear"),
    (name="dabsm_dbeta", series=(a, e), f=dabsm, u=-N .* (a .- mean(a)) .* (e .- mean(e)), kind="nonlinear (two series)"),
]

tau_a = bs_tau_int(a).tau_int
tau_e = bs_tau_int(e).tau_int
bchosen = suggested_block_size(max(tau_a, tau_e), n)
println("tau_int(|m|) = $(round(tau_a; digits=2)), tau_int(e) = $(round(tau_e; digits=2)), chosen block = $bchosen")

open(joinpath(OUTDIR, "ising_scan.csv"), "w") do io
    println(io, "observable,method,block,nblocks,value,error")
    for obs in observables
        for b in BLOCKS
            div(n, b) >= 2 || continue
            v, err = jk_meanerror(obs.f, obs.series...; block=b)
            println(io, join((obs.name, "jk", b, div(n, b), v, err), ","))
            for (k, method) in enumerate(METHODS)
                rng = Xoshiro(1000 * b + k)
                v, err = bs_meanerror(obs.f, obs.series...; block=b, nboot=NBOOT, rng=rng, method=method)
                println(io, join((obs.name, "bs_$method", b, div(n, b), v, err), ","))
            end
        end
        println("scanned $(obs.name) at $(round(time() - t0; digits=1)) s")
    end
end

# Summary at the chosen block size, with Gamma-method and naive (iid) errors.
open(joinpath(OUTDIR, "ising_summary.csv"), "w") do io
    println(io, "observable,kind,central,tau_int_u,err_gamma,tau_int_u_c20,err_gamma_c20,err_iid,block,err_jk,err_bs_mbb,err_bs_nbb,err_bs_sb,ci68_lo_mbb,ci68_hi_mbb")
    for obs in observables
        central = obs.f(obs.series...)
        tau = bs_tau_int(obs.u)
        err_iid = std(obs.u) / sqrt(n)
        err_gamma = sqrt(2 * tau.tau_int) * err_iid
        # Sokal's window with c = 6 can stop before a slow tail; c = 20 is a
        # longer window for comparison.
        tau20 = bs_tau_int(obs.u; c=20)
        err_gamma20 = sqrt(2 * tau20.tau_int) * err_iid
        err_jk = jk_meanerror(obs.f, obs.series...; block=bchosen)[2]
        errs = Float64[]
        local ci
        for (k, method) in enumerate(METHODS)
            rep = bs_replicas(obs.f, obs.series...; block=bchosen, nboot=NBOOT, rng=Xoshiro(77 + k), method=method)
            push!(errs, bs_error(rep.replicas))
            method === :mbb && (ci = bs_confint(rep.replicas))
        end
        println(io, join((obs.name, obs.kind, central, tau.tau_int, err_gamma, tau20.tau_int, err_gamma20, err_iid, bchosen, err_jk, errs..., ci.lower, ci.upper), ","))
    end
end

# Spread of the bootstrap error itself over independent seeds (nboot = NBOOT),
# compared with the expected relative spread 1 / sqrt(2 nboot).
open(joinpath(OUTDIR, "ising_seed_spread.csv"), "w") do io
    println(io, "observable,method,block,nseeds,mean_error,sd_error,rel_sd,expected_rel_sd")
    for obs in observables[[1, 4, 5]]
        for method in METHODS
            errs = [bs_meanerror(obs.f, obs.series...; block=bchosen, nboot=NBOOT, rng=Xoshiro(s), method=method)[2] for s in 1:20]
            println(io, join((obs.name, method, bchosen, 20, mean(errs), std(errs), std(errs) / mean(errs), 1 / sqrt(2 * NBOOT)), ","))
        end
    end
end

println("done in $(round(time() - t0; digits=1)) s; wrote CSV files to $OUTDIR")
