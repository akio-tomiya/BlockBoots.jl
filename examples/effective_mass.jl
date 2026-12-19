# Effective mass from a correlator C[config, t] with block bootstrap errors,
# a covariance matrix for correlated fits, and percentile intervals.
using BlockBoots
using Random
using Statistics

rng = Xoshiro(20261219)

# A toy correlator with autocorrelation along the Monte Carlo history:
# the noise of configuration i is an AR(1) process with coefficient 0.8.
nconf, nt, mass = 2000, 12, 0.3
noise = zeros(nconf, nt)
noise[1, :] = randn(rng, nt)
for i in 2:nconf
    noise[i, :] = 0.8 .* noise[i-1, :] .+ 0.6 .* randn(rng, nt)
end
C = [exp(-mass * t) * (1 + 0.05 * noise[i, t+1]) for i in 1:nconf, t in 0:nt-1]

meff(c) = (ct = vec(mean(c; dims=1)); log.(ct[1:end-1] ./ ct[2:end]))

m, m_err = bs_meanerror(C, meff; block=40, rng=Xoshiro(1))
m, m_cov = bs_meancov(C, meff; block=40, rng=Xoshiro(1))
rep = bs_replicas(C, meff; block=40, rng=Xoshiro(1))
ci = bs_confint(rep.replicas)

println(" t   m_eff     error    68% interval")
for t in eachindex(m)
    println(lpad(t - 1, 2), "  ", round(m[t]; digits=5), "  ", round(m_err[t]; digits=5),
        "  [", round(ci.lower[t]; digits=5), ", ", round(ci.upper[t]; digits=5), "]")
end
println("covariance size: ", size(m_cov))
