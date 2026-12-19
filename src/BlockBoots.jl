"""
    BlockBoots

Small tools for ordinary bootstrap, block bootstrap, histogram error
estimates, and autocorrelation analysis, with the same interface as
BlockJackknife.jl (`jk_*` there, `bs_*` here). Use Julia help mode, for example
`?bs_meanerror`, or call `bs_help()` for a short overview.
"""
module BlockBoots

using Random
using Statistics

export bs_index_set, bs_index, bs_meanerror
export bs_block_index_set, bs_block_index, bs_block_meanerror
export bs_replicas, bs_error, bs_cov, bs_meancov, bs_confint
export bs_histogram, bs_block_histogram
export bs_hist, bs_block_hist
export bs_autocorr, bs_tau_int, bs_block_scan
export bs_help

const _HELP_EN = """
BlockBoots quick help

Ordinary bootstrap:
  bs_meanerror(data)
  bs_meanerror(data, key)
  bs_meanerror(data, func)

Use block bootstrap by setting the block keyword:
  bs_meanerror(data; block=2)
  bs_meanerror(data, key; block=2)
  bs_meanerror(data, func; block=2)

Bootstrap keywords (all functions that resample):
  nboot=1000                     number of bootstrap replicas
  rng=Random.default_rng()       pass e.g. Xoshiro(1) for reproducible results
  method=:mbb                    :mbb  moving blocks (Kuensch 1989), default
                                 :nbb  non-overlapping blocks (Carlstein 1986);
                                       same blocks as block Jackknife
                                 :sb   stationary bootstrap (Politis-Romano
                                       1994); block is the mean block length

Several correlated series (common bootstrap resamples):
  bs_meanerror((a, b) -> mean(a) / mean(b), A, B; block=2)
  bs_meanerror(A, B; block=2) do a, b
      mean(a) / mean(b)
  end

Vector-valued observables and matrices (rows are samples):
  bs_meanerror(C)                      # column means of C[config, t]
  bs_meancov(f, data; block=2)         # central value and covariance
  rep = bs_replicas(f, data; block=2)  # rep.central, rep.replicas
  bs_error(rep.replicas), bs_cov(rep.replicas), bs_confint(rep.replicas)

Histogram with error bars:
  bs_hist(samples; bins=20)
  bs_hist(samples; bins=edges)
  bs_hist(samples; bins=20, block=2)

Autocorrelation:
  bs_autocorr(x, max_lag)
  bs_tau_int(x)                        # automatic windowing
  bs_block_scan(x; blocks=1:50)

Supported keys (String or Symbol):
  "mean", "average"          -> mean(x)
  "sus", "susceptibility"    -> var(x, corrected=false)
  "binder", "bin"            -> Binder ratio, defined here as
                                mean(x .^ 4) / mean(x .^ 2)^2

Histogram results have:
  hist.edges, hist.centers, hist.values, hist.errors
"""

"""
    bs_help([io::IO=stdout]) -> nothing

Prints a short English BlockBoots help message.
"""
function bs_help(io::IO=stdout)
    print(io, _HELP_EN)
    return nothing
end

include("core.jl")
include("indices.jl")
include("meanerror.jl")
include("histogram.jl")
include("autocorr.jl")

end
