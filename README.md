<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img alt="BlockBoots" src="docs/src/assets/logo.svg" width="460">
  </picture>
</p>

[![CI](https://github.com/akio-tomiya/BlockBoots.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/akio-tomiya/BlockBoots.jl/actions/workflows/CI.yml)

**Author**: A. Tomiya

[Japanese manual](README.ja.md)

BlockBoots is a small Julia package for the error analysis of autocorrelated
Monte Carlo histories, such as Markov-chain Monte Carlo or lattice QCD
measurements, with block bootstrap resampling. Its interface follows
[BlockJackknife.jl](https://github.com/akio-tomiya/BlockJackknife.jl): every
`jk_*` function has a `bs_*` counterpart with the same arguments, keywords,
predefined keys, and return values, so an analysis can switch between the two by
changing the prefix.

The package depends only on Julia's standard `Random` and `Statistics`
libraries. Memory use is O(N) in the number of samples. The mean of a
bootstrap replica is computed from prefix sums, so long histories are fine.

## Installation

The package is not registered yet. Install from GitHub:

```julia
pkg> add https://github.com/akio-tomiya/BlockBoots.jl
```

## Quick start

```julia
using BlockBoots
using Random
using Statistics

data = randn(10_000)
A = 3 .+ data .+ 0.1 .* randn(10_000)   # two series measured on the same samples
B = 2 .+ data .+ 0.1 .* randn(10_000)

bs_meanerror(data)                                  # mean and bootstrap error
bs_meanerror(data; block=50)                        # block bootstrap
bs_meanerror(data, x -> var(x, corrected=false))    # nonlinear observable
bs_meanerror(data, "binder"; block=50)              # predefined key
bs_meanerror(A, B; block=50) do a, b                # several correlated series
    mean(a) / mean(b)
end

bs_meanerror(data; block=50, nboot=4000, rng=Xoshiro(1))  # reproducible
```

Every estimator returns `(central_value, error)`. The central value is the
statistic of the full sample; the error is the standard deviation of the
bootstrap replicas.

## Bootstrap keywords

All functions that resample take these keywords in addition to `block`:

| keyword | default | meaning |
| --- | --- | --- |
| `nboot` | `1000` | number of bootstrap replicas |
| `rng` | `Random.default_rng()` | random number generator; pass a seeded one, e.g. `Xoshiro(1)`, to reproduce results |
| `method` | `:mbb` | how blocks are drawn, see below |

With `block = b`, the initial `N % b` samples are dropped, as in
BlockJackknife, and every replica is a series of the same length as the kept
data. The methods are

- `:mbb` (default): moving block bootstrap (Künsch 1989). Blocks of length `b`
  start at any position.
- `:nbb`: non-overlapping block bootstrap (Carlstein 1986). The blocks are the
  ones that block Jackknife leaves out. For the mean, the bootstrap variance is
  `(k - 1) / k` times the block Jackknife variance, with `k` blocks, in
  expectation over the random draws.
- `:sb`: stationary bootstrap (Politis and Romano 1994). Block lengths are
  geometric with mean `b`, and blocks wrap around the end of the data.

For `block = nothing` (or `1`) all three are the ordinary bootstrap. The moving
block bootstrap is the default because, for the same block length, its
variance estimate fluctuates less than the non-overlapping one, and the
stationary bootstrap has a larger mean squared error (Lahiri 1999).

The bootstrap error carries its own Monte Carlo uncertainty, of relative size
about `1 / sqrt(2 nboot)` (1.6% for `nboot = 2000`).

## Functions

| BlockBoots | BlockJackknife | |
| --- | --- | --- |
| `bs_meanerror` | `jk_meanerror` | central value and error |
| `bs_block_meanerror` | `jk_block_meanerror` | same with a positional block size |
| `bs_replicas` | `jk_replicas` | central value and the replicas |
| `bs_error`, `bs_cov` | `jk_error`, `jk_cov` | error and covariance from replicas |
| `bs_meancov` | `jk_meancov` | central value and covariance |
| `bs_confint` | (none) | percentile interval of the replicas |
| `bs_hist`, `bs_histogram`, `bs_block_hist`, `bs_block_histogram` | `jk_hist`, ... | histogram with error bars |
| `bs_autocorr`, `bs_tau_int` | `jk_autocorr`, `jk_tau_int` | autocorrelation function and time (identical) |
| `bs_block_scan` | `jk_block_scan` | errors for several block sizes |
| `bs_index`, `bs_index_set`, `bs_block_index`, `bs_block_index_set` | `jk_index`, ... | explicit resampled index sets |
| `bs_help` | `jk_help` | short help |

`bs_error` uses `1 / (B - 1)` with `B = nboot`; `jk_error` uses `(n - 1) / n`.
The `bs_block_*` functions take the block size positionally and reject a
`block` keyword. The default block sizes of `bs_block_scan` are spaced
logarithmically (1, 2, 3, 6, 10, 18, ..., `N ÷ 10`), not every size as in
`jk_block_scan`, because each bootstrap estimate costs `nboot` evaluations.
Predefined keys are `"mean"`/`"average"`, `"sus"`/`"susceptibility"`
(`var(x, corrected=false)`), and `"binder"`/`"bin"` (`mean(x .^ 4) / mean(x .^ 2)^2`).

## Checks against block Jackknife and error propagation

`checks/ising_compare.jl` generates the 2D Ising data of BlockJackknife's
tutorial (heat bath, L = 16, beta = 0.44, 40000 measurements) and compares,
for the energy, `<|m|>`, the susceptibility, the specific heat, the Binder
ratio, and `d<|m|>/d beta` from two series, the errors of block Jackknife, the
three block bootstraps, and linear error propagation with the integrated
autocorrelation time (Gamma method). The results are in `results/`.

## Tutorial, examples, and documentation

- [`tutorials/README.md`](tutorials/README.md) is a Japanese tutorial on the 2D
  Ising model: ordinary and block bootstrap, the three block methods, the
  choice of the block size, and the distribution of replicas with percentile
  intervals. Run `julia --project=. tutorials/ising2d_bootstrap.jl`.
- [`examples/effective_mass.jl`](examples/effective_mass.jl): effective mass
  from a correlator `C[config, t]` with errors, covariance, and intervals.
- [`examples/histogram_errorbars.jl`](examples/histogram_errorbars.jl):
  histogram with block bootstrap error bars, drawn with Plots.jl.
- `docs/` builds a Documenter site: `julia --project=docs docs/make.jl`.

## License

MIT
