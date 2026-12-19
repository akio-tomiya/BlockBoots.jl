```@raw html
<p align="center">
  <img alt="BlockBoots" src="assets/logo.svg" width="460">
</p>
```

# BlockBoots.jl

BlockBoots estimates statistical errors of autocorrelated Monte Carlo
histories, such as Markov-chain Monte Carlo or lattice QCD measurements, with
block bootstrap resampling. Its interface follows
[BlockJackknife.jl](https://github.com/akio-tomiya/BlockJackknife.jl): every
`jk_*` function has a `bs_*` counterpart with the same arguments, keywords,
predefined keys, and return values.

## Installation

```julia
pkg> add https://github.com/akio-tomiya/BlockBoots.jl
```

## Quick start

```@example quick
using BlockBoots, Random, Statistics

rng = Xoshiro(1)
x = zeros(20_000)                      # AR(1) series, tau_int = 9.5
for i in 2:length(x)
    x[i] = 0.9 * x[i-1] + randn(rng)
end

bs_meanerror(x; rng=Xoshiro(2))                       # ordinary bootstrap
```

```@example quick
bs_meanerror(x; block=200, rng=Xoshiro(2))            # block bootstrap
```

```@example quick
bs_meanerror(x, "binder"; block=200, rng=Xoshiro(2))  # predefined key
```

```@example quick
y = x .+ randn(rng, length(x))
bs_meanerror(x, y; block=200, rng=Xoshiro(2)) do a, b # several series
    mean(a .^ 2) / mean(b .^ 2)
end
```

Every estimator returns `(central_value, error)`. The central value is the
statistic of the full sample, and the error is the standard deviation of the
bootstrap replicas.

## Switching from BlockJackknife

Replace the prefix `jk_` with `bs_`. The bootstrap functions take three more
keywords:

| keyword | default | meaning |
| --- | --- | --- |
| `nboot` | `1000` | number of replicas |
| `rng` | `Random.default_rng()` | random number generator; a seeded one reproduces the result |
| `method` | `:mbb` | `:mbb` moving blocks, `:nbb` non-overlapping blocks, `:sb` stationary bootstrap |

`bs_confint` (percentile interval of the replicas) has no Jackknife
counterpart. `bs_autocorr` and `bs_tau_int` are the same as `jk_autocorr` and
`jk_tau_int`.
