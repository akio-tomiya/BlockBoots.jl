# Estimators: bs_replicas, bs_meanerror, bs_meancov, and the explicit block API.
# Every resampling function takes the keywords
#   block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb.

const _Key = Union{AbstractString,Symbol}

function _observable_function(key::_Key)
    KEY = String(key)
    return if KEY in ("mean", "average")
        mean
    elseif KEY in ("sus", "susceptibility")
        x -> var(x, corrected=false)
    elseif KEY in ("binder", "bin")
        x -> mean(x .^ 4) / mean(x .^ 2)^2
    else
        throw(ArgumentError("unsupported observable key: $KEY. Supported keys are \"mean\", \"average\", \"sus\", \"susceptibility\", \"binder\", and \"bin\""))
    end
end

"""
    bs_replicas(data; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central, replicas)
    bs_replicas(data, func_or_key; ...) -> (central, replicas)
    bs_replicas(func, data1, data2, ...; ...) -> (central, replicas)

Returns the central value and the `nboot` bootstrap replicas `θ*_i` as a named
tuple. Pass the replicas to `bs_error`, `bs_cov`, or `bs_confint`, or to a
later fit that needs one value per bootstrap sample.

`data` is a vector with one entry per sample (configuration), or a matrix whose
rows are samples, such as a correlator `C[config, t]`. For a matrix the default
statistic is the column mean.

With several data series, `func` receives one argument per series, and every
replica uses the same resampled indices for all series, so the correlations
between the series are kept. Do-block syntax works:

```julia
rep = bs_replicas(A, B; block=10) do a, b
    mean(a) / mean(b)
end
rep.central, bs_error(rep.replicas)
```

Keywords:
- `block`: block length. `nothing` (default) is the ordinary bootstrap. With
  `block`, the initial `length(data) % block` samples are dropped, for both the
  central value and the replicas, as in BlockJackknife.
- `nboot`: number of replicas.
- `rng`: random number generator. Pass a seeded generator such as
  `Xoshiro(1)` to reproduce the replicas.
- `method`: `:mbb` moving blocks (default), `:nbb` non-overlapping blocks,
  `:sb` stationary bootstrap with geometric block lengths of mean `block`.

The central value is `func` applied to all kept samples, not the mean of the
replicas.

Two properties to keep in mind:
- With few blocks the bootstrap error is smaller than the block Jackknife
  error. For the mean with `:nbb` and `k` blocks, the expected bootstrap
  variance is `(k - 1) / k` times the Jackknife variance. Use enough blocks
  (say 50 or more) before trusting either.
- With `:mbb`, samples near the two ends of the kept data enter fewer blocks
  than the others, so the mean of the replicas differs from the central value
  for data with a trend or a slow drift. `bs_error` measures the spread around
  the mean of the replicas and is unaffected, but a `bs_confint` interval is
  then not centered on the central value.
"""
function bs_replicas(statistic::Function, data1::_Data, data::_Data...; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return _replicas(statistic, (data1, data...), block, nboot, rng, method)
end

bs_replicas(data::_Data; kwargs...) = bs_replicas(_default_statistic(data), data; kwargs...)
bs_replicas(data::_Data, func::Function; kwargs...) = bs_replicas(func, data; kwargs...)
bs_replicas(data::_Data, key::_Key; kwargs...) = bs_replicas(_observable_function(key), data; kwargs...)

function _meanerror(statistic, data::Tuple, block, nboot, rng, method)
    rep = _replicas(statistic, data, block, nboot, rng, method)
    return rep.central, bs_error(rep.replicas)
end

"""
    bs_meanerror(input_data; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates the mean and bootstrap error for the given data.
Set `block` to an integer to use block bootstrap.

`input_data` is usually a real vector with one value per sample. It may also be
a complex vector, a vector of vectors, or a matrix whose rows are samples. For a
matrix, the result is the column mean and its elementwise error.

The mean of a replica is computed from prefix sums in O(number of blocks), so
long Monte Carlo histories are fine.

See `bs_replicas` for the keywords. Returns `(central_value, error)`.
"""
function bs_meanerror(input_data::_Data; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return _meanerror(_default_statistic(input_data), (input_data,), block, nboot, rng, method)
end

"""
    bs_meanerror(input_data, func::Function; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates `func(input_data)` and its bootstrap error.
`func` maps one sample vector (or a matrix of sample rows) to a scalar, a
complex number, or an array. Arrays give an elementwise error.
Set `block` to an integer to use block bootstrap.

Example:
```julia
bs_meanerror(data, x -> mean(x .^ 2))
bs_meanerror(data, x -> mean(x .^ 2); block=2)
bs_meanerror(data, x -> var(x, corrected=false))
bs_meanerror(data, x -> [mean(x), mean(x .^ 2)])  # vector-valued
```

Memory use is O(N): one resample buffer is reused for all replicas.
The time is `nboot` calls of `func` on series of length N.
"""
function bs_meanerror(input_data::_Data, func::Function; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return _meanerror(func, (input_data,), block, nboot, rng, method)
end

"""
    bs_meanerror(input_data, KEY; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates the mean and bootstrap error for statistical observables based on a
specified keyword. `KEY` may be a `String`, another `AbstractString`, or a
`Symbol`. Set `block` to an integer to use block bootstrap.

Supported keys:
- `"mean"` or `"average"`: `mean(x)`
- `"sus"` or `"susceptibility"`: `var(x, corrected=false)`
- `"binder"` or `"bin"`: Binder ratio, defined in BlockBoots as
  `mean(x .^ 4) / mean(x .^ 2)^2`

Unsupported keys throw an `ArgumentError`.
"""
function bs_meanerror(input_data::_Data, KEY::_Key; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return _meanerror(_observable_function(KEY), (input_data,), block, nboot, rng, method)
end

"""
    bs_meanerror(func::Function, data1, data2, ...; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Bootstrap estimate of an observable built from several correlated series, for
example `mean(A) / mean(B)` where `A` and `B` were measured on the same
configurations. Every replica resamples the same indices from all series, so
their correlations enter the error.

```julia
ratio, ratio_err = bs_meanerror((a, b) -> mean(a) / mean(b), A, B; block=10)

ratio, ratio_err = bs_meanerror(A, B; block=10) do a, b
    mean(a) / mean(b)
end
```

All series must have the same number of samples. Matrices are allowed; their
rows are samples.
"""
function bs_meanerror(func::Function, data1::_Data, data::_Data...; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return _meanerror(func, (data1, data...), block, nboot, rng, method)
end

"""
    bs_meancov(data; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, covariance)
    bs_meancov(data, func_or_key; ...) -> (central_value, covariance)
    bs_meancov(func, data1, data2, ...; ...) -> (central_value, covariance)

Like `bs_meanerror`, but returns the bootstrap covariance matrix of a real,
possibly vector-valued, observable. The central value is returned as computed;
the covariance has size `length(central) × length(central)`.

Example: effective mass from a correlator `C[config, t]`,
```julia
meff(c) = (ct = vec(mean(c; dims=1)); log.(ct[1:end-1] ./ ct[2:end]))
m, cov = bs_meancov(C, meff; block=4)
```
"""
function bs_meancov(func::Function, data1::_Data, data::_Data...; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    rep = _replicas(func, (data1, data...), block, nboot, rng, method)
    return rep.central, bs_cov(rep.replicas)
end

bs_meancov(data::_Data; kwargs...) = bs_meancov(_default_statistic(data), data; kwargs...)
bs_meancov(data::_Data, func::Function; kwargs...) = bs_meancov(func, data; kwargs...)
bs_meancov(data::_Data, key::_Key; kwargs...) = bs_meancov(_observable_function(key), data; kwargs...)

"""
    bs_block_meanerror(input_data, block_size::Integer; nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates the mean and block bootstrap error for the given data array.
Equivalent to `bs_meanerror(input_data; block=block_size, ...)`.

`block_size` must be a positive integer. Passing the keyword `block` as well
throws an `ArgumentError`, and so do the other `bs_block_*` functions.
"""
function bs_block_meanerror(input_data::_Data, block_size; kwargs...)
    return bs_meanerror(input_data; kwargs..., block=_positional_block(block_size, kwargs))
end

"""
    bs_block_meanerror(input_data, block_size::Integer, func::Function; nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates a custom statistic and its block bootstrap error.
Equivalent to `bs_meanerror(input_data, func; block=block_size, ...)`.
"""
function bs_block_meanerror(input_data::_Data, block_size, func::Function; kwargs...)
    return bs_meanerror(input_data, func; kwargs..., block=_positional_block(block_size, kwargs))
end

"""
    bs_block_meanerror(input_data, block_size::Integer, KEY; nboot=1000, rng=Random.default_rng(), method=:mbb) -> (central_value, error)

Calculates a predefined observable and its block bootstrap error.
Equivalent to `bs_meanerror(input_data, KEY; block=block_size, ...)`.

Uses the same keys as `bs_meanerror`. `"binder"` and `"bin"` mean the Binder
ratio, defined in BlockBoots as `mean(x .^ 4) / mean(x .^ 2)^2`.
"""
function bs_block_meanerror(input_data::_Data, block_size, KEY::_Key; kwargs...)
    return bs_meanerror(input_data, KEY; kwargs..., block=_positional_block(block_size, kwargs))
end
