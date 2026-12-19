# Core bootstrap machinery shared by the scalar, vector, matrix, and histogram
# APIs. Ordinary bootstrap is block bootstrap with block size 1.
#
# Layout. As in BlockJackknife, with `block = b` the initial `n % b` samples are
# dropped, and the kept data x[first_kept:n] has length m = nblocks * b. Every
# bootstrap replica is a series of length m built from segments of the kept
# data:
#   :nbb  nblocks segments of length b, starting at 1, 1 + b, 1 + 2b, ...
#   :mbb  nblocks segments of length b, starting anywhere in 1:m-b+1
#   :sb   segments with geometric lengths of mean b, starting anywhere in 1:m,
#         wrapped around the end of the kept data, truncated to total length m
# For b = 1 all three are the ordinary bootstrap.

const _Data = Union{AbstractVector,AbstractMatrix}

function _require_block_size(block_size; name::String="block_size")
    block_size isa Integer && !(block_size isa Bool) || throw(ArgumentError("$name must be a positive integer"))
    block_size >= 1 || throw(ArgumentError("$name must be positive"))
    return Int(block_size)
end

function _optional_block_size(block)
    block === nothing && return nothing
    return _require_block_size(block; name="block")
end

# The bs_block_* functions take the block size as a positional argument. A
# `block` keyword in the same call would contradict it, so it is rejected
# instead of silently winning.
function _positional_block(block_size, kwargs)
    haskey(kwargs, :block) && throw(ArgumentError("the block size is the positional argument block_size; do not also pass the keyword block"))
    return _require_block_size(block_size)
end

function _require_nboot(nboot)
    nboot isa Integer && !(nboot isa Bool) || throw(ArgumentError("nboot must be an integer"))
    nboot >= 2 || throw(ArgumentError("nboot must be at least 2"))
    return Int(nboot)
end

function _method(method::Symbol)
    method in (:mbb, :moving, :moving_block) && return :mbb
    method in (:nbb, :nonoverlapping, :non_overlapping) && return :nbb
    method in (:sb, :stationary) && return :sb
    throw(ArgumentError("unsupported method: $method. Supported methods are :mbb (moving blocks), :nbb (non-overlapping blocks), and :sb (stationary bootstrap)"))
end
_method(method::AbstractString) = _method(Symbol(method))
_method(method) = throw(ArgumentError("method must be a Symbol such as :mbb, :nbb, or :sb"))

_nsamples(x::AbstractVector) = length(x)
_nsamples(x::AbstractMatrix) = size(x, 1)

_samples(x::AbstractVector, range) = x[range]
_samples(x::AbstractMatrix, range) = x[range, :]

# Returns (first_kept, nblocks, block_size).
function _layout(n::Integer, block)
    b = _optional_block_size(block)
    if b === nothing
        n >= 2 || throw(ArgumentError("bootstrap error requires at least two data points"))
        return 1, Int(n), 1
    end

    remainder = mod(n, b)
    nblocks = div(n - remainder, b)
    nblocks >= 2 || throw(ArgumentError("block bootstrap requires at least two blocks"))
    return remainder + 1, nblocks, b
end

function _common_nsamples(data::Tuple)
    for x in data
        Base.require_one_based_indexing(x)
    end

    n = _nsamples(first(data))
    for x in data
        _nsamples(x) == n || throw(ArgumentError("all data series must have the same number of samples"))
    end

    return n
end

# A resampling plan holds the layout and reusable segment buffers. Starts are
# positions in the kept data, 1:m.
struct _Plan{R<:AbstractRNG}
    rng::R
    method::Symbol
    first_kept::Int
    nblocks::Int
    b::Int
    m::Int
    starts::Vector{Int}
    lens::Vector{Int}
end

function _Plan(n::Integer, block, rng::AbstractRNG, method)
    first_kept, nblocks, b = _layout(n, block)
    return _Plan(rng, _method(method), first_kept, nblocks, b, nblocks * b, Int[], Int[])
end

# Number of failures before the first success, plus one: a geometric length
# with mean 1 / p, at least 1.
function _geometric_length(rng::AbstractRNG, p::Float64)
    p >= 1 && return 1
    u = 1 - rand(rng)  # in (0, 1]
    return floor(Int, log(u) / log1p(-p)) + 1
end

function _draw!(plan::_Plan)
    starts, lens = plan.starts, plan.lens
    empty!(starts)
    empty!(lens)
    rng, b, m, nblocks = plan.rng, plan.b, plan.m, plan.nblocks

    if plan.method === :nbb
        for _ in 1:nblocks
            push!(starts, (rand(rng, 1:nblocks) - 1) * b + 1)
            push!(lens, b)
        end
    elseif plan.method === :mbb
        for _ in 1:nblocks
            push!(starts, rand(rng, 1:m-b+1))
            push!(lens, b)
        end
    else  # :sb
        p = 1 / b
        total = 0
        while total < m
            len = min(_geometric_length(rng, p), m - total)
            push!(starts, rand(rng, 1:m))
            push!(lens, len)
            total += len
        end
    end

    return plan
end

# Indices into the original data for the current draw; length m.
function _fill_index!(idx::AbstractVector{Int}, plan::_Plan)
    pos = 0
    m, offset = plan.m, plan.first_kept - 1
    @inbounds for (s, len) in zip(plan.starts, plan.lens)
        for j in 0:len-1
            pos += 1
            idx[pos] = offset + mod(s - 1 + j, m) + 1
        end
    end
    return idx
end

_buffer(x::AbstractVector, m::Integer) = similar(x, m)
_buffer(x::AbstractMatrix, m::Integer) = similar(x, m, size(x, 2))

function _gather!(buf::AbstractVector, x::AbstractVector, idx)
    @inbounds for (k, i) in enumerate(idx)
        buf[k] = x[i]
    end
    return buf
end

function _gather!(buf::AbstractMatrix, x::AbstractMatrix, idx)
    @inbounds for (k, i) in enumerate(idx)
        @views buf[k, :] .= x[i, :]
    end
    return buf
end

# Buffers are reused, so results that are arrays are copied in case they alias
# the buffer, for example `x -> view(x, 1:3)`.
_detach(value::AbstractArray) = copy(value)
_detach(value) = value

_colmean(x::AbstractMatrix) = vec(mean(x; dims=1))

_default_statistic(::AbstractVector) = mean
_default_statistic(::AbstractMatrix) = _colmean

# The mean has an O(number of segments) replica from prefix sums of the
# centered data, so long histories need no copy per replica.
_is_linear_mean(statistic, data::Tuple{AbstractVector{<:Number}}) = statistic === mean
_is_linear_mean(statistic, data::Tuple{AbstractMatrix{<:Number}}) = statistic === _colmean
_is_linear_mean(statistic, data) = false

# prefix[k] = sum of the first k - 1 centered kept samples.
function _centered_prefix(x::AbstractVector, center)
    prefix = Vector{typeof(float(zero(eltype(x)) - center))}(undef, length(x) + 1)
    prefix[1] = zero(eltype(prefix))
    @inbounds for i in eachindex(x)
        prefix[i+1] = prefix[i] + (x[i] - center)
    end
    return prefix
end

function _centered_prefix(x::AbstractMatrix, center::AbstractVector)
    T = typeof(float(zero(eltype(x)) - zero(eltype(center))))
    prefix = zeros(T, size(x, 1) + 1, size(x, 2))
    @inbounds for j in axes(x, 2), i in axes(x, 1)
        prefix[i+1, j] = prefix[i, j] + (x[i, j] - center[j])
    end
    return prefix
end

# Sum of kept samples s, s+1, ..., s+len-1 (wrapped mod m), with len <= m.
function _segment_sum(prefix::AbstractVector, s, len, m)
    e = s + len - 1
    e <= m && return prefix[e+1] - prefix[s]
    return (prefix[m+1] - prefix[s]) + prefix[e-m+1]
end

function _linear_mean_replica(prefix::AbstractVector, center, plan::_Plan)
    acc = zero(eltype(prefix))
    for (s, len) in zip(plan.starts, plan.lens)
        acc += _segment_sum(prefix, s, len, plan.m)
    end
    return center + acc / plan.m
end

function _linear_mean_replica(prefix::AbstractMatrix, center::AbstractVector, plan::_Plan)
    acc = zeros(eltype(prefix), size(prefix, 2))
    m = plan.m
    @inbounds for (s, len) in zip(plan.starts, plan.lens)
        e = s + len - 1
        for j in eachindex(acc)
            acc[j] += e <= m ? prefix[e+1, j] - prefix[s, j] :
                      (prefix[m+1, j] - prefix[s, j]) + prefix[e-m+1, j]
        end
    end
    return center .+ acc ./ m
end

function _replicas(statistic, data::Tuple, block, nboot, rng, method)
    n = _common_nsamples(data)
    nboot = _require_nboot(nboot)
    plan = _Plan(n, block, rng, method)
    first_kept = plan.first_kept

    kept = first_kept == 1 ? data : map(x -> _samples(x, first_kept:n), data)
    central = statistic(kept...)

    if _is_linear_mean(statistic, data)
        prefix = _centered_prefix(only(kept), central)
        replicas = map(1:nboot) do _
            _draw!(plan)
            _linear_mean_replica(prefix, central, plan)
        end
        return (central=central, replicas=replicas)
    end

    idx = Vector{Int}(undef, plan.m)
    buffers = map(x -> _buffer(x, plan.m), data)
    replicas = map(1:nboot) do _
        _draw!(plan)
        _fill_index!(idx, plan)
        for (buf, x) in zip(buffers, data)
            _gather!(buf, x, idx)
        end
        _detach(statistic(buffers...))
    end

    return (central=central, replicas=replicas)
end

# Squares and square roots taken separately for real and imaginary parts, so a
# complex observable gets the error complex(err_real, err_imag).
_sqparts(x::Real) = abs2(x)
_sqparts(z::Complex) = complex(abs2(real(z)), abs2(imag(z)))
_sqrtparts(x::Real) = sqrt(x)
_sqrtparts(z::Complex) = complex(sqrt(real(z)), sqrt(imag(z)))

function _check_replicas(replicas::AbstractVector)
    length(replicas) >= 2 || throw(ArgumentError("at least two bootstrap replicas are required"))
    return length(replicas)
end

"""
    bs_error(replicas::AbstractVector) -> error

Bootstrap error computed from bootstrap replicas `θ*_i`, `i = 1, ..., B`:

    sqrt(1 / (B - 1) * sum_i (θ*_i - θ̄*)^2),   θ̄* = mean(θ*_i),

the standard deviation of the replicas. Replicas may be real numbers, complex
numbers, or arrays of the same shape. Arrays give an elementwise error. Complex
values give `complex(error of real part, error of imaginary part)`.

Example:
```julia
rep = bs_replicas(data; block=4, rng=Xoshiro(1))
bs_error(rep.replicas) == bs_meanerror(data; block=4, rng=Xoshiro(1))[2]
```
"""
function bs_error(replicas::AbstractVector)
    n = _check_replicas(replicas)
    center = mean(replicas)
    sumsq = sum(r -> _sqparts.(r .- center), replicas)
    return _sqrtparts.(sumsq ./ (n - 1))
end

"""
    bs_cov(replicas::AbstractVector) -> Matrix

Bootstrap covariance matrix computed from real-valued bootstrap replicas:

    1 / (B - 1) * sum_i (θ*_i - θ̄*) (θ*_i - θ̄*)^T.

Each replica may be a real number or a real array. Arrays are flattened with
`vec`, so the result has size `length(θ) × length(θ)`. The diagonal equals
`bs_error(replicas) .^ 2`. Use this matrix for correlated fits.
"""
function bs_cov(replicas::AbstractVector)
    n = _check_replicas(replicas)
    vectors = [_real_vector(r) for r in replicas]
    dim = length(first(vectors))
    all(v -> length(v) == dim, vectors) || throw(ArgumentError("all replicas must have the same length"))

    center = mean(vectors)
    cov = zeros(Float64, dim, dim)
    for v in vectors
        d = v .- center
        cov .+= d * d'
    end

    return cov ./ (n - 1)
end

_real_vector(x::Real) = [Float64(x)]
_real_vector(x::AbstractArray{<:Real}) = Float64.(vec(x))
_real_vector(x) = throw(ArgumentError("bs_cov requires real-valued replicas; split complex observables into real and imaginary parts"))

"""
    bs_confint(replicas::AbstractVector; level=0.6827) -> (lower, upper)

Percentile confidence interval of real-valued bootstrap replicas: the
`(1 - level) / 2` and `(1 + level) / 2` quantiles. The default level is the
probability of a normal variable within one standard deviation, so for a
Gaussian distribution of replicas `(upper - lower) / 2 ≈ bs_error(replicas)`.
Asymmetric intervals show a skewed distribution of the observable.

Replicas may be real numbers or real arrays of the same shape; arrays give
elementwise intervals. This function has no Jackknife counterpart.
"""
function bs_confint(replicas::AbstractVector; level::Real=0.6827)
    _check_replicas(replicas)
    0 < level < 1 || throw(ArgumentError("level must satisfy 0 < level < 1"))
    probs = ((1 - level) / 2, (1 + level) / 2)
    return _confint(replicas, probs)
end

function _confint(replicas::AbstractVector{<:Real}, probs)
    q = quantile(replicas, collect(probs))
    return (lower=q[1], upper=q[2])
end

function _confint(replicas::AbstractVector{<:AbstractArray{<:Real}}, probs)
    shape = size(first(replicas))
    all(r -> size(r) == shape, replicas) || throw(ArgumentError("all replicas must have the same shape"))
    lower = similar(first(replicas), Float64)
    upper = similar(first(replicas), Float64)
    column = Vector{Float64}(undef, length(replicas))
    for k in eachindex(first(replicas))
        for (i, r) in enumerate(replicas)
            column[i] = r[k]
        end
        q = quantile(column, collect(probs))
        lower[k], upper[k] = q[1], q[2]
    end
    return (lower=lower, upper=upper)
end

_confint(replicas, probs) = throw(ArgumentError("bs_confint requires real-valued replicas"))
