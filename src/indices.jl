# Explicit bootstrap index sets. The estimators do not use these functions,
# because storing every resample needs O(nboot × N) memory. They are kept for
# users who want to resample by hand.

"""
    bs_index(input_data::AbstractVector; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> Vector{Vector{Int}}

Generates bootstrap index resamples directly from the input data.
Set `block` to an integer to generate block bootstrap resamples.

Returns:
`Vector{Vector{Int}}` with `nboot` elements. Each element lists the indices of
one resampled series, of length `length(input_data)` (or the length after
dropping the initial `length(input_data) % block` samples). All resamples are
stored, so memory grows as `nboot * length(input_data)`. The estimators such as
`bs_meanerror` do not call this function.

Unlike `jk_index`, which returns an empty set for a single sample, this
function needs at least two samples (two blocks with `block`) and throws an
`ArgumentError` otherwise, as the estimators do.

Example:
```julia
using Random
bs_index([10.0, 20.0, 30.0, 40.0]; block=2, nboot=3, rng=Xoshiro(1), method=:nbb)
# three resamples, each made of the blocks [1, 2] and [3, 4]
```
"""
function bs_index(input_data::AbstractVector; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    return bs_index_set(1:length(input_data); block=block, nboot=nboot, rng=rng, method=method)
end

"""
    bs_index_set(index::AbstractVector{<:Integer}; block=nothing, nboot=1000, rng=Random.default_rng(), method=:mbb) -> Vector{Vector{Int}}

Generates bootstrap resamples of the given array of indices. Each resample is a
vector of elements of `index`. Set `block` to an integer to resample blocks of
consecutive elements.

Example:
```julia
using Random
bs_index_set(1:4; nboot=2, rng=Xoshiro(1))
```
"""
function bs_index_set(index::AbstractVector{<:Integer}; block=nothing, nboot=1000, rng::AbstractRNG=Random.default_rng(), method=:mbb)
    Base.require_one_based_indexing(index)
    nboot = _require_nboot(nboot)
    plan = _Plan(length(index), block, rng, method)
    idx = Vector{Int}(undef, plan.m)

    resamples = Vector{Vector{Int}}()
    sizehint!(resamples, nboot)
    for _ in 1:nboot
        _draw!(plan)
        _fill_index!(idx, plan)
        push!(resamples, Int[index[i] for i in idx])
    end

    return resamples
end

"""
    bs_block_index(input_data::AbstractVector, block_size::Integer; nboot=1000, rng=Random.default_rng(), method=:mbb) -> Vector{Vector{Int}}

Generates block bootstrap index resamples directly from the input data.
Equivalent to `bs_index(input_data; block=block_size, ...)`.
"""
function bs_block_index(input_data::AbstractVector, block_size; kwargs...)
    return bs_index(input_data; kwargs..., block=_positional_block(block_size, kwargs))
end

"""
    bs_block_index_set(index::AbstractVector{<:Integer}, block_size::Integer; nboot=1000, rng=Random.default_rng(), method=:mbb) -> Vector{Vector{Int}}

Generates block bootstrap resamples of the given array of indices.
Equivalent to `bs_index_set(index; block=block_size, ...)`.

If `length(index)` is not divisible by `block_size`, the initial remainder is
dropped before making blocks.
"""
function bs_block_index_set(index::AbstractVector{<:Integer}, block_size; kwargs...)
    return bs_index_set(index; kwargs..., block=_positional_block(block_size, kwargs))
end
