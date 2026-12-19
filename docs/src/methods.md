# Block bootstrap

## Ordinary bootstrap

From ``N`` samples ``x_1, \dots, x_N``, draw ``N`` samples with replacement,
compute the statistic ``\theta`` on them, and repeat ``B`` times (`nboot`).
The bootstrap error is the standard deviation of the replicas,

```math
\delta\theta = \sqrt{\frac{1}{B-1}\sum_{i=1}^{B}\left(\theta^*_i - \bar\theta^*\right)^2}.
```

The central value is ``\theta`` of the full sample. The error itself
fluctuates with ``B``, by about ``1/\sqrt{2B}`` in relative size.

## Blocks

Drawing single samples destroys the autocorrelation of a Monte Carlo history,
and the error of a mean comes out too small by about ``\sqrt{2\tau_\mathrm{int}}``.
The block bootstrap draws contiguous blocks of length ``b`` instead. With
`block = b`, the initial ``N \bmod b`` samples are dropped, as in
BlockJackknife, and every replica has the length ``m = kb`` of the kept data,
with ``k`` blocks.

| `method` | reference | blocks |
| --- | --- | --- |
| `:mbb` (default) | Künsch (1989) | ``k`` blocks of length ``b`` starting at any of ``m-b+1`` positions |
| `:nbb` | Carlstein (1986) | ``k`` blocks drawn from the ``k`` non-overlapping blocks |
| `:sb` | Politis and Romano (1994) | geometric lengths with mean ``b``, starting anywhere, wrapped around the end, truncated to total length ``m`` |

For the mean, the expected non-overlapping bootstrap variance over the draws is
``(k-1)/k`` times the block Jackknife variance; with a finite `nboot` the two
differ by the fluctuation of the replicas. With few blocks the bootstrap error
is therefore smaller than the Jackknife error. The moving block bootstrap is
the default: for the same ``b`` its variance estimate fluctuates less than the
non-overlapping one, and the stationary bootstrap has a larger mean squared
error (Lahiri 1999).

With `:mbb`, samples near the two ends of the kept data enter fewer blocks
than the others. For data with a trend or a slow drift, the mean of the
replicas then differs from the central value. [`bs_error`](@ref) is the spread
around the mean of the replicas and is not affected, but an interval from
[`bs_confint`](@ref) is then not centered on the central value.

Choose ``b`` as for block Jackknife: measure ``\tau_\mathrm{int}`` with
[`bs_tau_int`](@ref), take ``b`` of order ``20\,\tau_\mathrm{int}``, and check
with [`bs_block_scan`](@ref) that the error has reached a plateau.

## Cost

Memory is ``O(N)``: one resample buffer is reused. The mean of a replica is
computed from prefix sums of the centered data in ``O(k)`` operations; any
other statistic costs one call on a series of length ``m`` per replica.

## References

- E. Carlstein, Ann. Statist. 14, 1171 (1986).
- H. R. Künsch, Ann. Statist. 17, 1217 (1989).
- D. N. Politis and J. P. Romano, J. Amer. Statist. Assoc. 89, 1303 (1994).
- S. N. Lahiri, Ann. Statist. 27, 386 (1999).
- U. Wolff, Comput. Phys. Commun. 156, 143 (2004).
