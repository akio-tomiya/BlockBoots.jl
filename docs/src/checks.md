# Checks on the 2D Ising model

`checks/ising_compare.jl` generates the data of BlockJackknife's tutorial
(heat bath, ``L = 16``, ``\beta = 0.44``, 40000 measurements) and compares, for
six observables, the errors of block Jackknife, the three block bootstraps
(`nboot = 2000`), and linear error propagation with the integrated
autocorrelation time (Gamma method; Wolff 2004).

![block scan](assets/ising_block_scan.png)

Errors divided by the Gamma-method error (Sokal window ``c = 20``) against the
block size. The dashed line is 1 and the dotted line is the Gamma-method error
with the usual window ``c = 6``. (a) energy, (b) ``\langle|m|\rangle``,
(c) susceptibility ``\chi'``, (d) specific heat, (e) Binder ratio,
(f) ``d\langle|m|\rangle/d\beta`` from two series.

- `:mbb` and `:nbb` agree with block Jackknife within 5% up to block size 200
  (−4.4% to +2.7%). At 400 and 800 (100 and 50 blocks) they differ by up to
  7%, inside the fluctuation ``1/\sqrt{2k}`` of an error estimated from ``k``
  blocks.
- `:sb` gives a different curve. For block sizes 2 to 10 it is 4% to 23% above
  block Jackknife, because its weights ``(1-1/b)^t`` on the lag-``t``
  autocovariance fall off more slowly than the ``1-t/b`` of moving blocks. At
  block size 800 it is 9% to 14% below.
- At block sizes 400 and 800, block Jackknife, `:mbb`, and `:nbb` agree with the
  Gamma method with ``c = 20`` within 9% (−8.3% to +8.9%), and `:sb` lies 16%
  below to 2% above it. The Gamma method with the usual window ``c = 6`` is
  smaller: block Jackknife, `:mbb`, and `:nbb` at these block sizes exceed it
  by 2% to 29% for all six observables.
- For the specific heat, the Gamma method with ``c = 6`` is 15% low: its
  influence function ``(e-\bar e)^2`` correlates with the slow ``|m|`` mode,
  and the window ``W = 12`` cuts the tail. With ``c = 20`` it agrees with the
  blocked errors.

![histogram and replicas](assets/ising2d_hist_and_replicas.png)

(a) Histogram of ``|m|`` with block bootstrap error bars (`bs_hist`).
(b) Distribution of 2000 bootstrap replicas of the Binder ratio, with the
central value (solid), the 68.27% percentile interval from
[`bs_confint`](@ref) (grey dashed), and the normal distribution with the same
mean and standard deviation (blue dashed).
