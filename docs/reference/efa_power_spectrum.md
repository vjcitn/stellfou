# Power spectrum descriptors for rotation/reflection-invariant shape analysis – code created in dialogue with claude.ai Opus 4.6, June 14 2026

Standard EFA normalization (efourier_norm) aligns each cell's
coefficients to the major axis of its first harmonic ellipse, but this
does not fully remove orientation: reflection ambiguity and phase
instability near circularity cause cells with identical intrinsic shape
but different orientations to receive different normalized coefficients.

## Usage

``` r
efa_power_spectrum(x, normalize_power = TRUE)
```

## Arguments

- x:

  A `CellEFA` object (output of
  [`compute_efa`](https://github.com/vjcitn/stellfou/reference/compute_efa.md)).

- normalize_power:

  Logical; if TRUE (default), each row is divided by its total power,
  yielding unit-sum proportions. If FALSE, raw power values are returned
  (retaining size information when EFA was computed without
  normalization).

## Value

A matrix with one row per cell and one column per harmonic (`power_H1`,
`power_H2`, ...). Cells with NA coefficients produce NA rows.

## Details

The harmonic power spectrum discards phase entirely, retaining only the
energy in each harmonic: Power_k = (a_k^2 + b_k^2 + c_k^2 + d_k^2) / 2.
This is fully invariant to rotation, reflection, and starting-point, at
the cost of losing the ability to distinguish shapes that differ only in
angular placement of features. Compute rotation/reflection-invariant EFA
power spectrum

For each cell, computes the fraction of total harmonic power contributed
by each harmonic. The result is a (n_cells x n_harmonics) matrix
suitable for PCA, clustering, or spatial autocorrelation analysis
without orientation artifacts.

## Examples

``` r
make_ellipse <- function(cx, cy, a, b, n = 200L) {
  theta <- seq(0, 2 * pi, length.out = n + 1L)[-(n + 1L)]
  cbind(x = cx + a * cos(theta), y = cy + b * sin(theta))
}
# Three cells with different shapes but identical orientation
boundaries <- list(
  round  = make_ellipse(0, 0, 10, 10),
  oval   = make_ellipse(0, 0, 15,  6),
  skinny = make_ellipse(0, 0, 20,  3)
)
x <- compute_efa(boundaries, n_harmonics = 6)
#>   Successfully computed EFA for 3 / 3 cells.
#>   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef
ps <- efa_power_spectrum(x)
round(ps, 3)
#>        power_H1 power_H2 power_H3 power_H4 power_H5 power_H6
#> round     1.000        0    0.000        0    0.000        0
#> oval      0.992        0    0.008        0    0.001        0
#> skinny    0.987        0    0.012        0    0.001        0
```
