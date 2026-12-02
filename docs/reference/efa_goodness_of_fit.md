# Compute per-cell EFA goodness-of-fit metrics

For each cell, reconstructs the boundary from the stored EFA
coefficients and compares to the original boundary.

## Usage

``` r
efa_goodness_of_fit(x, n_harmonics_use = NULL)
```

## Arguments

- x:

  A `CellEFA` object (output of compute_efa())

- n_harmonics_use:

  Number of harmonics for reconstruction (NULL = all available)

## Value

A data.frame with one row per cell and columns: - mean_dev: mean
distance from original to nearest reconstructed point - max_dev: max
such distance (one-sided Hausdorff) - symmetric_hausdorff: max of both
one-sided Hausdorff distances - rel_mean_dev: mean_dev / perimeter
(dimensionless) - area_ratio: area(reconstruction) / area(original) -
power_captured: fraction of total harmonic power in first
n_harmonics_use harmonics (1.0 if using all)
