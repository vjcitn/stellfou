# Compute EFA for all cell boundaries

Compute EFA for all cell boundaries

## Usage

``` r
compute_efa(boundaries, n_harmonics = 12, normalize = TRUE)
```

## Arguments

- boundaries:

  Named list of (n x 2) coordinate matrices (output of
  extract_cell_boundaries)

- n_harmonics:

  Number of Fourier harmonics

- normalize:

  Logical; normalize coefficients for size, rotation, and starting-point
  invariance

## Value

A `CellEFA` object bundling the input boundaries and all fitted EFA
components
