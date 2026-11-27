# Reconstruct a cell boundary from its EFA coefficients

Reconstruct a cell boundary from its EFA coefficients

## Usage

``` r
reconstruct_cell(x, cell_id, n_harmonics_use = NULL, n_points = 300)
```

## Arguments

- x:

  A `CellEFA` object (output of compute_efa())

- cell_id:

  Character; which cell to reconstruct

- n_harmonics_use:

  How many harmonics to use in reconstruction (NULL = all available)

- n_points:

  Number of points in the reconstructed contour

## Value

(n_points x 2) matrix of reconstructed coordinates in the original
tissue coordinate system
