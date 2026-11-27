# Plot original vs reconstructed cell boundaries

Plot original vs reconstructed cell boundaries

## Usage

``` r
plot_efa_reconstruction(
  x,
  cell_ids = NULL,
  n_harmonics_seq = c(1, 3, 6, 12),
  ncol = length(n_harmonics_seq)
)
```

## Arguments

- x:

  A `CellEFA` object (output of compute_efa())

- cell_ids:

  Character vector of cell IDs to plot

- n_harmonics_seq:

  Harmonic counts to show progressive reconstruction

- ncol:

  Number of columns in the plot layout
