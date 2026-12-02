# Plot EFA-reconstructed and original boundaries in original coordinate space

Overlays original cell boundaries (grey) and their EFA reconstructions
(red) in a single base-R plot using tissue/stage coordinates so spatial
relationships between cells are preserved.

## Usage

``` r
plot_efa_in_space(
  x,
  cell_ids = NULL,
  max_cells = 200L,
  n_harmonics_use = NULL,
  n_points = 300L,
  col_orig = "grey50",
  col_recon = "firebrick",
  lwd_recon = 1.5,
  ...
)
```

## Arguments

- x:

  A `CellEFA` object (output of compute_efa())

- cell_ids:

  Cell IDs to include (NULL = all valid, up to max_cells)

- max_cells:

  Maximum number of cells to plot when cell_ids is NULL

- n_harmonics_use:

  Number of harmonics (NULL = all available)

- n_points:

  Points in the reconstructed contour

- col_orig:

  Color for original boundaries

- col_recon:

  Color for reconstructed boundaries

- lwd_recon:

  Line width for reconstructed boundaries

- ...:

  Additional arguments passed to plot()

## Value

Invisibly returns an sf object of the reconstructed boundaries

## Examples

``` r
make_ellipse <- function(cx, cy, a, b, n = 200L) {
  theta <- seq(0, 2 * pi, length.out = n + 1L)[-(n + 1L)]
  cbind(x = cx + a * cos(theta), y = cy + b * sin(theta))
}
boundaries <- list(
  cellA = make_ellipse(100, 200, 15, 8),
  cellB = make_ellipse(150, 220, 10, 10),
  cellC = make_ellipse(120, 260, 12,  6)
)
x <- compute_efa(boundaries, n_harmonics = 6)
#>   Successfully computed EFA for 3 / 3 cells.
#>   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef
plot_efa_in_space(x)
```
