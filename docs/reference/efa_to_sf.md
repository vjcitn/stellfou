# Convert EFA reconstructions to sf polygons in original coordinate space

The reconstruction uses the DC terms (a0/c0) stored in the raw EFA
output, so the returned polygons are in the same coordinate system as
the original cell segmentation geometries (e.g. Xenium stage coordinates
in microns).

## Usage

``` r
efa_to_sf(x, cell_ids = NULL, n_harmonics_use = NULL, n_points = 300)
```

## Arguments

- x:

  A `CellEFA` object (output of compute_efa())

- cell_ids:

  Character vector of cell IDs to reconstruct (NULL = all valid)

- n_harmonics_use:

  Number of harmonics (NULL = all available)

- n_points:

  Number of points in the reconstructed contour

## Value

An sf data.frame with columns cell_id and geometry (POLYGON)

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
efa_to_sf(x)
#> Simple feature collection with 3 features and 1 field
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 85.08323 ymin: 191.9686 xmax: 159.9986 ymax: 266.0297
#> CRS:           NA
#>   cell_id                       geometry
#> 1   cellA POLYGON ((114.9107 199.7604...
#> 2   cellB POLYGON ((159.9942 219.6859...
#> 3   cellC POLYGON ((131.9095 259.8231...
```
