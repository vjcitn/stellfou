# Container for cell boundary coordinates and their EFA fit

Produced by
[`compute_efa`](https://github.com/vjcitn/stellfou/reference/compute_efa.md),
which stores both the input boundary matrices and every component of the
fitted EFA model in a single object with clearly-labeled slots.

## Slots

- `boundaries`:

  Named list of `(n x 2)` coordinate matrices in the original tissue
  coordinate system (e.g. Xenium stage coordinates in microns), one
  entry per cell. Produced by
  [`extract_cell_boundaries`](https://github.com/vjcitn/stellfou/reference/extract_cell_boundaries.md).

- `coefficients`:

  `(n_cells x 4 * n_harmonics)` numeric matrix of EFA coefficients (a,
  b, c, d per harmonic). Normalized when `compute_efa(normalize = TRUE)`
  (the default).

- `raw_efa`:

  Named list of raw
  [`Momocs::efourier()`](http://momx.github.io/Momocs/reference/efourier.md)
  output objects, one per cell. Each entry carries the boundary centroid
  offsets `a0` and `c0` (mean x and mean y of the original boundary
  points) used by
  [`reconstruct_cell`](https://github.com/vjcitn/stellfou/reference/reconstruct_cell.md)
  to place reconstructed polygons back at the cell's original position
  in tissue space.

- `n_harmonics`:

  Integer; number of harmonics fitted.

- `valid`:

  Logical vector (length = number of cells); `TRUE` for cells with a
  successful EFA fit.
