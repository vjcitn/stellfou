# Package index

## All functions

- [`CellEFA-class`](https://github.com/vjcitn/stellfou/reference/CellEFA-class.md)
  : Container for cell boundary coordinates and their EFA fit
- [`compare_shape_spaces()`](https://github.com/vjcitn/stellfou/reference/compare_shape_spaces.md)
  : Compare orientation-sensitive and orientation-invariant shape spaces
- [`compute_efa()`](https://github.com/vjcitn/stellfou/reference/compute_efa.md)
  : Compute EFA for all cell boundaries
- [`compute_jaccard_lof()`](https://github.com/vjcitn/stellfou/reference/compute_jaccard_lof.md)
  : Compute Jaccard Lack-of-Fit between two shapes
- [`efa_goodness_of_fit()`](https://github.com/vjcitn/stellfou/reference/efa_goodness_of_fit.md)
  : Compute per-cell EFA goodness-of-fit metrics
- [`efa_pca()`](https://github.com/vjcitn/stellfou/reference/efa_pca.md)
  : PCA on EFA coefficients and optionally store in SFE
- [`efa_power_pca()`](https://github.com/vjcitn/stellfou/reference/efa_power_pca.md)
  : PCA on orientation-invariant power spectrum
- [`efa_power_spectrum()`](https://github.com/vjcitn/stellfou/reference/efa_power_spectrum.md)
  : Power spectrum descriptors for rotation/reflection-invariant shape
  analysis – code created in dialogue with claude.ai Opus 4.6, June 14
  2026
- [`efa_to_sf()`](https://github.com/vjcitn/stellfou/reference/efa_to_sf.md)
  : Convert EFA reconstructions to sf polygons in original coordinate
  space
- [`extract_cell_boundaries()`](https://github.com/vjcitn/stellfou/reference/extract_cell_boundaries.md)
  : sfe_efa_bridge.R – code created in dialogue with claude.ai Opus 4.6
  medium, June 3 2026
- [`find_optimal_translation()`](https://github.com/vjcitn/stellfou/reference/find_optimal_translation.md)
  : Find optimal translation shift between two point sets
- [`fuse_components()`](https://github.com/vjcitn/stellfou/reference/fuse_components.md)
  : Morphologically fuse disconnected components in a binary mask
- [`get_listw()`](https://github.com/vjcitn/stellfou/reference/get_listw.md)
  : Safely extract a listw object from an SFE colGraph
- [`get_nb()`](https://github.com/vjcitn/stellfou/reference/get_nb.md) :
  Extract the nb (neighbors) list from a colGraph
- [`neighborhood_shape_heterogeneity()`](https://github.com/vjcitn/stellfou/reference/neighborhood_shape_heterogeneity.md)
  : Compute shape heterogeneity in spatial neighborhoods
- [`nn_dists()`](https://github.com/vjcitn/stellfou/reference/nn_dists.md)
  : Compute nearest-neighbor distances from each row of A to B
- [`plot_efa_in_space()`](https://github.com/vjcitn/stellfou/reference/plot_efa_in_space.md)
  : Plot EFA-reconstructed and original boundaries in original
  coordinate space
- [`plot_efa_interactive()`](https://github.com/vjcitn/stellfou/reference/plot_efa_interactive.md)
  : Interactive spatial plot of EFA reconstructions via ggplot2 and
  plotly
- [`plot_efa_reconstruction()`](https://github.com/vjcitn/stellfou/reference/plot_efa_reconstruction.md)
  : Plot original vs reconstructed cell boundaries
- [`polygon_area()`](https://github.com/vjcitn/stellfou/reference/polygon_area.md)
  : Signed area of a polygon (positive if CCW)
- [`polygon_perimeter()`](https://github.com/vjcitn/stellfou/reference/polygon_perimeter.md)
  : Perimeter of a polygon
- [`reconstruct_cell()`](https://github.com/vjcitn/stellfou/reference/reconstruct_cell.md)
  : Reconstruct a cell boundary from its EFA coefficients
- [`remap_efa_fields()`](https://github.com/vjcitn/stellfou/reference/remap_efa_fields.md)
  : Remap EFA field names to the convention efourier_i expects
- [`resample_contour()`](https://github.com/vjcitn/stellfou/reference/resample_contour.md)
  : Resample a contour to n equally-spaced points by arc length
- [`run_efa_pipeline()`](https://github.com/vjcitn/stellfou/reference/run_efa_pipeline.md)
  : Run the full EFA pipeline on an SFE object
- [`shape_lisa()`](https://github.com/vjcitn/stellfou/reference/shape_lisa.md)
  : Compute local indicators of spatial association (LISA) for shape
- [`spatial_shape_analysis()`](https://github.com/vjcitn/stellfou/reference/spatial_shape_analysis.md)
  : Build a spatial neighbor graph and compute Moran's I for shape
  features
- [`store_efa_in_sfe()`](https://github.com/vjcitn/stellfou/reference/store_efa_in_sfe.md)
  : Add EFA coefficients as a reducedDim in the SFE object
- [`store_gof_in_sfe()`](https://github.com/vjcitn/stellfou/reference/store_gof_in_sfe.md)
  : Store GoF metrics in colData of an SFE object
