# Build a spatial neighbor graph and compute Moran's I for shape features

Tests whether cell morphology is spatially organized: do nearby cells
tend to have similar shapes? Uses Voyager's spatial statistics
infrastructure.

## Usage

``` r
spatial_shape_analysis(
  sfe,
  graph_name = "knn",
  k = 6,
  n_pcs = 5,
  features = c("efa_ellipticity", "efa_complexity")
)
```

## Arguments

- sfe:

  SFE object with EFA_PCA in reducedDims and shape metrics in colData
  (output of run_efa_pipeline)

- graph_name:

  Name for the colGraph (default "knn")

- k:

  Number of nearest neighbors

- n_pcs:

  Number of shape PCs to test

- features:

  Additional colData columns to test (default: efa_ellipticity,
  efa_complexity)

## Value

Modified SFE object with colGraph and Moran's I results
