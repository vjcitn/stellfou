# Compute shape heterogeneity in spatial neighborhoods

For each cell, computes the variance of a shape metric among its spatial
neighbors. High local heterogeneity suggests tissue boundaries or mixed
microenvironments.

## Usage

``` r
neighborhood_shape_heterogeneity(
  sfe,
  feature = "efa_ellipticity",
  graph_name = "knn"
)
```

## Arguments

- sfe:

  SFE object with colGraph

- feature:

  Shape feature to assess (default "efa_ellipticity")

- graph_name:

  Which colGraph to use

## Value

Modified SFE with neighborhood heterogeneity in colData
