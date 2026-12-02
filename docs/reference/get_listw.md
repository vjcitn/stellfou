# Safely extract a listw object from an SFE colGraph

SFE's colGraph() typically returns a listw directly, but this helper
handles both cases to avoid double-conversion errors.

## Usage

``` r
get_listw(sfe, graph_name = "knn")
```

## Arguments

- sfe:

  SpatialFeatureExperiment object

- graph_name:

  Name of the colGraph

## Value

A spdep listw object
