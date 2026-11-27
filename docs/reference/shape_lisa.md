# Compute local indicators of spatial association (LISA) for shape

Identifies spatial clusters of morphologically similar cells. Cells are
classified as High-High, Low-Low (clusters), High-Low, Low-High
(outliers), or Not significant.

## Usage

``` r
shape_lisa(
  sfe,
  feature = "shape_PC1",
  graph_name = "knn",
  nsim = 499,
  p_threshold = 0.05
)
```

## Arguments

- sfe:

  SFE object (after spatial_shape_analysis)

- feature:

  Which shape feature to analyze (default "shape_PC1")

- graph_name:

  Which colGraph to use

- nsim:

  Number of Monte Carlo simulations for p-values

- p_threshold:

  Significance threshold

## Value

Modified SFE with LISA classifications in colData: `lisa_<feature>`
(factor of cluster types) and `local_moran_<feature>` (local Moran's I
statistic).

## Examples

``` r
if (requireNamespace("SFEData",  quietly = TRUE) &&
    requireNamespace("Voyager",  quietly = TRUE)) {
  library(SpatialFeatureExperiment)
  sfepath <- SFEData::XeniumOutput("v2")
  sfe <- readXenium(sfepath)
  sfe <- run_efa_pipeline(sfe, n_harmonics = 12)
  sfe <- spatial_shape_analysis(sfe, k = 6)
  sfe <- shape_lisa(sfe, feature = "shape_PC1", nsim = 99)
  print(table(sfe$lisa_shape_PC1))
}
#> see ?SFEData and browseVignettes('SFEData') for documentation
#> loading from cache
#> The downloaded files are in /Users/vincentcarey/Documents/TestAntigravity/stellfou/docs/reference/xenium2 
#> >>> Preprocessed sf segmentations found
#> >>> Reading cell and nucleus segmentations
#> >>> Reading cell metadata -> `cells.parquet`
#> >>> Reading h5 gene count matrix
#> >>> filtering cellSeg geometries to match 6272 cells with counts > 0
#> >>> filtering nucSeg geometries to match 6158 cells with counts > 0
#> Extracting cell boundaries...
#> Computing EFA (12 harmonics)...
#>   Successfully computed EFA for 6272 / 6272 cells.
#>   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef
#> Storing in SFE...
#>   0 cells have NA shape descriptors (degenerate boundaries).
#> Computing per-cell goodness-of-fit...
#>   Median rel. mean deviation: 0.00124
#>   Median area ratio: 0.9998
#> Running PCA on shape space...
#> Done. New reducedDims: 'EFA', 'EFA_PCA'.
#> New colData columns: 'efa_complexity', 'efa_ellipticity', 'efa_gof_*'.
#> Building k=6 nearest neighbor graph...
#> Computing Moran's I for: shape_PC1, shape_PC2, shape_PC3, shape_PC4, shape_PC5, efa_ellipticity, efa_complexity
#> 
#> Global Moran's I for shape features:
#>   shape_PC1: see colFeatureData(sfe)
#>   shape_PC2: see colFeatureData(sfe)
#>   shape_PC3: see colFeatureData(sfe)
#>   shape_PC4: see colFeatureData(sfe)
#>   shape_PC5: see colFeatureData(sfe)
#>   efa_ellipticity: see colFeatureData(sfe)
#>   efa_complexity: see colFeatureData(sfe)
#> Computing local Moran's I for 'shape_PC1' (99 permutations)...
#> LISA clusters for 'shape_PC1':
#>   High-High: 252
#>   High-Low: 160
#>   Low-High: 59
#>   Low-Low: 346
#>   Not significant: 5455
#> 
#>       High-High         Low-Low        High-Low        Low-High Not significant 
#>             252             346             160              59            5455 
```
