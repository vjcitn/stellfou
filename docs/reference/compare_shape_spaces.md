# Compare orientation-sensitive and orientation-invariant shape spaces

Produces a diagnostic showing how much of the standard EFA PCA is driven
by orientation rather than intrinsic shape. Computes the correlation
between PCs from the normalized-coefficient PCA (orientation-sensitive)
and the power-spectrum PCA (invariant). Strong correlations indicate
shape-dominated PCs; weak correlations indicate orientation-dominated
PCs.

## Usage

``` r
compare_shape_spaces(
  sfe,
  n_pcs = 5,
  coef_pca_name = "EFA_PCA",
  power_pca_name = "EFA_power_PCA"
)
```

## Arguments

- sfe:

  SFE object with both "EFA_PCA" and "EFA_power_PCA" in reducedDims

- n_pcs:

  Number of PCs to compare

- coef_pca_name:

  Name of the coefficient-based PCA

- power_pca_name:

  Name of the power-spectrum PCA

## Value

A matrix of absolute Pearson correlations between coefficient PCs (rows)
and power PCs (columns), returned invisibly

## Examples

``` r
if (requireNamespace("SFEData", quietly = TRUE)) {
  library(SpatialFeatureExperiment)
  sfepath <- SFEData::XeniumOutput("v2")
  sfe <- readXenium(sfepath)
  sfe <- run_efa_pipeline(sfe, n_harmonics = 12)
  boundaries <- extract_cell_boundaries(sfe)
  x <- compute_efa(boundaries, n_harmonics = 12)
  out <- efa_power_pca(sfe, x)
  sfe <- out$sfe
  cor_mat <- compare_shape_spaces(sfe, n_pcs = 5)
  # High diagonal values: PC captures intrinsic shape
  # Low diagonal values: PC driven by cell orientation
}
#> Warning: replacing previous import ‘BiocGenerics::version’ by ‘BiocManager::version’ when loading ‘AnnotationHub’
#> Warning: package ‘SpatialFeatureExperiment’ was built under R version 4.6.2
#> 
#> Attaching package: ‘SpatialFeatureExperiment’
#> The following object is masked from ‘package:base’:
#> 
#>     scale
#> 
#> see ?SFEData and browseVignettes('SFEData') for documentation
#> loading from cache
#> The downloaded files are in /Users/vincentcarey/Documents/TestAntigravity/stellfou/docs/reference/xenium2 
#> >>> Cell segmentations are found in `.parquet` file(s)
#> >>> Reading cell and nucleus segmentations
#> >>> Making MULTIPOLYGON nuclei geometries
#> >>> Making POLYGON cell geometries
#> >>> Checking polygon validity
#> >>> Saving geometries to parquet files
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
#>   Successfully computed EFA for 6272 / 6272 cells.
#>   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef
#> Power spectrum PCA stored as 'EFA_power_PCA'.
#>   Variance explained by first 10 PCs: 97.1%
#> Absolute correlations between coefficient PCs and power-spectrum PCs:
#>          power_PC1 power_PC2 power_PC3 power_PC4 power_PC5
#> coef_PC1     0.004     0.040     0.087     0.016     0.009
#> coef_PC2     0.001     0.010     0.043     0.011     0.014
#> coef_PC3     0.017     0.037     0.013     0.007     0.007
#> coef_PC4     0.016     0.001     0.014     0.015     0.006
#> coef_PC5     0.005     0.006     0.076     0.001     0.010
#> 
#> PCs with low max correlation across rows are orientation-dominated.
```
