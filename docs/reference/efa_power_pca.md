# PCA on orientation-invariant power spectrum

Computes PCA on the harmonic power spectrum and stores the result in the
SFE object's `reducedDims`. This provides a shape space free of
orientation artifacts, complementing the standard EFA PCA which uses
normalized coefficients.

## Usage

``` r
efa_power_pca(
  sfe,
  x,
  n_pcs = 10,
  store_spectrum_name = "EFA_power",
  store_pca_name = "EFA_power_PCA"
)
```

## Arguments

- sfe:

  SpatialFeatureExperiment object

- x:

  A `CellEFA` object (output of
  [`compute_efa`](https://github.com/vjcitn/stellfou/reference/compute_efa.md))

- n_pcs:

  Number of principal components to retain

- store_spectrum_name:

  Name for the power spectrum reducedDim (NULL to skip storing)

- store_pca_name:

  Name for the PCA reducedDim (NULL to skip storing)

## Value

A list with components:

- sfe:

  Modified SFE object

- pca:

  prcomp result

- power_spectrum:

  The (n_cells x n_harmonics) matrix

## Examples

``` r
if (requireNamespace("SFEData", quietly = TRUE)) {
  library(SpatialFeatureExperiment)
  sfepath <- SFEData::XeniumOutput("v2")
  sfe <- readXenium(sfepath)
  boundaries <- extract_cell_boundaries(sfe)
  x <- compute_efa(boundaries, n_harmonics = 12)
  sfe <- store_efa_in_sfe(sfe, x)
  out <- efa_power_pca(sfe, x)
  sfe <- out$sfe
  print(reducedDimNames(sfe))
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
#>   Successfully computed EFA for 6272 / 6272 cells.
#>   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef
#>   0 cells have NA shape descriptors (degenerate boundaries).
#> Power spectrum PCA stored as 'EFA_power_PCA'.
#>   Variance explained by first 10 PCs: 97.1%
#> Error in reducedDimNames(sfe): could not find function "reducedDimNames"
```
