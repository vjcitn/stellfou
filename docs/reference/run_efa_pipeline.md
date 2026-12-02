# Run the full EFA pipeline on an SFE object

Run the full EFA pipeline on an SFE object

## Usage

``` r
run_efa_pipeline(
  sfe,
  geom_name = "cellSeg",
  n_points = 200,
  n_harmonics = 12,
  normalize = TRUE,
  do_pca = TRUE,
  n_pcs = 10,
  compute_gof = TRUE
)
```

## Arguments

- sfe:

  SpatialFeatureExperiment object with cell segmentation

- geom_name:

  Geometry name (default "cellSeg")

- n_points:

  Points to resample each boundary to

- n_harmonics:

  Number of Fourier harmonics

- normalize:

  Normalize coefficients

- do_pca:

  Run PCA on the shape space

- n_pcs:

  Number of PCs to retain

- compute_gof:

  Logical; compute goodness-of-fit metrics (default TRUE)

## Value

Modified SFE object with EFA and optionally EFA_PCA in reducedDims, and
efa_complexity / efa_ellipticity in colData
