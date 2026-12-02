# stellfou: exploration of elliptical fourier analysis for segmentations in spatial transcriptomics

## Demonstration run

### Data acquisition

Use SpatialFeatureExperiment to acquire a demonstration Xenium dataset.

``` r

library(stellfou)
```

    ## Warning: replacing previous import 'EBImage::combine' by 'Momocs::combine' when
    ## loading 'stellfou'

    ## Warning: replacing previous import 'EBImage::rotate' by
    ## 'SpatialFeatureExperiment::rotate' when loading 'stellfou'

    ## Warning: replacing previous import 'EBImage::transpose' by
    ## 'SpatialFeatureExperiment::transpose' when loading 'stellfou'

    ## Warning: replacing previous import 'EBImage::affine' by
    ## 'SpatialFeatureExperiment::affine' when loading 'stellfou'

    ## Warning: replacing previous import 'EBImage::translate' by
    ## 'SpatialFeatureExperiment::translate' when loading 'stellfou'

``` r

library(SpatialFeatureExperiment)
```

    ## Warning: package 'SpatialFeatureExperiment' was built under R version 4.6.2

``` r

library(SFEData)
```

    ## Warning: replacing previous import 'BiocGenerics::version' by
    ## 'BiocManager::version' when loading 'AnnotationHub'

``` r

library(Voyager)
library(SummarizedExperiment) # for assay(), rowData()
```

``` r

# --- Load a Xenium dataset with cell segmentations ---
sfepath = XeniumOutput("v2")
```

    ## see ?SFEData and browseVignettes('SFEData') for documentation

    ## loading from cache

    ## The downloaded files are in /Users/vincentcarey/Documents/TestAntigravity/stellfou/vignettes/xenium2

``` r

sfe = readXenium(sfepath)
```

    ## >>> Preprocessed sf segmentations found
    ## >>> Reading cell and nucleus segmentations

    ## >>> Reading cell metadata -> `cells.parquet`

    ## >>> Reading h5 gene count matrix

    ## >>> filtering cellSeg geometries to match 6272 cells with counts > 0

    ## >>> filtering nucSeg geometries to match 6158 cells with counts > 0

### Pipeline execution

Use a compact approach to modeling all cell boundary traces. The
workflow updates the input data structure. The analysis is based on the
Momocs package, see the 2014 Journal of Statistical Software
[paper](https://www.jstatsoft.org/article/view/v056i13).

``` r

# --- Run the full pipeline ---
sfe # before
```

    ## class: SpatialFeatureExperiment 
    ## dim: 514 6272 
    ## metadata(1): Samples
    ## assays(1): counts
    ## rownames(514): ENSG00000121270 ENSG00000130234 ...
    ##   UnassignedCodeword_0497 UnassignedCodeword_0499
    ## rowData names(3): ID Symbol Type
    ## colnames(6272): abclkehb-1 abcnopgp-1 ... odmgoega-1 odmgojlc-1
    ## colData names(9): transcript_counts control_probe_counts ...
    ##   nucleus_area sample_id
    ## reducedDimNames(0):
    ## mainExpName: NULL
    ## altExpNames(0):
    ## spatialCoords names(2) : x_centroid y_centroid
    ## imgData names(4): sample_id image_id data scaleFactor
    ## 
    ## unit: micron
    ## Geometries:
    ## colGeometries: centroids (POINT), cellSeg (POLYGON), nucSeg (MULTIPOLYGON) 
    ## 
    ## Graphs:
    ## sample01:

``` r

system.time(sfe <- run_efa_pipeline(sfe, n_harmonics = 12))
```

    ## Extracting cell boundaries...

    ## Computing EFA (12 harmonics)...

    ##   Successfully computed EFA for 6272 / 6272 cells.

    ##   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef

    ## Storing in SFE...

    ##   0 cells have NA shape descriptors (degenerate boundaries).

    ## Computing per-cell goodness-of-fit...

    ##   Median rel. mean deviation: 0.00124

    ##   Median area ratio: 0.9998

    ## Running PCA on shape space...

    ## Done. New reducedDims: 'EFA', 'EFA_PCA'.

    ## New colData columns: 'efa_complexity', 'efa_ellipticity', 'efa_gof_*'.

    ##    user  system elapsed 
    ##  12.868   0.171  13.189

``` r

sfe # after
```

    ## class: SpatialFeatureExperiment 
    ## dim: 514 6272 
    ## metadata(1): Samples
    ## assays(1): counts
    ## rownames(514): ENSG00000121270 ENSG00000130234 ...
    ##   UnassignedCodeword_0497 UnassignedCodeword_0499
    ## rowData names(3): ID Symbol Type
    ## colnames(6272): abclkehb-1 abcnopgp-1 ... odmgoega-1 odmgojlc-1
    ## colData names(17): transcript_counts control_probe_counts ...
    ##   efa_gof_area_ratio efa_gof_power_captured
    ## reducedDimNames(2): EFA EFA_PCA
    ## mainExpName: NULL
    ## altExpNames(0):
    ## spatialCoords names(2) : x_centroid y_centroid
    ## imgData names(4): sample_id image_id data scaleFactor
    ## 
    ## unit: micron
    ## Geometries:
    ## colGeometries: centroids (POINT), cellSeg (POLYGON), nucSeg (MULTIPOLYGON) 
    ## 
    ## Graphs:
    ## sample01:

#### Discussion

Claude gives the following discussion of workflow phases

- Geometry extraction: cellSeg polygons from SFE are sf POLYGON (or
  sometimes MULTIPOLYGON for oddly segmented cells). The extractor
  handles both cases, taking the largest polygon for MULTIPOLYGONs. The
  closing vertex (required by sf but not by EFA) is stripped.

- Arc-length resampling: EFA assumes uniformly-sampled contours for
  well-behaved coefficients. Cell segmentation polygons are often
  vertex-sparse (Cellpose/Baysor may emit 20–50 vertices per cell), so
  resampling to 200 equally-spaced points by arc length before Fourier
  decomposition avoids aliasing artifacts.

- Coefficient storage: The 4×N coefficients ($`a_n`$, $`b_n`$, $`c_n`$,
  $`d_n`$) go into `reducedDim(sfe, "EFA")`, which fits naturally into
  the SingleCellExperiment paradigm — you can run PCA on this shape
  space the same way you’d run it on gene expression. Two derived
  scalars go into `colData`: `efa_ellipticity` (power fraction in the
  first harmonic — 1.0 for a perfect ellipse, lower for complex shapes)
  and `efa_complexity` (harmonics needed for 99% power).

- Voyager integration: Since the EFA PCA scores live in reducedDim, you
  can immediately compute spatial autocorrelation of cell shape using
  Voyager’s colDataMoransI(), testing whether morphologically similar
  cells cluster spatially. The example at the bottom sketches this,
  along with correlating shape ellipticity against gene expression.

One thing to be aware of: Momocs efourier_norm() initializes a, b, and c
parameters to (1,0,0) (fixing scale, rotation, and starting point), so
if you want to preserve absolute cell size in the shape space, skip
normalization and handle alignment separately. For most downstream
analyses (clustering cells by shape irrespective of size), normalized
coefficients are what you want.

### Goodness-of-fit

Examine some quality criteria.

``` r

head(colData(sfe)[, c("efa_complexity", "efa_ellipticity")])
```

    ## DataFrame with 6 rows and 2 columns
    ##            efa_complexity efa_ellipticity
    ##                 <integer>       <numeric>
    ## abclkehb-1              3        0.968491
    ## abcnopgp-1              2        0.983748
    ## abcobdon-1              2        0.989320
    ## abcohgbl-1              3        0.978474
    ## abcoochm-1              1        0.991878
    ## abcoplda-1              3        0.971002

``` r

# GoF summary across all cells
gof_cols <- grep("^efa_gof_", names(colData(sfe)), value = TRUE)
summary(as.data.frame(colData(sfe)[, gof_cols]))
```

    ##  efa_gof_mean_dev   efa_gof_max_dev   efa_gof_symmetric_hausdorff
    ##  Min.   :0.008427   Min.   :0.03299   Min.   :0.03299            
    ##  1st Qu.:0.027264   1st Qu.:0.10612   1st Qu.:0.10612            
    ##  Median :0.033008   Median :0.13614   Median :0.13614            
    ##  Mean   :0.036783   Mean   :0.15040   Mean   :0.15041            
    ##  3rd Qu.:0.042031   3rd Qu.:0.17785   3rd Qu.:0.17785            
    ##  Max.   :0.236153   Max.   :0.74138   Max.   :0.74138            
    ##  efa_gof_rel_mean_dev efa_gof_area_ratio efa_gof_power_captured
    ##  Min.   :0.000470     Min.   :0.9974     Min.   :1             
    ##  1st Qu.:0.001069     1st Qu.:0.9996     1st Qu.:1             
    ##  Median :0.001244     Median :0.9998     Median :1             
    ##  Mean   :0.001270     Mean   :0.9997     Mean   :1             
    ##  3rd Qu.:0.001449     3rd Qu.:0.9999     3rd Qu.:1             
    ##  Max.   :0.002526     Max.   :1.0018     Max.   :1

``` r

# Distribution of relative mean deviation
hist(sfe$efa_gof_rel_mean_dev, breaks = 50,
     main = "EFA reconstruction error\n(mean deviation / perimeter)",
     xlab = "Relative mean deviation", col = "grey80")
```

![](stellfou_files/figure-html/lkgof-1.png)

#### Identify cells with poor fits (may need more harmonics)

``` r

poor_fit <- which(sfe$efa_gof_rel_mean_dev > 0.01)
message(length(poor_fit), " cells have > 1% relative mean deviation")
```

    ## 0 cells have > 1% relative mean deviation

### Visualize a subset of fits

[`compute_efa()`](https://github.com/vjcitn/stellfou/reference/compute_efa.md)
returns a `CellEFA` object that bundles the original boundary coordinate
matrices together with all fitted EFA components in clearly-labeled
slots (`@boundaries`, `@coefficients`, `@raw_efa`, `@n_harmonics`,
`@valid`). All visualization functions take this single object.

``` r

# --- Build a CellEFA object for visualization ---
boundaries <- extract_cell_boundaries(sfe)
x <- compute_efa(boundaries, n_harmonics = 12)
```

    ##   Successfully computed EFA for 6272 / 6272 cells.

    ##   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef

``` r

x   # show() prints a compact summary
```

    ## CellEFA object
    ##   Cells     : 6272 
    ##   Valid fits: 6272 / 6272 
    ##   Harmonics : 12 
    ##   Coef dim  : 6272 x 48

``` r

# Progressive reconstruction panels for three cells
plot_efa_reconstruction(x,
                        cell_ids = names(x@boundaries)[1:3],
                        n_harmonics_seq = c(1, 3, 6, 12))
```

![](stellfou_files/figure-html/lkviz-1.png)

#### Spatial overlay

[`plot_efa_in_space()`](https://github.com/vjcitn/stellfou/reference/plot_efa_in_space.md)
renders all selected cells at their actual tissue coordinates so spatial
clusters of poor fit are immediately visible.

``` r

# Static overlay: originals (grey) + EFA reconstructions (red)
# in the original Xenium stage coordinate system
plot_efa_in_space(x, max_cells = 100)
```

![](stellfou_files/figure-html/lkspace-1.png)

#### Interactive zoom

[`plot_efa_interactive()`](https://github.com/vjcitn/stellfou/reference/plot_efa_interactive.md)
returns a plotly widget so you can pan and zoom into any subregion to
examine individual cells, with cell ID shown on hover.

``` r

if (requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("plotly",  quietly = TRUE)) {
  plot_efa_interactive(x, max_cells = 100)
}
```

### Some statistics

``` r

# --- PCA on shape space is already in reducedDim ---
# Can be used with Voyager for spatial autocorrelation of shape:
colGraph(sfe, "knn") <- findSpatialNeighbors(sfe, method = "knearneigh", k = 6)
sfe$shape_pc1 <- reducedDim(sfe, "EFA_PCA")[, 1]
hist(sfe$shape_pc1)
```

![](stellfou_files/figure-html/lkvoy-1.png)

## Shape analysis sketch

We continue with the sfe.

``` r

  library(SpatialFeatureExperiment)
  library(SummarizedExperiment)
  library(SFEData)
  library(stellfou)


bbox_roi <- c(xmin = 0, xmax = 1000, ymin = -1000, ymax = 0)
Voyager::plotGeometry(sfe,
  colGeometryName = c("cellSeg", "nucSeg"),
  fill = FALSE, dark = TRUE,
  image_id = "morphology_focus",
  channel = 3:1,                    # BGR -> RGB for display
  normalize_channels = TRUE,
  bbox = bbox_roi,
  show_axes = TRUE
)
```

![](stellfou_files/figure-html/sketch-1.png)

``` r

  # --- Run the full pipeline ---
  sfe <- run_efa_pipeline(sfe, n_harmonics = 12)
```

    ## Extracting cell boundaries...

    ## Computing EFA (12 harmonics)...

    ##   Successfully computed EFA for 6272 / 6272 cells.

    ##   EFA result fields: A, B, C, D, size, theta, psi, ao, co, lnef

    ## Storing in SFE...

    ##   0 cells have NA shape descriptors (degenerate boundaries).

    ## Computing per-cell goodness-of-fit...

    ##   Median rel. mean deviation: 0.00124

    ##   Median area ratio: 0.9998

    ## Running PCA on shape space...

    ## Done. New reducedDims: 'EFA', 'EFA_PCA'.

    ## New colData columns: 'efa_complexity', 'efa_ellipticity', 'efa_gof_*'.

``` r

  # --- Inspect shape descriptors and goodness-of-fit ---
  head(colData(sfe)[, c("efa_complexity", "efa_ellipticity")])
```

    ## DataFrame with 6 rows and 2 columns
    ##            efa_complexity efa_ellipticity
    ##                 <integer>       <numeric>
    ## abclkehb-1              3        0.968491
    ## abcnopgp-1              2        0.983748
    ## abcobdon-1              2        0.989320
    ## abcohgbl-1              3        0.978474
    ## abcoochm-1              1        0.991878
    ## abcoplda-1              3        0.971002

``` r

  # GoF summary across all cells
  gof_cols <- grep("^efa_gof_", names(colData(sfe)), value = TRUE)
  summary(as.data.frame(colData(sfe)[, gof_cols]))
```

    ##  efa_gof_mean_dev   efa_gof_max_dev   efa_gof_symmetric_hausdorff
    ##  Min.   :0.008427   Min.   :0.03299   Min.   :0.03299            
    ##  1st Qu.:0.027264   1st Qu.:0.10612   1st Qu.:0.10612            
    ##  Median :0.033008   Median :0.13614   Median :0.13614            
    ##  Mean   :0.036783   Mean   :0.15040   Mean   :0.15041            
    ##  3rd Qu.:0.042031   3rd Qu.:0.17785   3rd Qu.:0.17785            
    ##  Max.   :0.236153   Max.   :0.74138   Max.   :0.74138            
    ##  efa_gof_rel_mean_dev efa_gof_area_ratio efa_gof_power_captured
    ##  Min.   :0.000470     Min.   :0.9974     Min.   :1             
    ##  1st Qu.:0.001069     1st Qu.:0.9996     1st Qu.:1             
    ##  Median :0.001244     Median :0.9998     Median :1             
    ##  Mean   :0.001270     Mean   :0.9997     Mean   :1             
    ##  3rd Qu.:0.001449     3rd Qu.:0.9999     3rd Qu.:1             
    ##  Max.   :0.002526     Max.   :1.0018     Max.   :1

``` r

  # Distribution of relative mean deviation
  hist(sfe$efa_gof_rel_mean_dev, breaks = 50,
       main = "EFA reconstruction error\n(mean deviation / perimeter)",
       xlab = "Relative mean deviation", col = "grey80")
```

![](stellfou_files/figure-html/sketch-2.png)

``` r

  # Identify cells with poor fits (may need more harmonics)
  poor_fit <- which(sfe$efa_gof_rel_mean_dev > 0.01)
  message(length(poor_fit), " cells have > 1% relative mean deviation")
```

    ## 0 cells have > 1% relative mean deviation

``` r

  # --- Visualize progressive reconstruction for a few cells ---
  # x was already built above; reuse it here
  plot_efa_reconstruction(x,
                          cell_ids = names(x@boundaries)[1:3],
                          n_harmonics_seq = c(1, 3, 6, 12))
```

![](stellfou_files/figure-html/sketch-3.png)

``` r

  # --- PCA on shape space is already in reducedDim ---
  # --- Spatial autocorrelation of cell shape ---
  library(Voyager)

  # Global Moran's I: are similar shapes spatially clustered?
  sfe <- spatial_shape_analysis(sfe, k = 6, n_pcs = 5)
```

    ## Computing Moran's I for: shape_PC1, shape_PC2, shape_PC3, shape_PC4, shape_PC5, efa_ellipticity, efa_complexity

    ## 
    ## Global Moran's I for shape features:

    ##   shape_PC1: see colFeatureData(sfe)

    ##   shape_PC2: see colFeatureData(sfe)

    ##   shape_PC3: see colFeatureData(sfe)

    ##   shape_PC4: see colFeatureData(sfe)

    ##   shape_PC5: see colFeatureData(sfe)

    ##   efa_ellipticity: see colFeatureData(sfe)

    ##   efa_complexity: see colFeatureData(sfe)

``` r

  # Prints Moran's I for shape_PC1..PC5, ellipticity, complexity.
  # Moran's I > 0 and significant = positive spatial autocorrelation
  #   (nearby cells have similar shapes — expected in organized tissue)
  # Moran's I ~ 0 = random spatial distribution of shape
  # Moran's I < 0 = nearby cells are morphologically dissimilar (rare)

  # Local Moran's I (LISA): WHERE are the shape clusters?

  sfe <- shape_lisa(sfe, feature = "shape_PC1", nsim = 999)
```

    ## Computing local Moran's I for 'shape_PC1' (999 permutations)...

    ## LISA clusters for 'shape_PC1':

    ##   High-High: 245

    ##   High-Low: 156

    ##   Low-High: 51

    ##   Low-Low: 337

    ##   Not significant: 5483

``` r

  # Low-Low = clusters of cells with low shape_PC1
  # High-High = clusters of cells with high shape_PC1
  # High-Low / Low-High = outlier cells unlike their neighbors

  # Shape heterogeneity: where are tissue boundaries?

  sfe <- neighborhood_shape_heterogeneity(sfe, feature = "efa_ellipticity")
```

    ## Stored neighborhood heterogeneity as 'nbhd_sd_efa_ellipticity'.

    ##   Median: 0.0096  Max: 0.1833

``` r

  # Cells at tissue interfaces (epithelial/stromal boundaries)
  # will have high neighborhood SD because their neighbors
  # include cells of a different morphological type.

  # --- Correlate shape with gene expression ---
  # e.g., test whether shape complexity associates with a gene:
  # Use log1p(counts) if logcounts assay is not yet available
  count_mat <- assay(sfe, "counts")

  # --- Cross-correlation: shape vs expression in spatial context ---
  # Do cells in morphologically homogeneous regions also show
  # coordinated gene expression?
  test_gene = "EPCAM"
  rownames(count_mat) = make.names(rowData(sfe)$Symbol, unique=TRUE)

    sfe[[paste0(test_gene, "_log1p")]] <- log1p(count_mat[test_gene, ])
    # Lee's L statistic: bivariate spatial association
    # (requires Voyager >= 0.5 or spdep::lee.test directly)
     spdep::lee.mc(sfe$shape_PC1,
                 sfe[[paste0(test_gene, "_log1p")]],
                 get_listw(sfe, "knn"), length(sfe$shape_PC1), alternative="two.sided") 
```

    ## 
    ##  Monte-Carlo simulation of Lee's L
    ## 
    ## data:  sfe$shape_PC1 ,  sfe[[paste0(test_gene, "_log1p")]] 
    ## weights: get_listw(sfe, "knn")  
    ## number of simulations + 1: 6273 
    ## 
    ## statistic = -0.048858, observed rank = 1, p-value = 0.0003188
    ## alternative hypothesis: two.sided
