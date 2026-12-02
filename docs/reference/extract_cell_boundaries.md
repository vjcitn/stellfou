# sfe_efa_bridge.R – code created in dialogue with claude.ai Opus 4.6 medium, June 3 2026

Bridge between SpatialFeatureExperiment cell boundary polygons and
Elliptic Fourier Analysis (Momocs).

## Usage

``` r
extract_cell_boundaries(sfe, geom_name = "cellSeg", n_points = 200)
```

## Arguments

- sfe:

  A SpatialFeatureExperiment object

- geom_name:

  Name of the colGeometry, typically "cellSeg"

- n_points:

  If not NULL, resample each boundary to this many equally-spaced points
  (recommended for EFA comparability)

## Value

A named list of (n x 2) matrices, one per cell

## Details

Extracts cell segmentation polygons from an SFE object, computes EFA
coefficients per cell, stores them as a reducedDim or colData, and
provides reconstruction/visualization.

Dependencies: BiocManager::install("SpatialFeatureExperiment")
install.packages("Momocs") \# optional: install.packages("pliman")
Extract cell boundary coordinate matrices from an SFE object
