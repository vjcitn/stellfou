# Compute Jaccard Lack-of-Fit between two shapes

Computes the Lack-of-Fit (1 - IoU / Jaccard Index) between two shape
geometries. The shapes can be provided as coordinate matrices or sf
geometry objects.

## Usage

``` r
compute_jaccard_lof(shape1, shape2)
```

## Arguments

- shape1:

  A coordinate matrix (n x 2) or an sf polygon object.

- shape2:

  A coordinate matrix (m x 2) or an sf polygon object.

## Value

A numeric value representing the Lack-of-Fit (between 0 and 1).

## Examples

``` r
library(sf)
#> Linking to GEOS 3.13.0, GDAL 3.8.5, PROJ 9.5.1; sf_use_s2() is TRUE
# Create two overlapping squares
s1 <- st_polygon(list(matrix(c(0,0, 4,0, 4,4, 0,4, 0,0), ncol=2, byrow=TRUE)))
s2 <- st_polygon(list(matrix(c(2,0, 6,0, 6,4, 2,4, 2,0), ncol=2, byrow=TRUE)))
lof <- compute_jaccard_lof(s1, s2)
print(lof)  # Intersection is 8, Union is 24, IoU is 1/3, LoF is 2/3
#> [1] 0.6666667
```
