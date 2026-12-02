# Morphologically fuse disconnected components in a binary mask

Dilates a binary mask to bridge small gaps between components, maps the
dilated components back to the original mask to group connected pieces,
and takes their union to produce clean, fused geometries.

## Usage

``` r
fuse_components(mask, brush_size = 9)
```

## Arguments

- mask:

  A binary matrix or 2D logical matrix.

- brush_size:

  Integer; size of the disk brush used for dilation (must be odd).

## Value

A matrix of the same dimensions as `mask` with fused and labeled
components.

## Examples

``` r
# Create a small binary matrix with a gap
m <- matrix(0, nrow = 20, ncol = 20)
m[3:7, 5] <- 1
m[9:13, 5] <- 1  # Gapped vertical line
fused <- fuse_components(m, brush_size = 3)
print(fused[3:13, 5])
#>  [1] 1 1 1 1 1 0 1 1 1 1 1
```
