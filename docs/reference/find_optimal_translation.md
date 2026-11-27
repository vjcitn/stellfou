# Find optimal translation shift between two point sets

Computes the optimal integer translation shift (drow, dcol) that maps a
set of source points to a set of target points by minimizing the average
distance to the nearest target point.

## Usage

``` r
find_optimal_translation(
  src_pts,
  target_pts,
  search_range = list(row = -30:30, col = -30:30)
)
```

## Arguments

- src_pts:

  A matrix or data.frame of source coordinates (n x 2).

- target_pts:

  A matrix or data.frame of target coordinates (m x 2).

- search_range:

  A list of two integer vectors specifying the search range for rows and
  cols, e.g., `list(row = -20:20, col = -20:20)`.

## Value

A list with components: - shift: A numeric vector c(drow, dcol) of the
optimal shift. - mean_dist: The minimum mean distance achieved.

## Examples

``` r
src <- matrix(c(10, 10, 20, 20), ncol = 2, byrow = TRUE)
target <- matrix(c(12, 11, 22, 21), ncol = 2, byrow = TRUE)
res <- find_optimal_translation(src, target, list(row = 0:5, col = 0:5))
print(res$shift)
#> row col 
#>   2   1 
```
