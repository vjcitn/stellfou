# Add EFA coefficients as a reducedDim in the SFE object

Add EFA coefficients as a reducedDim in the SFE object

## Usage

``` r
store_efa_in_sfe(sfe, x, name = "EFA")
```

## Arguments

- sfe:

  A SpatialFeatureExperiment object

- x:

  A `CellEFA` object (output of compute_efa())

- name:

  Name for the reducedDim slot (default "EFA")

## Value

The modified SFE object
