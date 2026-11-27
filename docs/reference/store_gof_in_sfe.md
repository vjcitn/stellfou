# Store GoF metrics in colData of an SFE object

Store GoF metrics in colData of an SFE object

## Usage

``` r
store_gof_in_sfe(sfe, gof_df, prefix = "efa_gof_")
```

## Arguments

- sfe:

  SpatialFeatureExperiment object

- gof_df:

  Output of efa_goodness_of_fit()

- prefix:

  Column name prefix (default "efa_gof\_")

## Value

Modified SFE object
