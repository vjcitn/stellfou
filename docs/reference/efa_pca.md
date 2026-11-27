# PCA on EFA coefficients and optionally store in SFE

PCA on EFA coefficients and optionally store in SFE

## Usage

``` r
efa_pca(sfe, efa_dim_name = "EFA", n_pcs = 10, store_name = "EFA_PCA")
```

## Arguments

- sfe:

  SFE object with EFA reducedDim already stored

- efa_dim_name:

  Name of the EFA reducedDim

- n_pcs:

  Number of PCs to retain

- store_name:

  Name for the PCA reducedDim (NULL = don't store)

## Value

prcomp result, invisibly
