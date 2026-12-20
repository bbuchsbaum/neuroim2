# Missing values in neuroimaging objects

[`is.na()`](https://rdrr.io/r/base/NA.html) on any `NeuroVec` or
`SparseNeuroVol` returns a plain logical array of the image's
dimensions, as it does for a `DenseNeuroVol`.

## Usage

``` r
# S4 method for class 'NeuroVec'
is.na(x)

# S4 method for class 'SparseNeuroVol'
is.na(x)
```

## Arguments

- x:

  A `NeuroVec` or `SparseNeuroVol`.

## Value

A logical array with `dim(x)`.
