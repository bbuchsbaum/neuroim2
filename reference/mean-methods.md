# Temporal Mean of a NeuroVec

Computes the voxel-wise mean across the 4th dimension (time), returning
a 3D
[`DenseNeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/DenseNeuroVol-class.md)
or
[`SparseNeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVol-class.md).

## Usage

``` r
# S4 method for class 'ClusteredNeuroVec'
mean(x, ..., na.rm = FALSE)

# S4 method for class 'DenseNeuroVec'
mean(x, ..., na.rm = FALSE)

# S4 method for class 'SparseNeuroVec'
mean(x, ..., na.rm = FALSE)

# S4 method for class 'NeuroVec'
mean(x, ..., na.rm = FALSE)

# S4 method for class 'SparseNeuroVol'
mean(x, ..., na.rm = FALSE)
```

## Arguments

- x:

  A
  [`NeuroVec`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVec-class.md)
  object.

- ...:

  Additional arguments (currently unused).

- na.rm:

  Logical; if `TRUE`, missing values are omitted before computing the
  temporal mean at each voxel.

## Value

A
[`NeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVol-class.md)
containing the temporal mean at each voxel.

## Details

For a `ClusteredNeuroVec`, the mean volume holds each cluster's mean
over time in every voxel of that cluster and `NA` outside the clusters,
as `x[,,,t]` does. It used to return `NA` with a warning, while the
other 4-D classes returned the mean volume.

[`mean()`](https://rdrr.io/r/base/mean.html) on a `SparseNeuroVol` is
the mean over all voxels of the grid, zero outside the stored voxels, as
for the dense volume.

## Examples

``` r
bspace <- NeuroSpace(c(10, 10, 10, 20), c(1, 1, 1))
dat <- array(rnorm(10 * 10 * 10 * 20), c(10, 10, 10, 20))
vec <- DenseNeuroVec(dat, bspace)
mean_vol <- mean(vec)
dim(mean_vol)  # 10 10 10
#> [1] 10 10 10
```
