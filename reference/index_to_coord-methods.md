# Convert linear indices to voxel centres in world coordinates

As in
[`index_to_grid`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_grid-methods.md),
dense and sparse images use the same full array, including voxels
outside any mask. Only spatial dimensions contribute to the result. The
same voxel in two volumes of a 4D image has the same world coordinates.

## Usage

``` r
index_to_coord(x, idx)

# S4 method for class 'NeuroSpace,numeric'
index_to_coord(x, idx)

# S4 method for class 'NeuroObj,numeric'
index_to_coord(x, idx)
```

## Arguments

- x:

  A `NeuroSpace` or an image with a space.

- idx:

  One-based linear indices in the full array, in R array order.

## Value

A numeric matrix with one row per index and one column per spatial
dimension.

## Examples

``` r
bvol <- NeuroVol(array(0, c(10,10,10)), NeuroSpace(c(10,10,10), c(1,1,1)))
idx <- 1:10
g <- index_to_coord(bvol, idx)
idx2 <- coord_to_index(bvol, g)
all.equal(idx, idx2)
#> [1] TRUE

# Where, in millimetres, is the largest value of a map?
vol <- read_vol(system.file("extdata", "mni_downsampled.nii.gz",
                            package = "neuroim2"))
index_to_coord(vol, which.max(vol))
#>           [,1]     [,2]      [,3]
#> [1,] -43.72921 -3.43872 -29.75004
```
