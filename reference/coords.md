# Extract voxel coordinates from a mask or region of interest

For a sparse vector or lookup volume, `coords(x)` returns the spatial
grid coordinates of all mask voxels in
[`indices`](https://bbuchsbaum.github.io/neuroim2/reference/indices-methods.md)`(x)`
order. `coords(x, i)` drops voxels outside the mask and preserves the
order and duplicates of the remaining indices. Missing values and
indices outside the spatial grid are errors.

## Usage

``` r
coords(x, ...)

# S4 method for class 'IndexLookupVol'
coords(x, i)

# S4 method for class 'ROIVol'
coords(x, real = FALSE)

# S4 method for class 'ROICoords'
coords(x, real = FALSE)

# S4 method for class 'AbstractSparseNeuroVec'
coords(x, i)
```

## Arguments

- x:

  A `SparseNeuroVec`, `BigNeuroVec`, `IndexLookupVol` or region of
  interest (`ROICoords`, `ROIVol` or `ROIVec`).

- ...:

  Arguments for the selected method.

- i:

  Optional one-based linear indices in the full 3D spatial grid, in R
  array order. The first mask voxel has index `indices(x)[1]`.

- real:

  For a region of interest, return voxel centres in world coordinates
  when `TRUE`. This requires an image space.

## Value

A matrix of coordinates. For a sparse vector or lookup volume, there are
three columns and one row per match. No matches give a zero-row,
three-column matrix.

## Details

To convert every index, including those outside the mask, use
[`index_to_grid`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_grid-methods.md)
for grid coordinates or
[`index_to_coord`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_coord-methods.md)
for world coordinates. To find the position of a voxel within the mask,
use
[`lookup`](https://bbuchsbaum.github.io/neuroim2/reference/lookup.md).

## Examples

``` r
x <- IndexLookupVol(NeuroSpace(c(4, 4, 1)), c(7, 16))
coords(x)                      # (3, 2, 1) and (4, 4, 1)
#>      [,1] [,2] [,3]
#> [1,]    3    2    1
#> [2,]    4    4    1
coords(x, 1)                   # no matches
#>      [,1] [,2] [,3]
coords(x, indices(x)[1])       # the first mask voxel, (3, 2, 1)
#>      [,1] [,2] [,3]
#> [1,]    3    2    1
coords(x, c(16, 1, 7, 7))      # voxels 16, 7 and 7
#>      [,1] [,2] [,3]
#> [1,]    4    4    1
#> [2,]    3    2    1
#> [3,]    3    2    1
index_to_grid(x, c(1, 7, 16))  # all three voxels
#>      [,1] [,2] [,3]
#> [1,]    1    1    1
#> [2,]    3    2    1
#> [3,]    4    4    1

roi <- ROICoords(matrix(c(1, 1, 1, 2, 2, 2), ncol = 3, byrow = TRUE))
coords(roi)
#>      [,1] [,2] [,3]
#> [1,]    1    1    1
#> [2,]    2    2    2
```
