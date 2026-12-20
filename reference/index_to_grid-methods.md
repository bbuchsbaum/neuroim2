# Convert linear indices to grid coordinates

Dense and sparse images use the same full array, including voxels
outside any mask. To select only mask voxels in a sparse vector, use
[`coords`](https://bbuchsbaum.github.io/neuroim2/reference/coords.md).

## Usage

``` r
index_to_grid(x, idx)

# S4 method for class 'NeuroSlice,numeric'
index_to_grid(x, idx)

# S4 method for class 'NeuroSpace,numeric'
index_to_grid(x, idx)

# S4 method for class 'NeuroVec,index'
index_to_grid(x, idx)

# S4 method for class 'NeuroVec,integer'
index_to_grid(x, idx)

# S4 method for class 'NeuroVol,index'
index_to_grid(x, idx)

# S4 method for class 'NeuroVol,integer'
index_to_grid(x, idx)

# S4 method for class 'NeuroObj,numeric'
index_to_grid(x, idx)
```

## Arguments

- x:

  A `NeuroSpace` or an image with a space.

- idx:

  One-based linear indices in the full array, in R array order.

## Value

A numeric matrix with one row per index and one column per dimension.
For a 4D `NeuroVec`, the fourth column is the volume number.

## See also

[`grid_to_index`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
for the inverse operation

## Examples

``` r

 bvol <- NeuroVol(array(0, c(10,10,10)), NeuroSpace(c(10,10,10), c(1,1,1)))
 idx <- 1:10
 g <- index_to_grid(bvol, idx)
 bvol[g]
#>  [1] 0 0 0 0 0 0 0 0 0 0

slice_space <- NeuroSpace(c(10, 10))
slice_data <- matrix(1:100, 10, 10)
slice <- NeuroSlice(slice_data, slice_space)

# Convert single index
coords <- index_to_grid(slice, 55)

# Convert multiple indices
indices <- c(1, 25, 50, 75, 100)
coords_mat <- index_to_grid(slice, indices)
```
