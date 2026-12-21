# Get spatial grid indices of mask or region voxels

Get spatial grid indices of mask or region voxels

## Usage

``` r
indices(x)

# S4 method for class 'IndexLookupVol'
indices(x)

# S4 method for class 'ROIVol'
indices(x)

# S4 method for class 'ROIVec'
indices(x)

# S4 method for class 'AbstractSparseNeuroVec'
indices(x)
```

## Arguments

- x:

  A `SparseNeuroVec`, `BigNeuroVec`, `IndexLookupVol`, `ROIVol` or
  `ROIVec`.

## Value

One-based linear indices in the full 3D spatial grid, in the same order
as the rows of
[`coords`](https://bbuchsbaum.github.io/neuroim2/reference/coords.md)`(x)`.
For sparse vectors and lookup volumes, this is increasing index order.

## Examples

``` r
x <- IndexLookupVol(NeuroSpace(c(4, 4, 1)), c(7, 16))
indices(x)                        # 7, 16
#> [1]  7 16
index_to_coord(x, indices(x))      # mask voxels in world coordinates
#>      [,1] [,2] [,3]
#> [1,]    2    1    0
#> [2,]    3    3    0
roi <- ROIVol(NeuroSpace(c(4, 4, 1)), coords(x), data = c(1, 2))
indices(roi)
#> [1]  7 16
```
