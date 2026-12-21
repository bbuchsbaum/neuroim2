# Generic function to convert voxel coordinates in the reference space (LPI) to native array space.

Generic function to convert voxel coordinates in the reference space
(LPI) to native array space.

## Usage

``` r
grid_to_grid(x, vox, ...)

# S4 method for class 'NeuroSpace,matrix'
grid_to_grid(x, vox, ...)

# S4 method for class 'matrix,matrix'
grid_to_grid(x, vox, dims = NULL, ...)
```

## Arguments

- x:

  the object: a `NeuroSpace`, or a square matrix whose leading block is
  a signed permutation applied as `vox %*% x` (row-vector convention)

- vox:

  a matrix of voxel coordinates, one point per row (LPI coordinates for
  the `NeuroSpace` method)

- ...:

  additional arguments passed to methods

- dims:

  For the matrix method, the dimensions of the input grid (the grid
  `vox` indexes). Required when the transform flips an axis, since a
  flipped output axis is offset by the size of the input axis that feeds
  it.

## Value

A numeric `matrix` of native voxel coordinates.

## Details

The two methods use different conventions. The `NeuroSpace` method
applies the signed axis permutation of `inverse_trans(x)` in column
convention, `tx %*% t(vox)`, and offsets each flipped native axis by its
size in `x`. The matrix method uses row convention,
`vox %*% x[1:n, 1:n]`, ignores the translation column, and takes the
flip offsets from `dims`. Entries of the matrix within 1e-6 of -1, 0 or
1 are rounded to those values.

## Examples

``` r
# Create a simple 3D volume in LPI orientation
space <- NeuroSpace(c(10,10,10), c(2,2,2))

# Create a reoriented space in RAS orientation
space_ras <- reorient(space, c("R", "A", "S"))

# Convert coordinates between orientations
voxel_coords <- t(matrix(c(1,1,1)))
new_coords <- grid_to_grid(space_ras, voxel_coords)
print(new_coords)
#>      [,1] [,2] [,3]
#> [1,]    1    1    1
```
