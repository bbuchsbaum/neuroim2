# convert n-dimensional real world coordinates to 1D indices

convert n-dimensional real world coordinates to 1D indices

## Usage

``` r
coord_to_index(x, coords)

# S4 method for class 'NeuroSpace,matrix'
coord_to_index(x, coords)

# S4 method for class 'NeuroSpace,numeric'
coord_to_index(x, coords)

# S4 method for class 'NeuroVol,matrix'
coord_to_index(x, coords)

# S4 method for class 'NeuroObj,ANY'
coord_to_index(x, coords)

# S4 method for class 'NeuroSpace,data.frame'
coord_to_index(x, coords)
```

## Arguments

- x:

  the object: a `NeuroSpace`, or anything that has one, such as a
  `NeuroVol` or `NeuroVec`

- coords:

  real world coordinates: a matrix or data frame with one point per row,
  or a vector giving a single point

## Value

An integer `vector` of 1D indices corresponding to `coords`: each point
maps to the voxel whose centre is nearest. A point outside the field of
view, or with a missing coordinate, gives `NA` for that row
([`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
errors instead, since a voxel index outside the grid is a mistake rather
than data).

## Examples

``` r
bvol <- NeuroVol(array(0, c(10,10,10)), NeuroSpace(c(10,10,10), c(1,1,1)))
coords <- matrix(c(.5,.5,.5, 1.5,1.5,1.5), ncol=3, byrow=TRUE)
idx <- coord_to_index(bvol, coords)
coords2 <- index_to_coord(bvol, idx)
all.equal(coords, coords2)
#> [1] "Mean relative difference: 0.5"
```
