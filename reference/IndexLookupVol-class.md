# Map spatial voxel indices to positions within a mask

An `IndexLookupVol` records which voxels belong to a mask, regardless of
their image values.
[`indices`](https://bbuchsbaum.github.io/neuroim2/reference/indices-methods.md)`(x)`
lists their full grid indices in increasing order.
[`lookup`](https://bbuchsbaum.github.io/neuroim2/reference/lookup.md)`(x, i)`
gives the position of each voxel in that list, or zero for a voxel
outside the mask.
[`coords`](https://bbuchsbaum.github.io/neuroim2/reference/coords.md)`(x, i)`
gives the spatial grid coordinates of the matches.

## Usage

``` r
IndexLookupVol(space, indices)
```

## Arguments

- space:

  A
  [`NeuroSpace`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroSpace-class.md)
  defining the spatial grid.

- indices:

  One-based linear indices of the voxels to include in the mask. The
  constructor sorts the indices and removes duplicates.

## Value

An `IndexLookupVol` object.

## Slots

- `space`:

  The
  [`NeuroSpace`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroSpace-class.md)
  defining the grid.

- `indices`:

  Sorted, unique, one-based linear indices of the mask voxels.

- `map`:

  An integer vector with one entry per spatial voxel, containing its
  position within the mask or zero.

## Examples

``` r
x <- IndexLookupVol(NeuroSpace(c(4, 4, 1)), c(16, 7, 7))
indices(x)                # 7, 16
#> [1]  7 16
lookup(x, c(1, 7, 16))    # 0, 1, 2
#> [1] 0 1 2
coords(x, c(1, 7, 16))    # (3, 2, 1) and (4, 4, 1)
#>      [,1] [,2] [,3]
#> [1,]    3    2    1
#> [2,]    4    4    1
```
