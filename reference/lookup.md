# Find voxel positions within a mask

Find voxel positions within a mask

## Usage

``` r
lookup(x, i, ...)

# S4 method for class 'IndexLookupVol,numeric'
lookup(x, i)

# S4 method for class 'AbstractSparseNeuroVec,numeric'
lookup(x, i)
```

## Arguments

- x:

  A `SparseNeuroVec`, `BigNeuroVec` or `IndexLookupVol`.

- i:

  One-based linear indices in the full 3D spatial grid.

- ...:

  Additional arguments.

## Value

An integer vector with one entry per requested voxel. Each entry is the
voxel's one-based position in
[`indices`](https://bbuchsbaum.github.io/neuroim2/reference/indices-methods.md)`(x)`,
or zero if the voxel is outside the mask.

## See also

[`coords`](https://bbuchsbaum.github.io/neuroim2/reference/coords.md)
for the grid coordinates of mask voxels.

## Examples

``` r
x <- IndexLookupVol(NeuroSpace(c(4, 4, 1)), c(7, 16))
indices(x)                # 7, 16
#> [1]  7 16
lookup(x, c(1, 7, 16))    # 0, 1, 2
#> [1] 0 1 2
```
