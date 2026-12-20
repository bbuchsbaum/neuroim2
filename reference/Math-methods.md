# Mathematical functions on neuroimaging objects

Methods for the `Math` and `Math2` group generics (`abs`, `sqrt`, `exp`,
`log`, `round`, `signif`, ...).

## Usage

``` r
# S4 method for class 'NeuroVec'
Math(x)

# S4 method for class 'SparseNeuroVol'
Math(x)

# S4 method for class 'NeuroVec'
Math2(x, digits)

# S4 method for class 'SparseNeuroVol'
Math2(x, digits)
```

## Arguments

- x:

  A `NeuroVec` or `SparseNeuroVol`.

- digits:

  Number of digits for `round` and `signif`.

## Value

An image of the same space (see Details), or a plain vector for the
cumulative functions.

## Details

On a `DenseNeuroVec` the result is a `DenseNeuroVec` on the same space,
as it always was. Every other `NeuroVec` class (sparse, memory-mapped,
file-backed, big, sequence) is read into a `DenseNeuroVec` and gives the
same result. A `SparseNeuroVol` (and a `ClusteredNeuroVol`) gives a
`DenseNeuroVol`, as a `DenseNeuroVol` does. The cumulative functions
(`cumsum`, `cumprod`, `cummax`, `cummin`) return a plain vector in array
order, as they do for a base array.

## Examples

``` r
sp <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
vec <- DenseNeuroVec(array(-11:12, c(2, 2, 2, 3)), sp)
abs(vec)
#> <DenseNeuroVec> [7.3 Kb] 
#> ── Spatial ───────────────────────────────────────────────────────────────────── 
#>   Dimensions    : 2 x 2 x 2 (3 timepoints)
#>   Spacing       : 1 x 1 x 1
#>   Origin        : 0, 0, 0
#>   Orientation   : RAS
#> ── Data ──────────────────────────────────────────────────────────────────────── 
#>   Mean +/- SD   : 7.500 +/- 2.449 (t=1)
#>   Label         : none
round(vec / 3, 1)
#> , , 1, 1
#> 
#>      [,1] [,2]
#> [1,] -3.7 -3.0
#> [2,] -3.3 -2.7
#> 
#> , , 2, 1
#> 
#>      [,1] [,2]
#> [1,] -2.3 -1.7
#> [2,] -2.0 -1.3
#> 
#> , , 1, 2
#> 
#>      [,1] [,2]
#> [1,] -1.0 -0.3
#> [2,] -0.7  0.0
#> 
#> , , 2, 2
#> 
#>      [,1] [,2]
#> [1,]  0.3  1.0
#> [2,]  0.7  1.3
#> 
#> , , 1, 3
#> 
#>      [,1] [,2]
#> [1,]  1.7  2.3
#> [2,]  2.0  2.7
#> 
#> , , 2, 3
#> 
#>      [,1] [,2]
#> [1,]  3.0  3.7
#> [2,]  3.3  4.0
#> 
```
