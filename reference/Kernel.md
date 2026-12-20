# Create a Kernel object from a function of distance from kernel center

This function creates a Kernel object using a kernel function (`FUN`)
that takes the distance from the center of the kernel as its first
argument.

## Usage

``` r
Kernel(kerndim, vdim, FUN = dnorm, ...)
```

## Arguments

- kerndim:

  A numeric vector representing the dimensions in voxels of the kernel.

- vdim:

  A numeric vector representing the dimensions of the voxels in real
  units.

- FUN:

  The kernel function taking its first argument representing the
  distance from the center of the kernel (default: `dnorm`).

- ...:

  Additional parameters to the kernel function, `FUN`.

## Value

A Kernel object with the specified dimensions, voxel dimensions, and
kernel function.

## Details

Each weight is `FUN` evaluated at the Euclidean distance, in the units
of `vdim`, between the centre of that voxel and the centre of the
kernel; the weights are then scaled to sum to 1. An even entry of
`kerndim` is reduced by one, so the kernel always has a centre voxel.

## Examples

``` r
kdim <- c(3, 3, 3)
vdim <- c(1, 1, 1)
k <- Kernel(kerndim = kdim, vdim = vdim, FUN = dnorm, sd = 1)
```
