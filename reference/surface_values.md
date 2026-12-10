# Extract CIFTI values in cortical mesh vertex order

Extract CIFTI values in cortical mesh vertex order

## Usage

``` r
surface_values(x, hemisphere, maps = NULL, fill = NA_real_)
```

## Arguments

- x:

  A dense image returned by
  [`read_cifti`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md).

- hemisphere:

  `"left"` or `"right"`.

- maps:

  One-based measurement indices. The default selects every map.

- fill:

  A numeric value for vertices absent from the file. Defaults to `NA`.
  Measured zeroes and missing measurements are preserved.

## Value

A numeric matrix with one row per selected measurement and one column
per vertex on the declared hemisphere. Column `v + 1` holds zero-based
vertex ID `v`. Rendering requires matching geometry.
