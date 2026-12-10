# Index measurements and grayordinates in a dense CIFTI image

A small selection can require a large read. For a standard 600-frame
float32 series with 91,282 grayordinates, `x[2:4, ]` reads the entire
219 MB payload in bounded blocks. Adjacent grayordinates in this layout
occupy consecutive bytes on disk.

## Usage

``` r
# S4 method for class 'CiftiImage,ANY,ANY,ANY'
x[i, j, ..., drop = FALSE]
```

## Arguments

- x:

  A
  [`CiftiImage`](https://bbuchsbaum.github.io/neuroim2/reference/CiftiImage-class.md).

- i, j:

  Measurement rows and grayordinate columns, respectively. Use numeric
  or logical subscripts without missing values. An omitted subscript
  selects its entire axis. Use a comma to select rows or columns.

- ...:

  Further subscripts are unsupported.

- drop:

  Logical. Keep both matrix dimensions by default.

## Value

A numeric matrix, or a vector if requested by `drop = TRUE`.

## See also

[`read_cifti`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md),
[`surface_values`](https://bbuchsbaum.github.io/neuroim2/reference/surface_values.md),
[`as_neurovec`](https://bbuchsbaum.github.io/neuroim2/reference/as_neurovec.md)
