# Convert a NeuroVec to a plain vector

Flattens any `NeuroVec` to its voxel values in array order (x fastest,
then y, z and time), as `as.vector(as.array(x))` would.

Supplies an \`as.vector\` S4 method that flattens sparse volumes to a
dense vector, keeping the same voxel ordering as \`as.array\`.

## Usage

``` r
# S4 method for class 'NeuroVec'
as.vector(x, mode = "any")

# S4 method for class 'SparseNeuroVol'
as.vector(x, mode = "any")
```

## Arguments

- x:

  A \`SparseNeuroVol\` instance.

- mode:

  Optional coercion mode (see \[base::as.vector\]).

## Value

A vector of length `prod(dim(x))`.

A vector of length \`prod(dim(x))\`.
