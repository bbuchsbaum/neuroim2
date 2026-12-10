# A file-backed dense CIFTI-2 image

An experimental, geometry-free descriptor for measurements sampled at
surface vertices and volume voxels. Opening an image reads its header
and axes. The numeric payload stays in the source file.

## Usage

``` r
# S4 method for class 'CiftiImage'
dim(x)

# S4 method for class 'CiftiImage'
show(object)
```

## Arguments

- x, object:

  A file-backed CIFTI descriptor.

## Slots

- `path`:

  Absolute source path.

- `header`:

  NIfTI-2 header, including the original extension bytes.

- `axes`:

  Parsed measurement and brain-model mappings and file axis order.

## See also

[`read_cifti`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md),
[`cifti_values`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md)
