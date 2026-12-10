# Extract the voxel models of a dense CIFTI image

Extract the voxel models of a dense CIFTI image

## Usage

``` r
as_neurovec(x, structure = NULL)
```

## Arguments

- x:

  A dense image returned by
  [`read_cifti`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md).

- structure:

  Optionally select one voxel structure, such as `"THALAMUS_LEFT"`. The
  default includes all voxel brain models.

## Value

An in-memory
[`SparseNeuroVec`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVec-class.md),
including for a single map. The mask identifies sampled voxels
independently of value, and its affine maps voxel indices to world
millimetres. Scalar and label map names become volume labels. The
original measurement mapping (including label tables or series units) is
retained in `header(result)$raw$cifti_measurements`. For an increasing
time axis in seconds, `header(result)$TR` and
`header(result)$raw$toffset` give the interval and start in seconds.
