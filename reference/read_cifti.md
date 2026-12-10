# Read a dense CIFTI-2 image

Open an uncompressed dense scalar, label or time-series file with the
optional xml2 package. Only the header and mappings are read. Keep the
source file in place while using the descriptor. Reopen it after its
size or modification time changes.

## Usage

``` r
read_cifti(file)

cifti_axes(x)

cifti_structures(x)

cifti_values(x, maps = NULL, grayordinates = NULL, structure = NULL)
```

## Arguments

- file:

  Path to a single-file CIFTI-2 image.

- x:

  A `CiftiImage` returned by `read_cifti()`.

- maps:

  Map, scalar, or series indices. `NULL` selects all maps.

- grayordinates:

  One-based dense-grayordinate indices. `NULL` selects all grayordinates
  in scope. If a structure is supplied, every explicit index must belong
  to it. Order and duplicates are preserved.

- structure:

  Optional CIFTI structure name, with or without the `CIFTI_STRUCTURE_`
  prefix.

## Value

`read_cifti()` returns a file-backed `CiftiImage`. `dim(x)` gives the
number of measurements and grayordinates, in that order, including
singleton axes. `cifti_values()` returns a numeric matrix in the same
order. `cifti_axes()` returns the measurement mapping, brain models,
metadata, and the zero-based XML dimension carrying the brain models.
`cifti_structures()` returns one row per brain model with its name,
type, zero-based offset and count. File-native vertex IDs and voxel IJKs
are zero-based. R selections are one-based.

## Details

In a standard dtseries file, each grayordinate's measurements occupy one
contiguous range. Selecting a structure permits sequential reads of that
range. Selecting a few measurements across the whole brain may stream
the entire payload in bounded blocks.

For label maps, integer keys missing from the selected map's table are
returned unchanged with a warning. Noninteger or nonfinite keys are
errors. On a series axis, the interval in the stated unit is
`step * 10^exponent`; the first sample is `start * 10^exponent`. The
volume affine maps zero-based IJKs into units of `10^meter_exponent`
metres. The surface mapping contains vertex IDs and the total number of
vertices. Supply the matching mesh for rendering.

## Examples

``` r
if (FALSE) { # \dontrun{
x <- neuroim2::read_cifti("run.dtseries.nii")
cifti_structures(x)
x[2:4, ]
surface_values(x, "left", maps = 2:4)
as_neurovec(x, structure = "THALAMUS_LEFT")
} # }
```
