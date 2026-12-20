# Get Extensions from an Object

Generic function to retrieve NIfTI extensions from various object types.

## Usage

``` r
extensions(x, ...)

# S4 method for class 'NiftiExtensionList'
extensions(x, ...)

# S4 method for class 'list'
extensions(x, ...)

# S4 method for class 'NeuroObj'
extensions(x, ...)

# S4 method for class 'FileMetaInfo'
extensions(x, ...)

# S4 method for class 'ANY'
extensions(x, ...)
```

## Arguments

- x:

  An object potentially containing extensions.

- ...:

  Additional arguments (currently unused).

## Value

A
[`NiftiExtensionList-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtensionList-class.md)
object, empty when the object has no extensions. For an object of
another package (an RNifti `niftiImage`, say) the call is passed to
[`RNifti::extensions()`](https://rdrr.io/pkg/RNifti/man/extensions.html).

## Examples

``` r
f <- tempfile(fileext = ".nii")
vol <- DenseNeuroVol(array(1, c(2, 2, 2)), NeuroSpace(c(2L, 2L, 2L)))
write_vol(vol, f)
extensions(read_vol(f))         # an empty NiftiExtensionList
#> NIfTI Extension List (0 extensions)
has_extensions(read_header(f))  # FALSE
#> [1] FALSE
```
