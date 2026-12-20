# Get Extension by Code

Retrieve extensions with a specific extension code from a list, an image
or a header.

## Usage

``` r
extension(x, ecode)

# S4 method for class 'NeuroObj,numeric'
extension(x, ecode)

# S4 method for class 'FileMetaInfo,numeric'
extension(x, ecode)

# S4 method for class 'ANY,ANY'
extension(x, ecode)

# S4 method for class 'NiftiExtensionList,numeric'
extension(x, ecode)
```

## Arguments

- x:

  A
  [`NiftiExtensionList-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtensionList-class.md)
  object, a neuroim2 image (`NeuroObj`), a header (`FileMetaInfo`), or
  an RNifti image (passed to
  [`RNifti::extension()`](https://rdrr.io/pkg/RNifti/man/extensions.html)).

- ecode:

  Integer extension code to filter by.

## Value

A
[`NiftiExtensionList-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtensionList-class.md)
containing only extensions with the specified code. For a list, an empty
list when none has the code; for an image or header, `NULL` when none
has it (as
[`RNifti::extension()`](https://rdrr.io/pkg/RNifti/man/extensions.html)
returns).
