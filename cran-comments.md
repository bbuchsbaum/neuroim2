## neuroim2 0.20.0

This is a feature release that updates CRAN 0.19.2. NEWS lists every change, including those that alter results. The main points are:

* `mmap`, `bigstatsr`, `RNiftyReg` and `patchwork` move from Imports to Suggests. Functions that need one of them stop with an error naming the package when it is not installed. `stringr` is no longer used.
* On R 4.6 and later, several functions no longer copy a whole image when reading data that R shares between objects.
* Dense CIFTI-2 files can be read, and arithmetic and related operations now work on every four-dimensional image class.
* Errors in resampling, filtering, coordinate conversion and file input/output are corrected.

## Check results

R CMD check --as-cran on the source package:

* macOS 27.2 (Apple Silicon), R 4.5.1: 0 errors, 1 warning, 2 notes.
* Ubuntu 26.04 (aarch64), R 4.6.2, without the manual and vignettes: 0 errors, 0 warnings, 1 note.
* The same Ubuntu system without `mmap`, `bigstatsr`, `RNiftyReg` and `patchwork`: 0 errors, 0 warnings, 1 note.

The macOS warning comes from R 4.5.1's own header, R_ext/Boolean.h, which names a warning group that Apple clang 21 does not recognise. The macOS notes say that the current time could not be verified and that the system's HTML Tidy is too old to validate the HTML manual.

The Ubuntu note lists -Wdate-time, -Werror=format-security and -Wformat. These are default compiler flags of that R build; the package does not set them.

## Reverse dependencies

One CRAN package, bidser, uses neuroim2 (Suggests). R CMD check of bidser 0.5.2 with neuroim2 0.20.0, without the manual and vignettes, gave Status: OK.
