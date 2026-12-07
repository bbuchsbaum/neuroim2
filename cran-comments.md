## neuroim2 0.19.2

This patch addresses the December 7 CRAN report for 0.19.1. On all four macOS checks, read_header() correctly rejected an invalid file. The test failed because cli wrapped the diagnostic across lines. The two assertions for invalid headers now allow whitespace between the expected words. The package's R and compiled sources are identical to those in the CRAN 0.19.1 tarball.

## Check results

R CMD check --as-cran on Apple Silicon macOS 27.2 with R 4.5.1 completed with 0 errors, 1 warning and 1 note. The package tests passed (7,691 expectations), as did the examples, vignette rebuild and PDF manual.

The installation warning comes from R 4.5.1's R_ext/Boolean.h. Apple clang 21 reports the same unknown warning group when compiling that header alone. The note concerns the system HTML Tidy. A separate run of R's HTML validation with Tidy 5.8.0 passed all 279 manual topics.

Both revised assertions passed at every console width from 20 to 120 columns on Apple Silicon. A focused Intel R 4.3.2 check under Rosetta also passed over the same widths.
