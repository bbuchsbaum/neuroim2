# Regression tests for masked reads and read_hyper_vec() (audit 2026-12-20:
# IO-4, PERF-2). The files are written by the independent writer in
# helper-audit-nifti-writer.R; the truth is the stored values it was given.

library(neuroim2)

# Values at both ends of each type's range plus ordinary ones.
aw_extremes <- list(
  UBYTE  = c(0, 255, 1, 128),
  BYTE   = c(-128, 127, 0, -1),
  SHORT  = c(-32768, 32767, 0, -1),
  USHORT = c(0, 65535, 1, 40000),
  INT    = c(-2^31, 2^31 - 1, 0, -1),
  UINT   = c(0, 2^32 - 1, 3e9, 2^31),
  LONG   = c(-2^40, 2^40, -2^52, 2^62),
  ULONG  = c(0, 2^63, 2^40, 1),
  FLOAT  = c(-1.5, 2^100, 0, 2.25),
  DOUBLE = c(-1e300, 1e300, 0.1, -0.5)
)

aw_fill <- function(type, dims) {
  set.seed(7)
  v <- sample(aw_extremes[[type]], prod(dims), replace = TRUE)
  array(v, dims)
}

test_that("IO-4: masked reads return the stored values for every datatype, byte order and container", {
  dims <- c(5, 4, 3, 6)
  set.seed(3)
  m <- array(runif(prod(dims[1:3])) < 0.4, dims[1:3])
  for (type in names(aw_extremes)) {
    x <- aw_fill(type, dims)
    truth <- matrix(x, ncol = dims[4])[which(m), , drop = FALSE]
    for (endian in c("little", "big")) {
      for (gz in c(FALSE, TRUE)) {
        f <- tempfile(fileext = if (gz) ".nii.gz" else ".nii")
        aw_write_nifti(f, x, type, endian = endian, gz = gz)
        what <- paste(type, endian, if (gz) "gz" else "nii")
        sv <- tryCatch(read_vec(f, mask = m), error = function(e) e)
        expect_false(inherits(sv, "error"), info = paste(what, if (inherits(sv, "error")) conditionMessage(sv)))
        if (inherits(sv, "error")) next
        # SparseNeuroVec stores time x voxels
        expect_equal(t(sv@data), truth, info = what, ignore_attr = TRUE)
        dense <- as.matrix(read_vec(f))[which(m), , drop = FALSE]
        expect_identical(unname(t(sv@data)), unname(dense), info = what)
      }
    }
  }
})

test_that("PERF-2: masked reads with selected, unsorted and repeated volumes equal dense read + subset", {
  dims <- c(6, 5, 4, 7)
  set.seed(11)
  m <- array(runif(prod(dims[1:3])) < 0.3, dims[1:3])
  x <- array(round(runif(prod(dims), -3000, 3000)), dims)
  cases <- list(
    list(type = "FLOAT", slope = 0, inter = 0),
    list(type = "SHORT", slope = 0.5, inter = 100)
  )
  for (cs in cases) {
    for (gz in c(FALSE, TRUE)) {
      f <- tempfile(fileext = if (gz) ".nii.gz" else ".nii")
      aw_write_nifti(f, x, cs$type, gz = gz, slope = cs$slope, inter = cs$inter)
      for (ind in list(NULL, 2:4, c(5L, 1L, 5L), 7L)) {
        got <- read_vec(f, mask = m, indices = ind)
        dense <- read_vec(f, indices = ind)
        ref <- as.sparse(dense, LogicalNeuroVol(m, drop_dim(space(dense))))
        what <- paste(cs$type, gz, paste(ind, collapse = ","))
        expect_identical(dim(got), dim(ref), info = what)
        expect_identical(got@data, ref@data, info = what)
        expect_identical(volume_labels(got), volume_labels(ref), info = what)
      }
    }
  }
})

test_that("IO-4: read_hyper_vec() returns the stored values for wide integer types", {
  dims <- c(3, 4, 2, 2, 3)
  for (type in c("UINT", "LONG", "INT", "USHORT")) {
    x <- aw_fill(type, dims)
    for (gz in c(FALSE, TRUE)) {
      f <- tempfile(fileext = if (gz) ".nii.gz" else ".nii")
      aw_write_nifti(f, x, type, gz = gz)
      hv <- tryCatch(read_hyper_vec(f), error = function(e) e)
      what <- paste(type, gz)
      expect_false(inherits(hv, "error"), info = paste(what, if (inherits(hv, "error")) conditionMessage(hv)))
      if (inherits(hv, "error")) next
      # hv@data is features x trials x voxels
      for (fe in seq_len(dims[5])) {
        for (tr in seq_len(dims[4])) {
          expect_equal(hv@data[fe, tr, ], as.numeric(x[, , , tr, fe]), info = what)
        }
      }
    }
  }
})

test_that("IO-4: read_hyper_vec() rejects a mask whose dimensions are permuted", {
  dims <- c(3, 4, 2, 2, 2)
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, array(1, dims), "FLOAT")
  expect_error(read_hyper_vec(f, mask = array(TRUE, c(4, 3, 2))), "dim")
})
