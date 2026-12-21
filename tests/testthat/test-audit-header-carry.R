# Regression tests for header fields carried through derived objects (audit
# 2026-12-20: IO-8). The source file is written by the independent writer in
# helper-audit-nifti-writer.R; the output is checked with RNifti.

library(neuroim2)

aw_source_file <- function(dims = c(4, 3, 2, 5)) {
  f <- tempfile(fileext = ".nii")
  x <- array(as.numeric(seq_len(prod(dims))), dims)
  aw_write_nifti(f, x, "SHORT", pixdim = c(1, 2, 2, 3, 1.5, 0, 0, 0),
                 xyzt = 10, sform_code = 4, descrip = "audit carry")
  f
}

expect_carried <- function(out, what) {
  h <- RNifti::niftiHeader(out)
  expect_equal(h$pixdim[5], 1.5, tolerance = 1e-6, info = what)
  expect_equal(as.integer(h$xyzt_units), 10L, info = what)
  expect_equal(as.integer(h$sform_code), 4L, info = what)
  expect_equal(h$descrip, "audit carry", info = what)
}

test_that("IO-8: a masked read keeps the source header on write", {
  f <- aw_source_file()
  m <- array(TRUE, c(4, 3, 2))
  m[1, 1, 1] <- FALSE
  sv <- read_vec(f, mask = m)
  out <- tempfile(fileext = ".nii")
  write_vec(sv, out)
  expect_carried(out, "read_vec(mask=)")
})

test_that("IO-8: sub_vector() and [[ keep the source header on write", {
  f <- aw_source_file()
  v <- read_vec(f)
  out <- tempfile(fileext = ".nii")
  write_vec(sub_vector(v, 2:3), out)
  expect_carried(out, "sub_vector(dense)")
  expect_equal(as.numeric(as.matrix(read_vec(out))),
               as.numeric(as.matrix(v)[, 2:3]))

  out1 <- tempfile(fileext = ".nii")
  write_vol(v[[2]], out1)
  h <- RNifti::niftiHeader(out1)
  expect_equal(as.integer(h$sform_code), 4L)
  expect_equal(h$descrip, "audit carry")

  sv <- read_vec(f, mask = array(TRUE, c(4, 3, 2)))
  out2 <- tempfile(fileext = ".nii")
  write_vec(sub_vector(sv, 2:3), out2)
  expect_carried(out2, "sub_vector(sparse)")
})

test_that("IO-8: mapped and file-backed reads carry the header to their dense extracts", {
  f <- aw_source_file()
  fb <- read_vec(f, mode = "filebacked")
  out <- tempfile(fileext = ".nii")
  write_vec(sub_vector(fb, 1:2), out)
  expect_carried(out, "sub_vector(filebacked)")

  skip_if_not_installed("mmap")
  mv <- suppressMessages(read_vec(f, mode = "mmap"))
  expect_equal(mv@header$pixdim[5], 1.5, tolerance = 1e-6)
  out2 <- tempfile(fileext = ".nii")
  write_vec(sub_vector(mv, 1:2), out2)
  expect_carried(out2, "sub_vector(mmap)")
})
