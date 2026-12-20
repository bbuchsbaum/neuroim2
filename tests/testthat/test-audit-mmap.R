# Regression tests for the memory-mapped read path (audit 2026-12-20:
# IO-1, IO-2, IO-7, VEC-2, VEC-16, PERF-5). Every reference value comes from
# RNifti or from the stored values the independent writer in
# helper-audit-nifti-writer.R put in the file.

library(neuroim2)

aw_values <- function(dims = c(5, 4, 3, 6), lo = -2000, hi = 2000) {
  set.seed(42)
  array(round(runif(prod(dims), lo, hi)), dims)
}

rnifti_values <- function(f) {
  as.numeric(RNifti::readNifti(f, internal = FALSE))
}

# A mapped read must give the file's values or refuse with a message naming
# the reason; it must never return other numbers.
expect_mapped_or_refused <- function(expr, truth, reason) {
  res <- tryCatch(expr, error = function(e) e)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), reason)
  } else {
    expect_equal(as.numeric(as.matrix(res)), as.numeric(truth))
  }
}

test_that("IO-2/VEC-2: non-native byte order is refused or decoded, never garbage", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  for (type in c("SHORT", "FLOAT")) {
    f <- tempfile(fileext = ".nii")
    aw_write_nifti(f, x, type, endian = "big")
    truth <- rnifti_values(f)
    expect_equal(truth, as.numeric(x))
    expect_mapped_or_refused(MappedNeuroVec(f), truth, "byte order")
    expect_mapped_or_refused(suppressMessages(read_vec(f, mode = "mmap")),
                             truth, "byte order")
  }
})

test_that("IO-2/VEC-2: MappedNeuroVec() on a .nii.gz is refused, read_vec(mode = 'mmap') decodes it", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  f <- tempfile(fileext = ".nii.gz")
  aw_write_nifti(f, x, "FLOAT", gz = TRUE)
  truth <- rnifti_values(f)
  expect_mapped_or_refused(MappedNeuroVec(f), truth, "compress|gzip")
  mv <- suppressWarnings(suppressMessages(read_vec(f, mode = "mmap")))
  expect_equal(as.numeric(as.matrix(mv)), truth)
})

test_that("IO-2/VEC-2: a vox_offset that is not a multiple of the element size", {
  skip_if_not_installed("mmap")
  x <- aw_values() + 0.25
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "DOUBLE", vox_offset = 356)
  truth <- rnifti_values(f)
  expect_equal(truth, as.numeric(x))
  expect_mapped_or_refused(MappedNeuroVec(f), truth, "offset|align")
  # the masked read used the same mapping arithmetic
  m <- array(TRUE, dim(x)[1:3])
  sv <- read_vec(f, mask = m)
  expect_equal(as.numeric(as.matrix(sv)), truth)

  # 356 + 8 * 2004 = 16388 bytes: the last element straddles a 4 kB/16 kB
  # page boundary, which a mapping sized from the unrounded offset misses
  y <- array(as.numeric(seq_len(2004)) + 0.5, c(4, 3, 167))
  g <- tempfile(fileext = ".nii")
  aw_write_nifti(g, y, "DOUBLE", vox_offset = 356)
  expect_mapped_or_refused(MappedNeuroVec(g), as.numeric(y), "offset|align")
})

test_that("IO-2: USHORT data maps correctly or is refused clearly", {
  skip_if_not_installed("mmap")
  x <- aw_values(lo = 0, hi = 65535)
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "USHORT")
  expect_mapped_or_refused(MappedNeuroVec(f), as.numeric(x), "not available")
})

test_that("IO-2: scaled int16 maps to the decoded values", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "SHORT", slope = 0.5, inter = 10)
  mv <- MappedNeuroVec(f)
  expect_equal(as.numeric(as.matrix(mv)), as.numeric(x) * 0.5 + 10)
  expect_equal(as.numeric(series(mv, 2, 3, 1)), x[2, 3, 1, ] * 0.5 + 10)
})

test_that("IO-1: a masked read sees a file rewritten in place with more volumes", {
  sp3 <- NeuroSpace(c(8, 8, 4, 3))
  sp6 <- NeuroSpace(c(8, 8, 4, 6))
  f <- tempfile(fileext = ".nii")
  m <- array(TRUE, c(8, 8, 4))
  write_vec(DenseNeuroVec(array(1, dim(sp3)), sp3), f, data_type = "FLOAT")
  expect_true(all(as.matrix(read_vec(f, mask = m)) == 1))
  write_vec(DenseNeuroVec(array(3, dim(sp6)), sp6), f, data_type = "FLOAT")
  v <- read_vec(f, mask = m)
  expect_equal(dim(v), c(8, 8, 4, 6))
  expect_true(all(as.matrix(v) == 3))
})

test_that("IO-1: a masked read and the mmap helpers see a replaced file", {
  skip_if_not_installed("mmap")
  sp <- NeuroSpace(c(8, 8, 4, 3))
  f <- tempfile(fileext = ".nii")
  g <- tempfile(fileext = ".nii")
  m <- array(TRUE, c(8, 8, 4))
  write_vec(DenseNeuroVec(array(1, dim(sp)), sp), f, data_type = "FLOAT")
  expect_true(all(as.matrix(read_vec(f, mask = m)) == 1))
  meta <- FileBackedNeuroVec(f)@meta
  expect_true(all(neuroim2:::read_mapped_series(meta, 1:3) == 1))

  write_vec(DenseNeuroVec(array(2, dim(sp)), sp), g, data_type = "FLOAT")
  expect_true(file.copy(g, f, overwrite = TRUE))
  expect_true(all(as.matrix(read_vec(f, mask = m)) == 2))
  expect_true(all(neuroim2:::read_mapped_series(meta, 1:3) == 2))
  expect_true(all(neuroim2:::read_mapped_data(meta, 1:10) == 2))
})

test_that("IO-1: masked reads of many files do not hold file descriptors", {
  skip_if_not_installed("mmap")
  skip_on_os("windows")
  skip_if(is.na(aw_open_fds()))
  sp <- NeuroSpace(c(4, 4, 2, 2))
  m <- array(TRUE, c(4, 4, 2))
  files <- vapply(seq_len(40), function(k) {
    f <- tempfile(fileext = ".nii")
    write_vec(DenseNeuroVec(array(k, dim(sp)), sp), f, data_type = "FLOAT")
    f
  }, character(1))
  before <- aw_open_fds()
  for (k in seq_along(files)) {
    expect_true(all(as.matrix(read_vec(files[k], mask = m)) == k))
    meta <- FileBackedNeuroVec(files[k])@meta
    neuroim2:::read_mapped_series(meta, 1:2)
  }
  invisible(gc())
  expect_lte(aw_open_fds() - before, 2)
})

test_that("IO-7: read_vec(<.nii.gz>, mode = 'mmap') works for repeated base names", {
  skip_if_not_installed("mmap")
  sp <- NeuroSpace(c(4, 4, 2, 3))
  d1 <- tempfile("sub01")
  d2 <- tempfile("sub02")
  dir.create(d1)
  dir.create(d2)
  f1 <- file.path(d1, "bold.nii.gz")
  f2 <- file.path(d2, "bold.nii.gz")
  write_vec(DenseNeuroVec(array(1, dim(sp)), sp), f1, data_type = "FLOAT")
  write_vec(DenseNeuroVec(array(2, dim(sp)), sp), f2, data_type = "FLOAT")
  rd <- function(f) suppressWarnings(suppressMessages(read_vec(f, mode = "mmap")))
  expect_true(all(as.matrix(rd(f1)) == 1))
  expect_true(all(as.matrix(rd(f1)) == 1))
  expect_true(all(as.matrix(rd(f2)) == 2))
})

test_that("VEC-16: a 3-D file memory-maps as a one-volume 4-D vector", {
  skip_if_not_installed("mmap")
  vol <- array(as.numeric(1:24), c(3, 4, 2))
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, vol, "FLOAT")
  mv <- suppressMessages(read_vec(f, mode = "mmap"))
  expect_equal(dim(mv), c(3, 4, 2, 1))
  expect_equal(dim(read_vec(f)), dim(mv))
  expect_equal(as.numeric(mv[[1]]), as.numeric(vol))
  expect_equal(as.numeric(series(mv, 2L)), 2)
})

test_that("VEC-16: mapped values have the storage mode of the normal read", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "SHORT")
  mv <- MappedNeuroVec(f)
  expect_type(mv[1, 1, 1, 1], "double")
  expect_type(linear_access(mv, 1:5), "double")
})

test_that("VEC-16: a MappedNeuroVec survives saveRDS()/readRDS()", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "FLOAT")
  mv <- MappedNeuroVec(f)
  rds <- tempfile(fileext = ".rds")
  saveRDS(mv, rds)
  back <- readRDS(rds)
  res <- tryCatch(as.numeric(as.matrix(back)), error = function(e) e)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), basename(f), fixed = TRUE)
  } else {
    expect_equal(res, as.numeric(x))
  }
})

test_that("VEC-16: read_vec() does not silently ignore mask or indices", {
  x <- aw_values()
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "FLOAT")
  m <- array(FALSE, dim(x)[1:3])
  m[1:2, 1:2, 1] <- TRUE

  honoured_or_error <- function(expr, check) {
    res <- tryCatch(suppressMessages(expr), error = function(e) e)
    if (inherits(res, "error")) {
      expect_true(nzchar(conditionMessage(res)))
    } else {
      check(res)
    }
  }
  honoured_or_error(read_vec(f, mode = "mmap", mask = m),
                    function(v) expect_equal(sum(mask(v)), sum(m)))
  honoured_or_error(read_vec(f, mode = "filebacked", mask = m),
                    function(v) expect_equal(sum(mask(v)), sum(m)))
  honoured_or_error(read_vec(f, mode = "filebacked", indices = 2:3),
                    function(v) expect_equal(dim(v)[4], 2))
})

test_that("VEC-16: a mask whose dimensions are permuted is rejected", {
  x <- aw_values(dims = c(5, 6, 4, 2))
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "FLOAT")
  expect_error(read_vec(f, mask = array(TRUE, c(6, 5, 4))), "dim")
  sp <- NeuroSpace(c(6, 5, 4))
  expect_error(read_vec(f, mask = LogicalNeuroVol(array(TRUE, c(6, 5, 4)), sp)), "dim")
  # the right shape, and a plain vector of the right length, still work
  expect_s4_class(read_vec(f, mask = array(TRUE, c(5, 6, 4))), "SparseNeuroVec")
  expect_s4_class(read_vec(f, mask = rep(TRUE, 120)), "SparseNeuroVec")
})

test_that("PERF-5: as.matrix() of a MappedNeuroVec equals the dense read", {
  skip_if_not_installed("mmap")
  x <- aw_values()
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "SHORT", slope = 2, inter = -1)
  ref <- as.matrix(read_vec(f))
  expect_identical(as.matrix(MappedNeuroVec(f)), ref)
})

test_that("review: mapped INT data keeps INT_MIN (an int32 map has no NA)", {
  skip_if_not_installed("mmap")
  x <- array(c(-2^31, 2^31 - 1, 0, -1, 5, -2^31), c(3, 2, 1, 2))
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, x, "INT")
  ref <- as.matrix(read_vec(f))
  expect_equal(as.numeric(ref), as.numeric(x))
  mv <- suppressMessages(read_vec(f, mode = "mmap"))
  expect_identical(as.matrix(mv), ref)
  expect_identical(linear_access(mv, 1:6), as.numeric(x)[1:6])
  meta <- FileBackedNeuroVec(f)@meta
  expect_identical(neuroim2:::read_mapped_data(meta, c(1, 4, 6)), c(-2^31, -1, -2^31))
})

test_that("review: the inflated copy behind read_vec(<.nii.gz>, mode = 'mmap') is removed with the object", {
  skip_if_not_installed("mmap")
  sp <- NeuroSpace(c(4, 4, 2, 3))
  f <- tempfile(fileext = ".nii.gz")
  write_vec(DenseNeuroVec(array(1, dim(sp)), sp), f, data_type = "FLOAT")
  mv <- suppressWarnings(suppressMessages(read_vec(f, mode = "mmap")))
  inflated <- names(get("filedesc", envir = mv@filemap))
  expect_true(file.exists(inflated))
  expect_true(all(as.matrix(mv) == 1))
  rm(mv)
  invisible(gc())
  invisible(gc())
  expect_false(file.exists(inflated))
})

test_that("review: compiled gathers reject bad offsets and fractional positions", {
  f <- tempfile(fileext = ".nii")
  aw_write_nifti(f, array(1, c(2, 2, 2, 2)), "FLOAT")
  rd_el <- neuroim2:::nifti_read_elements_cpp
  rd_mk <- neuroim2:::nifti_read_volumes_masked_cpp
  expect_error(rd_el(f, -1, c(0, 1), 16L, FALSE, FALSE), "offset")
  expect_error(rd_el(f, NaN, c(0, 1), 16L, FALSE, FALSE), "offset")
  expect_error(rd_el(f, 352, c(0, 1.5), 16L, FALSE, FALSE), "whole")
  expect_error(rd_mk(f, -1, 8, c(1, 2), 1:2, 16L, FALSE, FALSE), "offset")
  expect_error(rd_mk(f, Inf, 8, c(1, 2), 1:2, 16L, FALSE, FALSE), "offset")
  expect_error(rd_mk(f, 352, 8, c(1, 1.5), 1:2, 16L, FALSE, FALSE), "whole")
  expect_equal(rd_el(f, 352, c(0, 15), 16L, FALSE, FALSE), c(1, 1))
})
