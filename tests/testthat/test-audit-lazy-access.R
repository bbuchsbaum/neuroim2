# Regression tests for request-proportional access on the lazy containers and
# for allocation on the write path (audit 2026-12-20: IO-14, PERF-3, PERF-5).

library(neuroim2)

aw_lazy_file <- function(dims = c(8, 7, 6, 40), gz = FALSE, type = "SHORT",
                         slope = 0.5, inter = 3) {
  set.seed(5)
  x <- array(round(runif(prod(dims), -1000, 1000)), dims)
  f <- tempfile(fileext = if (gz) ".nii.gz" else ".nii")
  aw_write_nifti(f, x, type, gz = gz, slope = slope, inter = inter)
  # a slope of 0 means "not scaled"
  list(f = f, x = if (slope == 0) x else x * slope + inter)
}

test_that("IO-14: series() on a FileBackedNeuroVec equals the dense read", {
  for (gz in c(FALSE, TRUE)) {
    src <- aw_lazy_file(gz = gz)
    fb <- read_vec(src$f, mode = "filebacked")
    dv <- read_vec(src$f)
    expect_equal(as.numeric(series(fb, 3, 4, 2)), src$x[3, 4, 2, ])
    idx <- c(17L, 3L, 200L, 17L, 336L)
    expect_identical(series(fb, idx), series(dv, idx))
    crd <- rbind(c(1, 1, 1), c(8, 7, 6), c(2, 5, 3))
    expect_identical(series(fb, crd), series(dv, crd))
    # arbitrary linear indices, unsorted and repeated, across volumes
    li <- c(prod(dim(fb)), 1, 5000, 1, 77)
    expect_identical(linear_access(fb, li), linear_access(dv, li))
  }
})

test_that("IO-14: a single-voxel series from a FileBackedNeuroVec does not read the whole file", {
  skip_on_cran()
  skip_if_not(capabilities("profmem"))
  src <- aw_lazy_file(dims = c(32, 32, 16, 60))
  fb <- read_vec(src$f, mode = "filebacked")
  one_volume <- 32 * 32 * 16 * 8
  prof <- tempfile()
  utils::Rprofmem(prof, threshold = one_volume)
  s <- series(fb, 10, 10, 5)
  utils::Rprofmem(NULL)
  big <- if (file.exists(prof)) readLines(prof) else character()
  expect_length(big, 0)
  expect_equal(as.numeric(s), src$x[10, 10, 5, ])
})

test_that("PERF-3: writing an int16-sourced image allocates no payload-sized temporaries", {
  skip_on_cran()
  skip_if_not(capabilities("profmem"))
  src <- aw_lazy_file(dims = c(32, 32, 16, 20), slope = 0, inter = 0)
  v <- read_vec(src$f)
  out <- tempfile(fileext = ".nii")
  write_vec(v, out) # warm-up: method dispatch, prototypes
  payload <- prod(dim(v)) * 8
  prof <- tempfile()
  utils::Rprofmem(prof, threshold = payload / 2)
  write_vec(v, out)
  utils::Rprofmem(NULL)
  big <- if (file.exists(prof)) readLines(prof) else character()
  expect_length(big, 0)
  # the file is still the source datatype and the same values
  expect_equal(as.integer(RNifti::niftiHeader(out)$datatype), 4L)
  expect_equal(as.numeric(RNifti::readNifti(out)), as.numeric(src$x))
})

test_that("PERF-3: the default and explicit integer write plans are unchanged", {
  src <- aw_lazy_file(dims = c(4, 4, 3, 5), slope = 0.5, inter = 3)
  v <- read_vec(src$f)
  out <- tempfile(fileext = ".nii")
  write_vec(v, out)
  h <- RNifti::niftiHeader(out)
  expect_equal(as.integer(h$datatype), 4L)
  expect_equal(c(h$scl_slope, h$scl_inter), c(0.5, 3))
  expect_equal(as.numeric(RNifti::readNifti(out)), as.numeric(src$x))

  # a computed value that no longer fits promotes to FLOAT
  v2 <- v
  v2@.Data[1] <- 0.1234
  out2 <- tempfile(fileext = ".nii")
  write_vec(v2, out2)
  expect_equal(as.integer(RNifti::niftiHeader(out2)$datatype), 16L)

  # an explicit integer type with non-finite input still warns
  v3 <- v
  v3@.Data[1:2] <- NA
  out3 <- tempfile(fileext = ".nii")
  expect_warning(write_vec(v3, out3, data_type = "SHORT"), "2 non-finite")
})
