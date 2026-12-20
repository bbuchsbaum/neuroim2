# Regression tests for the 2026-12-20 audit (IO-3): writing an image read from
# an integer file must not turn NA into 0 (or into the scaling intercept).
# Source files are written by RNifti; values read back are compared with the
# values that went in, and the on-disk datatype is read with RNifti.

audit_int16_file <- function(stored, slope = 1, inter = 0) {
  f <- withr::local_tempfile(fileext = ".nii", .local_envir = parent.frame())
  img <- RNifti::asNifti(stored, datatype = "int16")
  if (slope != 1 || inter != 0) {
    img$scl_slope <- slope
    img$scl_inter <- inter
  }
  RNifti::writeNifti(img, f, datatype = "int16")
  f
}

audit_disk_type <- function(f) RNifti::niftiHeader(f)$datatype

test_that("default write_vol() keeps NA from an int16 source (unscaled and scaled)", {
  skip_if_not_installed("RNifti")
  d <- c(6L, 5L, 4L)
  set.seed(23)
  stored <- array(as.integer(round(runif(prod(d), 100, 900))), d)
  for (sc in list(c(1, 0), c(0.5, 1000))) {
    info <- paste("slope", sc[1], "inter", sc[2])
    f <- audit_int16_file(stored, sc[1], sc[2])
    v <- read_vol(f)
    want <- stored * sc[1] + sc[2]
    expect_equal(as.numeric(v@.Data), as.numeric(want), info = info)
    na_at <- want < stats::median(want)
    v[na_at] <- NA
    g <- withr::local_tempfile(fileext = ".nii")
    write_vol(v, g)
    back <- as.numeric(read_vol(g)@.Data)
    expect_identical(is.na(back), as.vector(na_at), info = info)
    expect_equal(back[!na_at], as.numeric(want)[!na_at], info = info)
    expect_true(all(is.na(as.numeric(RNifti::readNifti(g))[na_at])), info = info)
    # a float type was chosen because int16 has no NA
    expect_true(audit_disk_type(g) %in% c(16L, 64L), info = info)
  }
})

test_that("an unmodified int16 image still round-trips as int16", {
  skip_if_not_installed("RNifti")
  d <- c(6L, 5L, 4L)
  stored <- array(as.integer(seq_len(prod(d)) * 3L), d)
  f <- audit_int16_file(stored)
  g <- withr::local_tempfile(fileext = ".nii")
  write_vol(read_vol(f), g)
  expect_identical(audit_disk_type(g), 4L)
  expect_equal(as.numeric(read_vol(g)@.Data), as.numeric(stored))
})

test_that("default write_vec() keeps NA from an int16 source", {
  skip_if_not_installed("RNifti")
  d <- c(4L, 3L, 2L, 3L)
  stored <- array(as.integer(seq_len(prod(d))), d)
  f <- audit_int16_file(stored)
  # modify the object read_vec() returned, so the writer sees an int16 source
  v2 <- read_vec(f)
  v2@.Data[1:5] <- NA
  g <- withr::local_tempfile(fileext = ".nii")
  write_vec(v2, g)
  back <- as.numeric(read_vec(g)@.Data)
  expect_identical(which(is.na(back)), 1:5)
  expect_equal(back[-(1:5)], as.numeric(stored)[-(1:5)])
})

test_that("an explicit integer data_type warns about non-finite values", {
  d <- c(3L, 3L, 2L)
  sp <- NeuroSpace(d)
  vals <- c(NaN, Inf, -Inf, NA, seq(-4, 4, length.out = prod(d) - 4L))
  vol <- NeuroVol(array(vals, d), sp)
  g <- withr::local_tempfile(fileext = ".nii")
  expect_warning(write_vol(vol, g, data_type = "SHORT"), "4 non-finite")
  back <- as.numeric(read_vol(g)@.Data)
  expect_equal(back[-(1:4)], vals[-(1:4)], tolerance = 1e-3)

  # finite data: no warning
  fin <- NeuroVol(array(seq_len(prod(d)), d), sp)
  expect_no_warning(write_vol(fin, g, data_type = "SHORT"))
  # a float type keeps the values: no warning
  expect_no_warning(write_vol(vol, g, data_type = "FLOAT"))
})

# Review of PR #72: promoting to FLOAT must not round integer labels that
# float32 cannot hold (its mantissa has 24 bits).
test_that("labels beyond 2^24 survive the promotion forced by NA (write_vol and write_vec)", {
  d <- c(2L, 2L, 3L)
  labels <- c(16777216, 16777217, 100000001)
  for (kind in c("vol", "vec")) {
    data <- array(as.numeric(seq_len(prod(d) * 2L)), c(d, 2L))
    if (kind == "vol") data <- data[, , , 1]
    data[2:4] <- labels
    obj <- if (kind == "vol") NeuroVol(data, NeuroSpace(d)) else DenseNeuroVec(data, NeuroSpace(c(d, 2L)))
    rd <- if (kind == "vol") read_vol else read_vec
    wr <- if (kind == "vol") write_vol else write_vec
    src <- withr::local_tempfile(fileext = ".nii")
    wr(obj, src, data_type = "INT")
    x <- rd(src)
    expect_identical(as.numeric(x@.Data), as.numeric(data), info = kind)
    x@.Data[1] <- NA_real_
    g <- withr::local_tempfile(fileext = ".nii")
    wr(x, g)
    back <- as.numeric(rd(g)@.Data)
    expect_true(is.na(back[1]), info = kind)
    expect_identical(back[-1], as.numeric(data)[-1], info = kind)
    expect_identical(back[2:4], labels, info = kind)
  }
})

test_that("promotion still chooses FLOAT when float32 holds every finite value", {
  skip_if_not_installed("RNifti")
  d <- c(3L, 2L, 2L)
  src <- withr::local_tempfile(fileext = ".nii")
  write_vol(NeuroVol(array(as.numeric(seq_len(prod(d))), d), NeuroSpace(d)), src, data_type = "SHORT")
  x <- read_vol(src)
  x@.Data[1] <- NA_real_
  g <- withr::local_tempfile(fileext = ".nii")
  write_vol(x, g)
  expect_identical(RNifti::niftiHeader(g)$datatype, 16L)
  # and DOUBLE when it does not
  src2 <- withr::local_tempfile(fileext = ".nii")
  big <- array(as.numeric(seq_len(prod(d))), d)
  big[2] <- 16777217
  write_vol(NeuroVol(big, NeuroSpace(d)), src2, data_type = "INT")
  y <- read_vol(src2)
  y@.Data[1] <- NA_real_
  write_vol(y, g)
  expect_identical(RNifti::niftiHeader(g)$datatype, 64L)
})
