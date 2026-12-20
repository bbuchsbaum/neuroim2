# Regression tests for the 2026-12-20 audit (VOL-4, HEALTH-5, U10):
# as(<DenseNeuroVol>, "LogicalNeuroVol") must convert the values, by the same
# rule (value > 0) as the LogicalNeuroVol() constructor, as.mask() and the
# sparse coercion. The reference is plain R comparison on the array.

test_that("as(<DenseNeuroVol>, 'LogicalNeuroVol') holds logicals, value > 0", {
  sp <- NeuroSpace(c(2L, 2L, 2L))
  vals <- c(-2, -0.4, 0, 0.4, 1, 3, NA, NaN)
  v <- DenseNeuroVol(array(vals, c(2, 2, 2)), sp)
  m <- as(v, "LogicalNeuroVol")
  expect_s4_class(m, "LogicalNeuroVol")
  expect_identical(typeof(m@.Data), "logical")
  expect_identical(as.vector(m@.Data), vals > 0)
  expect_equal(trans(space(m)), trans(sp))
  # the same answer as the constructor
  expect_identical(m@.Data, LogicalNeuroVol(array(vals, c(2, 2, 2)), sp)@.Data)
})

test_that("dense and sparse volumes coerce to the same mask", {
  d <- c(4L, 3L, 2L)
  sp <- NeuroSpace(d)
  vals <- c(0, 2, -1, 0.5, 0, 255, 1, 0, 0, 1, 3, 0, -7, 0, 0.25, rep(0, prod(d) - 15))
  dv <- DenseNeuroVol(array(vals, d), sp)
  nz <- which(vals != 0)
  sv <- SparseNeuroVol(vals[nz], sp, indices = nz)
  md <- as(dv, "LogicalNeuroVol")
  ms <- as(sv, "LogicalNeuroVol")
  expect_identical(as.vector(md@.Data), vals > 0)
  expect_identical(md@.Data, ms@.Data)
  expect_equal(sum(md), sum(as.mask(dv)))
  expect_identical(which(md), which(vals > 0))
  # indexing an image by the mask selects the voxels, not their values
  img <- DenseNeuroVol(array(seq_len(prod(d)), d), sp)
  expect_equal(as.numeric(img[md]), which(vals > 0))
})

test_that("ClusteredNeuroVol() accepts a numeric mask (0/255, as read from a file)", {
  d <- c(4L, 4L, 2L)
  sp <- NeuroSpace(d)
  marr <- array(0, d)
  marr[2:3, 2:4, ] <- 255
  f <- withr::local_tempfile(fileext = ".nii")
  write_vol(DenseNeuroVol(marr, sp), f)
  mvol <- read_vol(f)
  n <- sum(marr > 0)
  ids <- rep_len(1:3, n)
  cv <- ClusteredNeuroVol(mvol, ids)
  expect_identical(typeof(cv@mask@.Data), "logical")
  expect_equal(sum(cv@mask), n)
  sub <- sub_clusters(cv, 1:2)
  expect_s4_class(sub, "ClusteredNeuroVol")
  expect_equal(sum(sub@mask), sum(ids %in% 1:2))
  expect_s4_class(sub_clusters(cv, "Clus_1"), "ClusteredNeuroVol")
})
