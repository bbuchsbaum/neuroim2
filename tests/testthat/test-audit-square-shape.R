# Regression tests for the 2026-12-20 audit (HEALTH-9, U11, VEC-9, VEC-12):
# a voxel x time matrix must not be transposed when the number of voxels
# equals the number of time points (or when there is one time point). The
# references are plain R on the voxel x time matrix.

# 2 x 2 x 1 grid, 4 time points: 4 voxels and 4 volumes. Every value is
# distinct and no voxel is symmetric, so a transpose is visible.
audit_sq_dims <- c(2L, 2L, 1L, 4L)
audit_sq_matrix <- function() {
  matrix(c(1, 7, 2, 11,
           3, 1, 8, 2,
           10, 4, 4, 1,
           2, 9, 3, 15), 4, 4, byrow = TRUE)
}

# per-voxel centring and scaling with the dense method's zero-variance rule
audit_sq_scale <- function(M, center = TRUE, scale = TRUE) {
  if (center) M <- M - rowMeans(M)
  if (scale) {
    s <- sqrt(rowSums(M * M) / (ncol(M) - 1))
    s[s == 0] <- 1
    M <- M / s
  }
  M
}

test_that("scale_series() is not transposed when n_voxels == n_time", {
  skip_if_not_installed("mmap")
  M <- audit_sq_matrix()
  sp <- NeuroSpace(audit_sq_dims)
  dense <- DenseNeuroVec(M, sp)
  f <- withr::local_tempfile(fileext = ".nii")
  write_vec(dense, f)
  vecs <- list(
    dense = dense,
    mapped = suppressWarnings(read_vec(f, mode = "mmap")),
    filebacked = read_vec(f, mode = "filebacked")
  )
  for (nm in names(vecs)) {
    expect_equal(unname(as.matrix(vecs[[nm]])), M, info = paste(nm, "input"))
    for (cs in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE))) {
      info <- paste(nm, "center", cs[1], "scale", cs[2])
      got <- scale_series(vecs[[nm]], cs[1], cs[2])
      expect_equal(unname(as.matrix(got)), audit_sq_scale(M, cs[1], cs[2]), info = info)
    }
  }
  # a sequence of two runs: 4 voxels, 2 + 2 volumes, scaled over all 4
  sq <- NeuroVecSeq(
    DenseNeuroVec(M[, 1:2], NeuroSpace(c(2L, 2L, 1L, 2L))),
    DenseNeuroVec(M[, 3:4], NeuroSpace(c(2L, 2L, 1L, 2L)))
  )
  expect_equal(unname(as.matrix(scale_series(sq, TRUE, TRUE))), audit_sq_scale(M))
})

test_that("scale_series() fallback gives 0, not NaN, for a constant voxel", {
  skip_if_not_installed("mmap")
  M <- audit_sq_matrix()
  M[3, ] <- 5
  f <- withr::local_tempfile(fileext = ".nii")
  write_vec(DenseNeuroVec(M, NeuroSpace(audit_sq_dims)), f)
  x <- suppressWarnings(read_vec(f, mode = "mmap"))
  got <- unname(as.matrix(scale_series(x, TRUE, TRUE)))
  expect_equal(got, audit_sq_scale(M))
  expect_equal(got[3, ], rep(0, 4))
})

test_that("split_scale(<DenseNeuroVec>) is not transposed when n_voxels == n_time", {
  M <- audit_sq_matrix()
  x <- DenseNeuroVec(M, NeuroSpace(audit_sq_dims))
  f <- factor(c("a", "a", "b", "b"))
  # reference: scale each voxel's series within each block of time points
  want <- M
  for (lev in levels(f)) {
    cols <- which(f == lev)
    want[, cols] <- audit_sq_scale(M[, cols, drop = FALSE])
  }
  expect_equal(unname(as.matrix(split_scale(x, f))), want)
  expect_equal(unname(as.matrix(split_scale(x, f, TRUE, TRUE))), want)
})

test_that("read_vec(mode = 'bigvec') is not transposed when mask voxels == time points", {
  skip_if_not_installed("bigstatsr")
  d <- c(3L, 3L, 1L)
  nt <- 5L
  mask <- array(FALSE, d)
  mask[c(1, 2, 5, 6, 9)] <- TRUE
  # value = 100 * time + voxel
  full <- outer(seq_len(prod(d)), 100 * seq_len(nt), "+")
  f <- withr::local_tempfile(fileext = ".nii")
  write_vec(DenseNeuroVec(full, NeuroSpace(c(d, nt))), f)
  big <- suppressMessages(read_vec(f, mask = mask, mode = "bigvec"))
  for (v in which(mask)) {
    expect_equal(as.numeric(series(big, v)), full[v, ], info = paste("voxel", v))
  }
  want <- full
  want[!mask, ] <- 0
  expect_equal(unname(as.matrix(big)), want)
})

test_that("BigNeuroVec() takes an orientation for a square matrix", {
  skip_if_not_installed("bigstatsr")
  d <- c(3L, 3L, 1L)
  mask <- array(FALSE, d)
  mask[c(1, 2, 5, 6, 9)] <- TRUE
  vox_by_time <- outer(1:5, 100 * (1:5), "+")
  sp <- NeuroSpace(c(d, 5L))
  a <- BigNeuroVec(t(vox_by_time), sp, mask, orientation = "time_x_voxels")
  b <- BigNeuroVec(vox_by_time, sp, mask, orientation = "voxels_x_time")
  expect_equal(as.numeric(series(a, 5L)), vox_by_time[3, ])
  expect_equal(as.matrix(a), as.matrix(b))
})

test_that("as.matrix(<FileBackedNeuroVec>) is voxels x time for one volume", {
  d <- c(4L, 3L, 2L)
  vals <- seq_len(prod(d)) * 1.5
  f <- withr::local_tempfile(fileext = ".nii")
  write_vec(DenseNeuroVec(array(vals, c(d, 1L)), NeuroSpace(c(d, 1L))), f)
  x <- read_vec(f, mode = "filebacked")
  m <- as.matrix(x)
  expect_equal(dim(m), c(prod(d), 1L))
  expect_equal(as.numeric(m), vals)
  # and for several volumes
  arr <- array(seq_len(prod(d) * 3) / 4, c(d, 3L))
  write_vec(DenseNeuroVec(arr, NeuroSpace(c(d, 3L))), f)
  x <- read_vec(f, mode = "filebacked")
  expect_equal(unname(as.matrix(x)), matrix(arr, prod(d), 3))
  # what used to fail downstream of the 1 x n shape
  g <- withr::local_tempfile(fileext = ".nii")
  write_vec(DenseNeuroVec(array(vals, c(d, 1L)), NeuroSpace(c(d, 1L))), g)
  one <- read_vec(g, mode = "filebacked")
  expect_equal(dim(concat(one, one)), c(d, 2L))
})

# Review of PR #72: with one volume there is no variance; the dense method
# divided by n - 1 = 0 and gave NaN where the sparse method gives 0.
test_that("scale_series() on a single volume gives 0, the same for dense and sparse", {
  d <- c(2L, 2L, 3L)
  one <- array(as.numeric(seq_len(prod(d))) * 1.5, c(d, 1L))
  dense <- DenseNeuroVec(one, NeuroSpace(c(d, 1L)))
  sparse <- SparseNeuroVec(one, NeuroSpace(c(d, 1L)), array(TRUE, d))
  want_centered <- matrix(0, prod(d), 1)
  expect_equal(unname(as.matrix(scale_series(dense, TRUE, TRUE))), want_centered)
  expect_equal(unname(as.matrix(scale_series(sparse, TRUE, TRUE))), want_centered)
  # scaling without centring leaves the values (sd of one value taken as 1)
  expect_equal(unname(as.matrix(scale_series(dense, FALSE, TRUE))), matrix(as.numeric(one), ncol = 1))
  expect_equal(unname(as.matrix(scale_series(dense, FALSE, TRUE))),
               unname(as.matrix(scale_series(sparse, FALSE, TRUE))))
})
