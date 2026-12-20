# Regression tests for the 2026-12-20 audit (VEC-3): arithmetic on two
# SparseNeuroVec objects. The reference is the same operation on plain
# voxel x time matrices, restricted to the union of the two masks (outside
# both masks a sparse vector holds structural zeros).

audit_sparse_pair <- function() {
  d <- c(4L, 3L, 2L)
  nt <- 3L
  nvox <- prod(d)
  sp <- NeuroSpace(c(d, nt))
  m1 <- m2 <- rep(FALSE, nvox)
  m1[c(2, 5, 7, 9, 14)] <- TRUE
  m2[c(5, 7, 11, 14, 20)] <- TRUE
  set.seed(3)
  full1 <- matrix(0, nvox, nt)
  full2 <- matrix(0, nvox, nt)
  full1[m1, ] <- round(rnorm(sum(m1) * nt), 2)
  full2[m2, ] <- round(rnorm(sum(m2) * nt), 2)
  full1[5, 2] <- 0 # with full2[5, 2] = 0 below: 0 / 0 at one time point
  full2[5, 2] <- 0
  full1[7, 1] <- NA # one missing time point
  full2[14, 3] <- NaN
  mk <- function(full, m) {
    SparseNeuroVec(full[m, , drop = FALSE], sp, mask = array(m, d), orientation = "voxels_x_time")
  }
  list(
    x = mk(full1, m1), y = mk(full2, m2), full1 = full1, full2 = full2,
    union = m1 | m2, d = d, nt = nt
  )
}

test_that("sparse + sparse arithmetic matches the matrix result on the union mask", {
  p <- audit_sparse_pair()
  ops <- list(`+` = `+`, `-` = `-`, `*` = `*`, `/` = `/`, `^` = `^`)
  for (nm in names(ops)) {
    res <- ops[[nm]](p$x, p$y)
    want <- ops[[nm]](p$full1, p$full2)
    want[!p$union, ] <- 0
    expect_s4_class(res, "SparseNeuroVec")
    expect_equal(sort(indices(res)), which(p$union), info = nm)
    expect_equal(unname(as.matrix(res)), want, info = nm)
  }
  # the voxel with 0/0 at one time point keeps its other time points
  r <- p$x / p$y
  expect_true(is.nan(as.matrix(r)[5, 2]))
  expect_equal(as.matrix(r)[5, c(1, 3)], p$full1[5, c(1, 3)] / p$full2[5, c(1, 3)])
  # the voxel with NA at one time point keeps its other time points
  s <- p$x + p$y
  expect_true(is.na(as.matrix(s)[7, 1]))
  expect_equal(as.matrix(s)[7, 2:3], p$full1[7, 2:3] + p$full2[7, 2:3])
})

test_that("an all-zero sparse result keeps the support instead of failing", {
  p <- audit_sparse_pair()
  for (v in list(p$x, p$y)) {
    z <- v - v
    expect_s4_class(z, "SparseNeuroVec")
    expect_equal(sort(indices(z)), sort(indices(v)))
  }
  z <- p$y - p$y
  zm <- as.matrix(z)
  # NaN - NaN is NaN; everything else is 0
  want <- p$full2 - p$full2
  expect_equal(unname(zm), want)
  # a voxel that is zero at every time point no longer leaves the support,
  # so the result still concatenates with an operand
  a <- p$x - p$x
  cc <- concat(a, p$x)
  expect_equal(dim(cc)[4], 2L * p$nt)
})
