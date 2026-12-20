# Regression tests for the 2026-12-20 audit: coordinates returned by coords().
# References are base R (arrayInd / which(arr.ind = TRUE)) and the affine
# applied by hand, never the package's own conversion helpers.

# Voxel centres in world space, straight from the affine: voxel (1,1,1) sits
# at the affine's translation column.
audit_world <- function(grid, affine) {
  out <- t(affine %*% rbind(t(grid - 1), 1))[, 1:3, drop = FALSE]
  unname(out)
}

test_that("coords(<IndexLookupVol>, i) returns the grid position of voxel i", {
  d <- c(10L, 10L, 10L)
  sp <- NeuroSpace(d, c(1, 1, 1))
  vox <- c(200L, 345L, 999L)
  ilv <- IndexLookupVol(sp, vox)

  expect_equal(unname(coords(ilv, 200)), unname(arrayInd(200L, d)))
  expect_equal(unname(coords(ilv, vox)), unname(arrayInd(vox, d)))
  # order of the request is kept
  expect_equal(unname(coords(ilv, rev(vox))), unname(arrayInd(rev(vox), d)))
  # voxels that are not in the map are left out
  expect_equal(unname(coords(ilv, c(1L, 345L, 2L))), unname(arrayInd(345L, d)))
  expect_true(all(is.na(coords(ilv, c(1L, 2L)))))
})

test_that("coords(<SparseNeuroVec>) returns the mask voxels, not voxels 1..K", {
  d <- c(10L, 10L, 10L)
  mask_arr <- array(FALSE, d)
  mask_arr[4:6, 4:6, 4:6] <- TRUE
  mask_arr[10, 10, 2] <- TRUE
  k <- sum(mask_arr)
  sv <- SparseNeuroVec(
    matrix(seq_len(3 * k), 3, k),
    NeuroSpace(c(d, 3L), c(1, 1, 1)),
    mask = mask_arr
  )
  truth <- unname(which(mask_arr, arr.ind = TRUE))

  expect_equal(unname(coords(sv)), truth)
  # every returned coordinate lies inside the mask
  expect_true(all(mask_arr[coords(sv)]))
  # with an explicit voxel index
  v <- which(mask_arr)[c(5, 2)]
  expect_equal(unname(coords(sv, v)), unname(arrayInd(v, d)))
})

test_that("coords(<BigNeuroVec>) returns the mask voxels", {
  skip_if_not_installed("bigstatsr")
  d <- c(6L, 5L, 4L)
  mask_arr <- array(FALSE, d)
  mask_arr[2:4, 3:5, 2:3] <- TRUE
  k <- sum(mask_arr)
  bv <- BigNeuroVec(
    matrix(as.numeric(seq_len(4 * k)), 4, k),
    NeuroSpace(c(d, 4L), c(1, 1, 1)),
    mask = mask_arr
  )
  expect_equal(unname(coords(bv)), unname(which(mask_arr, arr.ind = TRUE)))
})

test_that("coords(<ROIVec>, real = TRUE) gives voxel centres", {
  aff <- diag(c(2, 2, 2, 1))
  aff[1:3, 4] <- c(10, 20, 30)
  sp3 <- NeuroSpace(c(8L, 8L, 8L), trans = aff)
  sp4 <- NeuroSpace(c(8L, 8L, 8L, 3L), trans = aff)
  grid <- rbind(c(1, 1, 1), c(3, 2, 1), c(8, 8, 8))
  want <- audit_world(grid, aff)

  rvec <- ROIVec(sp4, grid, matrix(rnorm(9), 3, 3))
  expect_equal(unname(coords(rvec, real = TRUE)), want)

  # same answer as the ROIVol holding the same voxels
  rvol <- ROIVol(sp3, grid, data = c(1, 2, 3))
  expect_equal(
    unname(coords(rvec, real = TRUE)),
    unname(coords(rvol, real = TRUE))
  )

  # the class series_roi() returns
  vec <- NeuroVec(array(rnorm(8^3 * 3), c(8, 8, 8, 3)), sp4)
  roi <- series_roi(vec, grid)
  expect_equal(unname(coords(roi, real = TRUE)), want)

  # grid coordinates are returned untouched
  expect_equal(unname(coords(rvec)), grid)
})

test_that("coords(<ROIVec>, real = TRUE) follows a flipped, oblique affine", {
  th <- pi / 9
  aff <- diag(4)
  aff[1:3, 1:3] <- rbind(
    c(-cos(th), -sin(th), 0),
    c(-sin(th), cos(th), 0),
    c(0, 0, 1)
  ) %*% diag(c(2, 2, 3))
  aff[1:3, 4] <- c(90, -126, -72)
  sp4 <- NeuroSpace(c(6L, 5L, 4L, 2L), trans = aff)
  grid <- rbind(c(1, 1, 1), c(6, 5, 4), c(2, 4, 3))
  rvec <- ROIVec(sp4, grid, matrix(0, 2, 3))
  expect_equal(
    unname(coords(rvec, real = TRUE)),
    audit_world(grid, aff),
    tolerance = 1e-6
  )
})

test_that("coords(<ROICoords>, real = TRUE) works on a bare ROICoords", {
  aff <- diag(c(2, 3, 4, 1))
  aff[1:3, 4] <- c(-5, 6, 7)
  sp3 <- NeuroSpace(c(8L, 8L, 8L), trans = aff)
  grid <- rbind(c(1, 1, 1), c(3, 2, 1))
  rc <- ROICoords(grid)
  # a bare ROICoords carries no image geometry, so world coordinates need one
  expect_error(coords(rc, real = TRUE), "space")
  expect_equal(unname(coords(rc)), grid)
})
