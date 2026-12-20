# Regression tests for the 2026-12-20 audit: patch_set().
# References are blocks of the plain array.

test_that("patch_set() patches are centred on their voxel", {
  d <- c(7L, 7L, 7L)
  arr <- array(as.numeric(seq_len(prod(d))), d)
  sp <- NeuroSpace(d)
  vol <- NeuroVol(arr, sp)
  mask_arr <- array(FALSE, d)
  mask_arr[4, 4, 4] <- TRUE # linear index 172, so the first patch
  mask_arr[2, 3, 5] <- TRUE # linear index 212, the second
  mask <- LogicalNeuroVol(mask_arr, sp)

  ps <- patch_set(vol, c(3, 3, 3), mask)
  expect_length(ps, 2)
  p1 <- ps[[1]]
  expect_equal(as.numeric(p1), as.vector(arr[3:5, 3:5, 3:5]))
  expect_true(arr[4, 4, 4] %in% as.numeric(p1))
  # the volume holds its own linear indices, so "idx" must equal the values
  expect_equal(as.numeric(attr(p1, "idx")), as.vector(arr[3:5, 3:5, 3:5]))
  expect_equal(as.numeric(ps[[2]]), as.vector(arr[1:3, 2:4, 4:6]))

  # other sizes
  expect_equal(
    as.numeric(patch_set(vol, c(5, 5, 5), mask)[[1]]),
    as.vector(arr[2:6, 2:6, 2:6])
  )
  expect_equal(
    as.numeric(patch_set(vol, c(3, 1, 5), mask)[[1]]),
    as.vector(arr[3:5, 4, 2:6])
  )
})

test_that("patch_set() with dims 1x1x1 returns the voxel itself", {
  d <- c(5L, 5L, 5L)
  arr <- array(as.numeric(seq_len(prod(d))), d)
  sp <- NeuroSpace(d)
  vol <- NeuroVol(arr, sp)
  mask_arr <- array(FALSE, d)
  mask_arr[3, 3, 3] <- TRUE
  ps <- patch_set(vol, c(1, 1, 1), LogicalNeuroVol(mask_arr, sp))
  expect_equal(as.numeric(ps[[1]]), arr[3, 3, 3])
})

test_that("patch_set() clamps a patch at the edge of the volume", {
  d <- c(5L, 5L, 5L)
  arr <- array(as.numeric(seq_len(prod(d))), d)
  sp <- NeuroSpace(d)
  vol <- NeuroVol(arr, sp)
  mask_arr <- array(FALSE, d)
  mask_arr[1, 1, 1] <- TRUE
  mask_arr[5, 5, 5] <- TRUE
  ps <- patch_set(vol, c(3, 3, 3), LogicalNeuroVol(mask_arr, sp))
  lo <- c(1, 1, 2) # offsets -1, 0, 1 about voxel 1, held inside the volume
  hi <- c(4, 5, 5)
  expect_equal(as.numeric(ps[[1]]), as.vector(arr[lo, lo, lo]))
  expect_equal(as.numeric(ps[[2]]), as.vector(arr[hi, hi, hi]))
})

test_that("patch_set() without a mask centres a patch on every voxel", {
  d <- c(4L, 4L, 4L)
  arr <- array(as.numeric(seq_len(prod(d))), d)
  vol <- NeuroVol(arr, NeuroSpace(d))
  ps <- patch_set(vol, c(3, 3, 3))
  expect_length(ps, prod(d))
  # voxel (2,2,2) has linear index 22
  expect_equal(as.numeric(ps[[22]]), as.vector(arr[1:3, 1:3, 1:3]))
})
