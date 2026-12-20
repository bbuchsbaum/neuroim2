# Regression tests for the 2026-12-20 audit, finding FILTER-1.
#
# box_blur() was a zero-padded box sum divided by the full (2r+1)^3, so every
# box mean was biased toward zero within `radius` of a volume face or of an
# out-of-mask voxel. guided_filter() also treated every exact zero as outside
# the image. The references below are written independently of the package:
# a brute-force masked box mean, and He, Sun & Tang (2013) Algorithm 1 with
# p = I, whose box means are normalised by the number of voxels in each box.

# Brute force: mean of x over the in-image, in-mask voxels of the
# (2r+1)^3 box around each in-mask voxel; 0 outside the mask.
ref_box_mean <- function(x, r, m = array(TRUE, dim(x))) {
  d <- dim(x)
  out <- array(0, d)
  for (k in seq_len(d[3])) for (j in seq_len(d[2])) for (i in seq_len(d[1])) {
    if (!m[i, j, k]) next
    ii <- max(1, i - r):min(d[1], i + r)
    jj <- max(1, j - r):min(d[2], j + r)
    kk <- max(1, k - r):min(d[3], k + r)
    sel <- m[ii, jj, kk]
    out[i, j, k] <- mean(x[ii, jj, kk][sel])
  }
  out
}

# He et al. (2013), Algorithm 1 with guide = input, box means over the
# in-image (and, if given, in-mask) voxels of each box.
ref_guided <- function(I, r, eps, m = array(TRUE, dim(I))) {
  bm <- function(x) ref_box_mean(x, r, m)
  mI <- bm(I)
  vI <- bm(I * I) - mI^2
  a <- vI / (vI + eps)
  b <- mI - a * mI
  out <- bm(a) * I + bm(b)
  out[!m] <- 0
  out
}

test_that("box_blur() is the in-image, in-mask box mean", {
  set.seed(11)
  d <- c(7L, 6L, 5L)
  x <- array(rnorm(prod(d), 10, 3), d)
  full <- seq_len(prod(d))
  for (r in 1:3) {
    expect_equal(neuroim2:::box_blur(x, full, r), ref_box_mean(x, r),
                 tolerance = 1e-12, ignore_attr = TRUE, info = paste("radius", r))
  }
  # A constant is a fixed point, corners and faces included.
  expect_equal(range(neuroim2:::box_blur(array(1, d), full, 2L)), c(1, 1))

  m <- array(FALSE, d)
  m[2:6, 1:4, 2:5] <- TRUE
  m[4, 2, 3] <- FALSE
  xm <- x
  xm[!m] <- NaN # out-of-mask values must never be read
  got <- neuroim2:::box_blur(xm, which(m), 2L)
  expect_equal(got, ref_box_mean(x, 2L, m), tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(all(got[!m] == 0))
})

test_that("box_blur() rejects malformed arguments with R errors", {
  x <- array(1, c(3, 3, 3))
  expect_error(neuroim2:::box_blur(x, 28L, 1L), "out of bounds")
  expect_error(neuroim2:::box_blur(x, 0L, 1L), "out of bounds")
  expect_error(neuroim2:::box_blur(x, NA_integer_, 1L), "out of bounds")
  expect_error(neuroim2:::box_blur(x, 1L, -1L), "window")
  expect_error(neuroim2:::box_blur(as.vector(x), 1L, 1L), "3-D")
  expect_equal(neuroim2:::box_blur(x, integer(0), 1L), array(0, dim(x)))
  # A window larger than the image is the whole-image mean.
  y <- array(as.numeric(1:27), c(3, 3, 3))
  expect_equal(as.vector(neuroim2:::box_blur(y, 1:27, 1000L)), rep(14, 27))
})

test_that("guided_filter() leaves a constant image unchanged", {
  d <- c(12L, 10L, 9L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  for (r in c(1L, 2L, 4L)) {
    out <- as.array(guided_filter(NeuroVol(array(100, d), sp), radius = r))
    expect_equal(range(out), c(100, 100), tolerance = 1e-10, info = paste("radius", r))
  }
})

test_that("guided_filter() matches He et al. at every depth from the faces", {
  set.seed(6)
  d <- c(11L, 9L, 8L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  x <- array(rnorm(prod(d), 100, 5), d)
  for (r in c(1L, 3L)) for (eps in c(0.49, 25, 1e4)) {
    got <- as.array(guided_filter(NeuroVol(x, sp), radius = r, epsilon = eps))
    expect_equal(got, ref_guided(x, r, eps), tolerance = 1e-9, ignore_attr = TRUE,
                 info = paste("radius", r, "epsilon", eps))
  }
})

test_that("guided_filter() treats exact zeros as data unless a mask says otherwise", {
  set.seed(7)
  d <- c(9L, 9L, 9L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  x <- array(rnorm(prod(d), 100, 5), d)
  x[5, 5, 5] <- 0
  got <- as.array(guided_filter(NeuroVol(x, sp), radius = 2))
  expect_equal(got, ref_guided(x, 2, 0.49), tolerance = 1e-9, ignore_attr = TRUE)
  expect_gt(got[5, 5, 5], 0)

  # A constant ball in a zero background: with the ball as mask the object
  # is a fixed point; without a mask it is the He et al. filter of the image.
  D <- c(16L, 16L, 16L)
  g <- expand.grid(x = 1:16, y = 1:16, z = 1:16)
  inside <- array(sqrt((g$x - 8.5)^2 + (g$y - 8.5)^2 + (g$z - 8.5)^2) <= 6, D)
  ball <- array(0, D)
  ball[inside] <- 100
  bsp <- NeuroSpace(D, c(2, 2, 2))
  mask <- LogicalNeuroVol(inside, bsp)
  masked <- as.array(guided_filter(NeuroVol(ball, bsp), radius = 3, mask = mask))
  expect_equal(range(masked[inside]), c(100, 100), tolerance = 1e-10)
  expect_true(all(masked[!inside] == 0))
  unmasked <- as.array(guided_filter(NeuroVol(ball, bsp), radius = 3))
  expect_equal(unmasked, ref_guided(ball, 3, 0.49), tolerance = 1e-9, ignore_attr = TRUE)
  expect_gt(min(unmasked[inside]), 99)
})

test_that("guided_filter() with a mask matches the masked reference", {
  set.seed(8)
  d <- c(8L, 9L, 7L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  x <- array(rnorm(prod(d), 50, 10), d)
  m <- array(runif(prod(d)) > 0.3, d)
  xm <- x
  xm[!m] <- NA # never read
  got <- as.array(guided_filter(NeuroVol(xm, sp), radius = 2, epsilon = 4,
                                mask = LogicalNeuroVol(m, sp)))
  expect_equal(got, ref_guided(x, 2, 4, m), tolerance = 1e-9, ignore_attr = TRUE)
})

test_that("guided_filter() validates its mask", {
  sp <- NeuroSpace(c(5L, 5L, 5L))
  v <- NeuroVol(array(1, c(5, 5, 5)), sp)
  bad <- LogicalNeuroVol(array(TRUE, c(4, 5, 5)), NeuroSpace(c(4L, 5L, 5L)))
  expect_error(guided_filter(v, radius = 1, mask = bad), "dimensions")
  expect_error(guided_filter(v, radius = 1, mask = array(TRUE, c(5, 5, 5))), "NeuroVol")
  expect_error(guided_filter(v, radius = NA), "radius")
  expect_error(guided_filter(v, epsilon = NA), "epsilon")
})

test_that("enhance_stat_map() guided base keeps a constant in-mask map constant", {
  # With despiking and detail enhancement off, the output is the guided base
  # layer; a constant map inside its mask must come back unchanged, including
  # at the mask edge and at the volume faces.
  d <- c(12L, 12L, 12L)
  sp <- NeuroSpace(d)
  x <- array(0, d)
  x[2:12, 3:10, 1:7] <- 3
  out <- as.array(enhance_stat_map(NeuroVol(x, sp), despike = FALSE,
                                   detail_gain = 0, method = "guided", radius = 2))
  expect_equal(range(out[x != 0]), c(3, 3), tolerance = 1e-10)
  expect_true(all(out[x == 0] == 0))
})
