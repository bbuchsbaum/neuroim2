# Regression tests for the 2026-12-20 audit, findings FILTER-2 and FILTER-3.
#
# FILTER-2: one non-finite in-mask value made the estimated range scale NaN,
# every intensity weight 0, and bilateral_filter() the identity, silently.
# FILTER-3: a mask with other dimensions than the volume was indexed into the
# volume and overran the output buffer.

# Plain-R bilateral filter: for each finite in-mask voxel, the weighted mean
# of the finite, in-mask, in-image voxels of its (2w+1)^3 window with weight
# exp(-d^2 / (2 s^2)) * exp(-diff^2 / (2 (is * scale)^2)), d in mm.
# Non-finite in-mask voxels keep their value; out-of-mask voxels are 0.
ref_bilateral <- function(x, m, w, s, is, spc, scale) {
  d <- dim(x)
  out <- array(0, d)
  for (k in seq_len(d[3])) for (j in seq_len(d[2])) for (i in seq_len(d[1])) {
    if (!m[i, j, k]) next
    cv <- x[i, j, k]
    if (!is.finite(cv)) {
      out[i, j, k] <- cv
      next
    }
    num <- 0
    den <- 0
    for (dk in -w:w) for (dj in -w:w) for (di in -w:w) {
      a <- i + di; b <- j + dj; cc <- k + dk
      if (a < 1 || a > d[1] || b < 1 || b > d[2] || cc < 1 || cc > d[3]) next
      if (!m[a, b, cc]) next
      v <- x[a, b, cc]
      if (!is.finite(v)) next
      wt <- exp(-((di * spc[1])^2 + (dj * spc[2])^2 + (dk * spc[3])^2) / (2 * s^2)) *
        exp(-(v - cv)^2 / (2 * (is * scale)^2))
      num <- num + wt * v
      den <- den + wt
    }
    out[i, j, k] <- num / den
  }
  out
}

finite_sd <- function(x, m) {
  v <- x[m]
  stats::sd(v[is.finite(v)])
}

test_that("bilateral_filter() matches the plain-R reference on clean data", {
  set.seed(21)
  d <- c(6L, 5L, 4L)
  spc <- c(2, 2.5, 3)
  sp <- NeuroSpace(d, spc)
  x <- array(rnorm(prod(d), 10, 2), d)
  m <- array(TRUE, d)
  got <- as.array(bilateral_filter(NeuroVol(x, sp), spatial_sigma = 3,
                                   intensity_sigma = 1.5, window = 1))
  expect_equal(got, ref_bilateral(x, m, 1, 3, 1.5, spc, finite_sd(x, m)),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("one NaN or Inf in the mask does not turn the filter off", {
  set.seed(22)
  d <- c(7L, 6L, 5L)
  spc <- c(2, 2, 2)
  sp <- NeuroSpace(d, spc)
  clean <- array(rnorm(prod(d), 10, 2), d)
  m <- array(TRUE, d)
  for (bad in c(NaN, Inf, -Inf, NA)) {
    x <- clean
    x[4, 3, 3] <- bad
    got <- as.array(bilateral_filter(NeuroVol(x, sp), spatial_sigma = 2,
                                     intensity_sigma = 1, window = 1))
    ref <- ref_bilateral(x, m, 1, 2, 1, spc, finite_sd(x, m))
    expect_equal(got, ref, tolerance = 1e-10, ignore_attr = TRUE, info = paste(bad))
    # the filter ran: finite voxels moved
    fin <- is.finite(x)
    expect_gt(mean(abs(got[fin] - x[fin])), 0.1)

    # With a fixed range_scale only the window around the bad voxel differs
    # from the result on the clean volume.
    g_bad <- as.array(bilateral_filter(NeuroVol(x, sp), spatial_sigma = 2,
                                       intensity_sigma = 1, window = 1, range_scale = 2))
    g_clean <- as.array(bilateral_filter(NeuroVol(clean, sp), spatial_sigma = 2,
                                         intensity_sigma = 1, window = 1, range_scale = 2))
    near <- array(FALSE, d)
    near[3:5, 2:4, 2:4] <- TRUE
    expect_equal(g_bad[!near], g_clean[!near], tolerance = 1e-12)
    expect_equal(g_bad, ref_bilateral(x, m, 1, 2, 1, spc, 2),
                 tolerance = 1e-10, ignore_attr = TRUE)
  }
})

test_that("a stat map with NaN background and no mask is still filtered", {
  set.seed(23)
  d <- c(8L, 8L, 6L)
  spc <- c(3, 3, 3)
  sp <- NeuroSpace(d, spc)
  x <- array(NaN, d)
  x[2:7, 2:7, 2:5] <- rnorm(6 * 6 * 4)
  got <- as.array(bilateral_filter(NeuroVol(x, sp), spatial_sigma = 3,
                                   intensity_sigma = 1, window = 1))
  ref <- ref_bilateral(x, array(TRUE, d), 1, 3, 1, spc, finite_sd(x, array(TRUE, d)))
  expect_equal(got, ref, tolerance = 1e-10, ignore_attr = TRUE)
  expect_true(all(is.nan(got[is.nan(x)])))
})

test_that("bilateral_filter() with a mask matches the masked reference", {
  set.seed(24)
  d <- c(6L, 6L, 5L)
  spc <- c(2, 2, 2)
  sp <- NeuroSpace(d, spc)
  x <- array(rnorm(prod(d), 5, 1), d)
  m <- array(runif(prod(d)) > 0.25, d)
  xm <- x
  xm[!m] <- NaN
  got <- as.array(bilateral_filter(NeuroVol(xm, sp), LogicalNeuroVol(m, sp),
                                   spatial_sigma = 2, intensity_sigma = 1, window = 2))
  expect_equal(got, ref_bilateral(x, m, 2, 2, 1, spc, finite_sd(x, m)),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("bilateral_filter() rejects a mask of other dimensions in R", {
  sp <- NeuroSpace(c(10L, 10L, 10L))
  v <- NeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  for (md in list(c(12L, 10L, 10L), c(5L, 5L, 5L), c(40L, 40L, 40L), c(10L, 10L, 9L))) {
    mk <- LogicalNeuroVol(array(TRUE, md), NeuroSpace(md))
    expect_error(bilateral_filter(v, mk), "same spatial dimensions", info = paste(md, collapse = ","))
  }
  expect_error(bilateral_filter(array(1, c(3, 3, 3))), "NeuroVol")
  vec <- NeuroVec(array(rnorm(1000 * 2), c(10, 10, 10, 2)), NeuroSpace(c(10L, 10L, 10L, 2L)))
  expect_error(bilateral_filter(vec), "NeuroVol")
  mk <- LogicalNeuroVol(array(TRUE, c(12, 10, 10)), NeuroSpace(c(12L, 10L, 10L)))
  expect_error(neuroim2:::bilateral_filter_vec(vec, mk), "same")
  expect_error(bilateral_filter(v, window = NA), "window")
  expect_error(bilateral_filter(v, spatial_sigma = NA), "spatial_sigma")
})

test_that("bilateral_filter_cpp() raises R errors for malformed arguments", {
  x <- array(rnorm(27), c(3, 3, 3))
  sp <- c(1, 1, 1)
  f <- neuroim2:::bilateral_filter_cpp
  expect_error(f(x, 28L, 1L, 1, 1, sp, NA_real_), "out of bounds")
  expect_error(f(x, 0L, 1L, 1, 1, sp, NA_real_), "out of bounds")
  expect_error(f(x, NA_integer_, 1L, 1, 1, sp, NA_real_), "out of bounds")
  expect_error(f(as.vector(x), 1L, 1L, 1, 1, sp, NA_real_), "3-D")
  expect_error(f(x, 1L, -1L, 1, 1, sp, NA_real_), "window")
  expect_error(f(x, 1L, 1L, 1, 1, c(1, 1), NA_real_), "spacing")
  expect_equal(f(x, integer(0), 1L, 1, 1, sp, NA_real_), array(0, dim(x)),
               ignore_attr = TRUE)
  # A huge window is the whole image, not an integer overflow.
  big <- f(x, 1:27, 100000L, 1e6, 1, sp, 1)
  small <- f(x, 1:27, 2L, 1e6, 1, sp, 1)
  expect_equal(big, small, tolerance = 1e-12)
})
