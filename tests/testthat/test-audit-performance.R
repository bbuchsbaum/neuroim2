# Performance fixes from the 2026-12-20 audit (perf/findings.md and the
# FILTER-11/12, VOL-13, SPACES-13/14 and VEC-17 findings). Every faster path is
# pinned here against an independent reference (brute force or plain R
# arithmetic) so that a speed-up cannot change a result. Scaling guards are
# added only where a generous margin makes them robust on a loaded machine.

# ---------------------------------------------------------------------------
# PERF-1: prune_local_maxima_cpp() never stopped early on a plateau.
# ---------------------------------------------------------------------------

brute_prune <- function(cs, vals, mindist) {
  D <- as.matrix(stats::dist(cs))
  which(vapply(seq_len(nrow(cs)), function(i) {
    nb <- D[i, ] < mindist & seq_len(nrow(cs)) != i
    !any(nb & !is.na(vals) & !is.na(vals[i]) & vals > vals[i])
  }, logical(1)))
}

test_that("prune_local_maxima_cpp() matches brute force on plateaus, ties and NaN", {
  prune <- get("prune_local_maxima_cpp", envir = asNamespace("neuroim2"))
  set.seed(101)
  for (trial in 1:200) {
    nd <- sample(1:3, 1)
    n <- sample(2:80, 1)
    cs <- matrix(sample(0:10, n * nd, TRUE) * sample(c(1, 2.5), 1), n, nd)
    vals <- switch(trial %% 4 + 1,
      rep(1, n),                                   # plateau
      round(stats::rnorm(n)),                      # many ties
      stats::rnorm(n),                             # continuous
      replace(stats::rnorm(n), sample(n, max(1, n %/% 5)), NaN))
    md <- sample(c(0.5, 2, 5, 15), 1)
    expect_identical(prune(cs, vals, md), as.integer(brute_prune(cs, vals, md)))
  }
  expect_identical(prune(cbind(1:50, 0, 0), rep(3, 50), 15), 1:50)
})

test_that("prune_local_maxima_cpp() rejects a coordinate matrix without 1-3 columns", {
  prune <- get("prune_local_maxima_cpp", envir = asNamespace("neuroim2"))
  expect_error(prune(matrix(0, 3, 0), c(1, 2, 3), 5), "1 to 3 columns")
  expect_error(prune(matrix(0, 3, 4), c(1, 2, 3), 5), "1 to 3 columns")
})

test_that("conn_comp() on a plateau does not compare every voxel with every other", {
  skip_on_cran()
  # 80,000 equal values within one 15 mm cell: the old scan made n^2 = 6.4e9
  # comparisons (about 6 s optimised); the bucket maximum makes it
  # linear. The margin is two orders of magnitude.
  prune <- get("prune_local_maxima_cpp", envir = asNamespace("neuroim2"))
  n <- 80000
  cs <- cbind(seq(0, 10, length.out = n), 0, 0)
  el <- system.time(res <- prune(cs, rep(1, n), 15))[["elapsed"]]
  expect_identical(res, seq_len(n))
  expect_lt(el, 1.5)
})

# ---------------------------------------------------------------------------
# PERF-10: compiled code that asked for a writable pointer to `x@.Data` made R
# duplicate the whole image. Counted with Rprofmem: allocations at least as
# large as `bytes` made while `expr` runs.
# ---------------------------------------------------------------------------

n_big_allocs <- function(expr, bytes) {
  f <- tempfile(fileext = ".prof")
  on.exit(unlink(f), add = TRUE)
  utils::Rprofmem(f, threshold = bytes - 1)
  force(expr)
  utils::Rprofmem(NULL)
  if (!file.exists(f)) return(0L)
  lines <- readLines(f)
  sum(grepl("^[0-9]+ ?:", lines))
}

test_that("mean(<DenseNeuroVec>) equals rowMeans of the voxel-by-time matrix", {
  set.seed(3)
  d <- c(5L, 4L, 3L, 7L)
  a <- array(stats::rnorm(prod(d)) * 1e3, d)
  a[c(2, 40, 41)] <- NA
  a[50] <- NaN
  a[60] <- Inf
  vec <- DenseNeuroVec(a, NeuroSpace(d))
  M <- matrix(a, prod(d[1:3]), d[4])
  for (narm in c(FALSE, TRUE)) {
    got <- as.vector(as.array(mean(vec, na.rm = narm)))
    ref <- apply(M, 1, function(r) mean(r, na.rm = narm))
    expect_equal(got, ref, tolerance = 1e-12)
    expect_identical(got, unname(rowMeans(M, na.rm = narm)))
  }
  # A row with no non-missing value is NaN under na.rm = TRUE, as in rowMeans().
  a2 <- array(1, c(2, 1, 1, 3)); a2[1, 1, 1, ] <- NA
  v2 <- DenseNeuroVec(a2, NeuroSpace(c(2L, 1L, 1L, 3L)))
  expect_identical(as.vector(as.array(mean(v2, na.rm = TRUE))), c(NaN, 1))
  # Single volume and integer storage.
  v1 <- DenseNeuroVec(array(1:24 + 0, c(2, 3, 4, 1)), NeuroSpace(c(2L, 3L, 4L, 1L)))
  expect_identical(as.vector(as.array(mean(v1))), as.numeric(1:24))
})

test_that("mean(), gaussian_blur() and series() do not duplicate a dense image", {
  skip_on_cran()
  skip_if_not(capabilities("profmem"))
  set.seed(4)
  d4 <- c(24L, 24L, 16L, 30L)
  vec <- DenseNeuroVec(array(stats::rnorm(prod(d4)), d4), NeuroSpace(d4))
  payload4 <- 8 * prod(d4)
  expect_identical(n_big_allocs(mean(vec), payload4), 0L)
  expect_identical(n_big_allocs(series(vec, 1:50), payload4), 0L)
  # The blurred result is itself one payload; nothing else may be.
  expect_identical(n_big_allocs(gaussian_blur(vec, sigma = 2, window = 2), payload4), 1L)

  d3 <- c(40L, 40L, 30L)
  vol <- NeuroVol(array(stats::rnorm(prod(d3)), d3), NeuroSpace(d3))
  expect_identical(n_big_allocs(gaussian_blur(vol, sigma = 2, window = 2), 8 * prod(d3)), 1L)
})

test_that("gaussian_blur() of integer-stored data equals that of the same data as double", {
  d3 <- c(9L, 8L, 7L)
  ai <- array(seq_len(prod(d3)) %% 11L, d3)
  sp <- NeuroSpace(d3, c(2, 2, 3))
  out_d <- gaussian_blur(NeuroVol(ai + 0, sp), sigma = 2, window = 2)
  expect_identical(
    as.array(neuroim2:::gaussian_blur_sep_cpp(ai, integer(0), 2L, 2, c(2, 2, 3), TRUE, TRUE)),
    as.array(neuroim2:::gaussian_blur_sep_cpp(ai + 0, integer(0), 2L, 2, c(2, 2, 3), TRUE, TRUE)))
  expect_true(all(is.finite(as.array(out_d))))
})

# ---------------------------------------------------------------------------
# PERF-4: split_scale(<DenseNeuroVec>) transposed the image and ran
# base::scale() (apply() over every voxel) per level.
# ---------------------------------------------------------------------------

ref_split_scale <- function(vec, f, center, scale) {
  M <- t(as.matrix(vec))                       # time x voxels
  out <- matrix(0, nrow(M), ncol(M))
  for (keep in split(seq_along(f), f)) {
    if (length(keep)) out[keep, ] <- base::scale(M[keep, , drop = FALSE], center, scale)
  }
  t(out)                                       # voxels x time
}

test_that("split_scale(<DenseNeuroVec>) equals per-level base::scale()", {
  set.seed(7)
  d <- c(4L, 3L, 2L, 11L)
  a <- array(stats::rnorm(prod(d), 5, 3), d)
  a[1, 1, 1, ] <- 2                            # constant voxel: 0/0
  a[2, 1, 1, 3] <- NA                          # one missing value
  a[3, 1, 1, c(1, 2, 4, 8)] <- NA              # a level reduced to one value
  a[4, 1, 1, 5] <- Inf                         # Inf - Inf in the centring
  a[1, 2, 1, c(1, 2, 4, 8, 3, 5, 6, 7, 9, 10, 11)] <- NA   # all missing
  vec <- DenseNeuroVec(a, NeuroSpace(d))
  facs <- list(
    factor(rep(1:3, length.out = 11)),
    factor(c(rep("a", 5), rep("b", 6)), levels = c("a", "b", "unused")),
    factor(c(1, 1, 2, 2, 2, NA, 3, 3, 3, 3, 4))              # NA, one-volume level
  )
  for (f in facs) for (ce in c(TRUE, FALSE)) for (sc in c(TRUE, FALSE)) {
    got <- split_scale(vec, f, ce, sc)
    expect_s4_class(got, "DenseNeuroVec")
    expect_identical(unname(as.matrix(got)), ref_split_scale(vec, f, ce, sc))
  }
  expect_identical(split_scale(vec, facs[[1]]), split_scale(vec, facs[[1]], TRUE, TRUE))
  expect_identical(split_scale(vec, facs[[1]], FALSE), split_scale(vec, facs[[1]], FALSE, TRUE))
})
