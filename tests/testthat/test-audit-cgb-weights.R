# Review of PR #73 (2026-12-20): time weights in cgb_make_graph().
#
# 1. A series with no residual variance after projection got a non-zero
#    correlation from round-off in the weighted path, so unit weights smoothed
#    a constant voxel with its neighbour while the unweighted graph did not.
# 2. A non-finite value in a frame of weight 0 made the weighted sums NaN
#    (0 * NA), so censoring a frame was not the same as omitting it, and with
#    unit weights a non-finite value was not handled as the unweighted path
#    handles it (that frame is left out of that pair's sums).
#
# Reference: for each pair of voxels and each run, the frames used are those
# with positive weight where both series are finite. Fewer than 3 such frames,
# or a series with no variance left after weighted least squares on
# [1, confounds] (stats::lm.wfit), give r = 0. Otherwise r is the cosine of
# the sqrt(w)-scaled residuals. Runs are pooled through Fisher z with weights
# max(1, n_k - 3), as the documentation says.

ref_pair_r <- function(x, y, w, conf) {
  use <- w > 0 & is.finite(x) & is.finite(y)
  if (sum(use) < 3) return(0)
  X <- cbind(1, conf)[use, , drop = FALSE]
  wu <- w[use]
  rx <- sqrt(wu) * stats::lm.wfit(X, x[use], wu)$residuals
  ry <- sqrt(wu) * stats::lm.wfit(X, y[use], wu)$residuals
  # The package's documented no-variance rule
  # (1e-18 of the weighted sum of squares). This reference still said 1e-10,
  # which only mattered for series with sd below ~1e-5 of their mean; the
  # cases that need it are in the low-variance tests below.
  tol <- 1e-18
  if (sum(rx^2) <= tol * sum(wu * x[use]^2) || sum(ry^2) <= tol * sum(wu * y[use]^2)) {
    return(0)
  }
  r <- sum(rx * ry) / sqrt(sum(rx^2) * sum(ry^2))
  min(max(r, -0.999999), 0.999999)
}

ref_graph <- function(arr, mask_idx, run_ends, w, conf, window = 1, sigma = 3,
                      spacing = c(1, 1, 1), topk = 0, corr_param = 2) {
  d <- dim(arr)[1:3]
  nt <- dim(arr)[4]
  n <- length(mask_idx)
  series <- matrix(arr, prod(d), nt)[mask_idx, , drop = FALSE]
  starts <- c(1, head(run_ends, -1) + 1)
  omega <- pmax(1, (run_ends - starts + 1) - 3)
  zsum <- matrix(0, n, n)
  for (k in seq_along(run_ends)) {
    tt <- starts[k]:run_ends[k]
    ck <- if (is.null(conf)) matrix(numeric(0), length(tt), 0) else conf[tt, , drop = FALSE]
    for (i in seq_len(n)) for (j in seq_len(n)) {
      if (i != j) zsum[i, j] <- zsum[i, j] + omega[k] * atanh(ref_pair_r(series[i, tt], series[j, tt], w[tt], ck))
    }
  }
  aff <- tanh(zsum / sum(omega))
  aff <- ifelse(aff > 0, aff^corr_param, 0)
  ijk <- arrayInd(mask_idx, d)
  out <- matrix(0, n, n)
  for (i in seq_len(n)) {
    delta <- sweep(ijk, 2, ijk[i, ])
    inw <- apply(abs(delta), 1, max) <= window
    inw[i] <- FALSE
    wt <- ifelse(inw, exp(-rowSums(sweep(delta, 2, spacing, "*")^2) / (2 * sigma^2)) * aff[i, ], 0)
    if (topk > 0 && sum(wt > 0) > topk) wt[-order(wt, decreasing = TRUE)[seq_len(topk)]] <- 0
    wt[i] <- 1e-12
    out[i, ] <- wt / sum(wt)
  }
  out
}

dense_graph <- function(g) {
  n <- length(g$mask_idx)
  rows <- rep(seq_len(n), diff(g$row_ptr))
  cols <- match(g$col_ind + 1L, g$mask_idx)
  m <- matrix(0, n, n)
  for (e in seq_along(rows)) m[rows[e], cols[e]] <- m[rows[e], cols[e]] + g$val[e]
  m
}

two_voxel_smooth <- function(m, wt = NULL) {
  dims <- c(2L, 1L, 1L, ncol(m))
  run <- DenseNeuroVec(array(as.numeric(m), dims), NeuroSpace(dims))
  g <- cgb_make_graph(run, time_weights = wt)
  img <- NeuroVol(array(c(2, 5), dims[1:3]), NeuroSpace(dims[1:3]))
  as.numeric(as.array(cgb_smooth(img, g)))
}

test_that("a constant voxel gets no affinity with unit time weights", {
  m <- rbind(rep(100, 5), 101:105)
  expect_equal(two_voxel_smooth(m), c(2, 5))
  expect_equal(two_voxel_smooth(m, rep(1, 5)), c(2, 5))
  expect_equal(two_voxel_smooth(m, c(1, 0.5, 1, 0.25, 1)), c(2, 5))

  # The reviewer's masked 5x5x5 case, at several series lengths.
  d <- c(5L, 5L, 5L)
  mask <- array(FALSE, d)
  mask[3:4, 3, 3] <- TRUE
  for (nt in c(5L, 100L, 200L)) {
    a <- array(0, c(d, nt))
    a[3, 3, 3, ] <- 100
    a[4, 3, 3, ] <- 100 + seq_len(nt)
    run <- DenseNeuroVec(a, NeuroSpace(dim(a)))
    img <- array(0, d)
    img[mask] <- c(2, 5)
    target <- NeuroVol(img, NeuroSpace(d))
    for (w in list(NULL, rep(1, nt))) {
      g <- cgb_make_graph(run, mask = mask, time_weights = w)
      expect_equal(as.array(cgb_smooth(target, g))[mask], c(2, 5),
                   info = paste(nt, "frames, weighted:", !is.null(w)))
    }
  }
})

test_that("unit weights give the unweighted graph with constant and random voxels", {
  set.seed(31)
  d <- c(4L, 3L, 3L)
  nt <- 24L
  arr <- array(rnorm(prod(d) * nt), c(d, nt)) + rep(rnorm(nt), each = prod(d))
  arr[2, 2, 2, ] <- 0.1    # constant, not exactly representable
  arr[3, 1, 2, ] <- 1e4    # constant, large
  vec <- DenseNeuroVec(arr, NeuroSpace(dim(arr)))
  for (tk in c(0L, 6L)) {
    g0 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = tk)
    g1 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = tk,
                         time_weights = rep(1, nt))
    ref <- ref_graph(arr, seq_len(prod(d)), nt, rep(1, nt), NULL, topk = tk)
    expect_equal(dense_graph(g0), ref, tolerance = 1e-8, info = paste("unweighted, topk", tk))
    expect_equal(dense_graph(g1), ref, tolerance = 1e-8, info = paste("unit weights, topk", tk))
  }
})

test_that("censoring a frame with weight 0 equals omitting it, even when it is NA", {
  m <- rbind(1:6, 21:26)
  m[1, 3] <- NA
  omitted <- two_voxel_smooth(m[, -3])
  expect_equal(two_voxel_smooth(m, c(1, 1, 0, 1, 1, 1)), omitted)
  # unit weights handle the NA as the unweighted graph does
  expect_equal(two_voxel_smooth(m, rep(1, 6)), two_voxel_smooth(m))

  set.seed(32)
  d <- c(3L, 3L, 2L)
  nt <- 20L
  arr <- array(rnorm(prod(d) * nt), c(d, nt)) + rep(rnorm(nt), each = prod(d))
  arr[1, 1, 1, 4] <- NA
  arr[2, 2, 1, 9] <- NaN
  arr[3, 2, 2, 15] <- Inf
  bad <- c(4, 9, 15)
  w <- rep(1, nt)
  w[bad] <- 0
  vec <- DenseNeuroVec(arr, NeuroSpace(dim(arr)))
  vec_omit <- DenseNeuroVec(arr[, , , -bad], NeuroSpace(c(d, nt - 3L)))
  g_cens <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, time_weights = w)
  g_omit <- cgb_make_graph(vec_omit, window = 1L, spatial_sigma = 3)
  expect_equal(dense_graph(g_cens), dense_graph(g_omit), tolerance = 1e-8)
})

test_that("non-finite values with positive weight drop that frame from the pair", {
  set.seed(33)
  d <- c(3L, 3L, 2L)
  nt <- 30L
  arr <- array(rnorm(prod(d) * nt), c(d, nt)) + rep(rnorm(nt), each = prod(d))
  arr[1, 1, 1, c(4, 5)] <- NA
  arr[2, 2, 1, 9] <- NaN
  arr[3, 2, 2, 15] <- -Inf
  vec <- DenseNeuroVec(arr, NeuroSpace(dim(arr)))
  conf <- cbind(seq_len(nt), rnorm(nt))
  w <- runif(nt, 0.2, 1)
  w[c(7, 20)] <- 0
  idx <- seq_len(prod(d))

  g0 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L)
  g1 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L, time_weights = rep(1, nt))
  ref1 <- ref_graph(arr, idx, nt, rep(1, nt), NULL)
  expect_equal(dense_graph(g0), ref1, tolerance = 1e-8)
  expect_equal(dense_graph(g1), ref1, tolerance = 1e-8)

  g2 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L, time_weights = w, confounds = conf)
  expect_equal(dense_graph(g2), ref_graph(arr, idx, nt, w, conf), tolerance = 1e-8)

  # two runs
  g3 <- cgb_make_graph(list(vec, vec), window = 1L, spatial_sigma = 3, topk = 0L,
                       time_weights = list(w, rep(1, nt)), confounds = list(conf, conf))
  arr2 <- array(c(arr, arr), c(d, 2L * nt))
  expect_equal(dense_graph(g3),
               ref_graph(arr2, idx, c(nt, 2L * nt), c(w, rep(1, nt)), rbind(conf, conf)),
               tolerance = 1e-8)
})

test_that("a low-variance series keeps its correlation; exact constants get none", {
  # Review of f695a52f: a tolerance relative to the uncentred sum of squares
  # zeroed real signal whose sd was a small fraction of its mean.
  set.seed(3)
  nt <- 100L
  s <- rnorm(nt)
  e <- rnorm(nt)
  yb <- s + 0.5 * rnorm(nt)
  # r recovered from a two-voxel graph: off/self = r^2 * k / 1e-12
  implied_r <- function(x, w = NULL, conf = NULL) {
    dims <- c(2L, 1L, 1L, nt)
    run <- DenseNeuroVec(array(c(rbind(x, yb)), dims), NeuroSpace(dims))
    g <- cgb_make_graph(run, time_weights = w, confounds = conf, topk = 0L)
    i <- (g$row_ptr[1] + 1):g$row_ptr[2]
    self <- g$col_ind[i] == g$mask_idx[1] - 1L
    if (all(self)) return(0)
    sqrt(g$val[i][!self] / g$val[i][self] * 1e-12 / exp(-1 / 8))
  }
  for (cv in c(1e-5, 1e-6, 1e-7)) {
    x <- 1e4 + cv * 1e4 * (s + 0.5 * e)
    expect_equal(implied_r(x), cor(x, yb), tolerance = 1e-5, info = paste("unweighted, sd/mean", cv))
    expect_equal(implied_r(x, rep(1, nt)), cor(x, yb), tolerance = 1e-5,
                 info = paste("unit weights, sd/mean", cv))
  }

  for (cval in c(0.1 * 3, 100, 12345.678, -7.3e5, 3.3e7)) {
    for (n in c(5L, 37L, 200L, 1000L)) {
      for (w in c(FALSE, TRUE)) {
        dims <- c(2L, 1L, 1L, n)
        run <- DenseNeuroVec(array(c(rbind(rep(cval, n), cval + rnorm(n))), dims), NeuroSpace(dims))
        g <- cgb_make_graph(run, time_weights = if (w) runif(n, 0.3, 1),
                            confounds = if (w) cbind(rnorm(n)), topk = 0L)
        expect_equal(length(g$val), 2L, info = paste("constant", cval, "frames", n, "weighted", w))
      }
    }
  }
})

test_that("frames missing everywhere and shared missing patterns give the reference graph", {
  # Exercises the per-pattern residual cache: a frame that is NA in every
  # voxel, a group of voxels sharing one extra NA frame, and one voxel with
  # its own pattern.
  set.seed(34)
  d <- c(3L, 3L, 2L)
  nt <- 25L
  arr <- array(rnorm(prod(d) * nt), c(d, nt)) + rep(rnorm(nt), each = prod(d))
  arr[, , , 6] <- NA
  arr[1:2, , 1, 12] <- NaN
  arr[3, 3, 2, c(2, 19)] <- NA
  vec <- DenseNeuroVec(arr, NeuroSpace(dim(arr)))
  conf <- cbind(seq_len(nt))
  w <- runif(nt, 0.2, 1)
  idx <- seq_len(prod(d))
  g0 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L)
  expect_equal(dense_graph(g0), ref_graph(arr, idx, nt, rep(1, nt), NULL), tolerance = 1e-8)
  g1 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L,
                       time_weights = w, confounds = conf)
  expect_equal(dense_graph(g1), ref_graph(arr, idx, nt, w, conf), tolerance = 1e-8)
})

test_that("many deleted frames and a spike confound on a deleted frame match the reference", {
  set.seed(35)
  d <- c(3L, 2L, 2L)
  nt <- 60L
  arr <- array(rnorm(prod(d) * nt), c(d, nt)) + rep(rnorm(nt), each = prod(d))
  arr[1, 1, 1, seq(2, 60, by = 3)] <- NA   # 20 frames: more than the indicator limit
  arr[2, 1, 1, c(5, 9)] <- NA
  arr[3, 2, 2, 9] <- NaN
  spike <- as.numeric(seq_len(nt) == 9)    # confound living only on a deleted frame
  conf <- cbind(spike, seq_len(nt))
  vec <- DenseNeuroVec(arr, NeuroSpace(dim(arr)))
  w <- runif(nt, 0.2, 1)
  idx <- seq_len(prod(d))
  g <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L,
                      time_weights = w, confounds = conf)
  expect_equal(dense_graph(g), ref_graph(arr, idx, nt, w, conf), tolerance = 1e-8)
  g0 <- cgb_make_graph(vec, window = 1L, spatial_sigma = 3, topk = 0L)
  expect_equal(dense_graph(g0), ref_graph(arr, idx, nt, rep(1, nt), NULL), tolerance = 1e-8)
})

test_that("a voxel constant on the pair's usable frames gets no edge, even with spikes elsewhere", {
  # Re-review of 809c343c: x is constant except for large finite values on
  # the frames where its neighbour is NA. On the pair's usable frames x is
  # constant, so r = 0; the indicator correction left round-off of order
  # eps * spike^2 that passed the variance test.
  set.seed(5)
  bad <- character()
  for (cval in c(1, 1e4, 3.7e5)) for (spike in c(10, 1e3, 1e6)) for (nt in c(20L, 200L)) {
    for (ns in c(1L, 3L, 17L)) for (w in c(FALSE, TRUE)) {
      S <- sample(nt, ns)
      x <- rep(cval, nt)
      x[S] <- cval + spike * (1 + runif(ns))
      y <- rnorm(nt)
      y[S] <- NA
      dims <- c(2L, 1L, 1L, nt)
      run <- DenseNeuroVec(array(c(rbind(x, y)), dims), NeuroSpace(dims))
      g <- cgb_make_graph(run, topk = 0L, time_weights = if (w) runif(nt, 0.3, 1),
                          confounds = if (w) cbind(rnorm(nt)))
      if (length(g$val) != 2L) bad <- c(bad, paste(cval, spike, nt, ns, w))
    }
  }
  expect_equal(bad, character())
})

test_that("a low-variance series keeps its correlation next to large values on deleted frames", {
  set.seed(8)
  nt <- 200L
  s <- rnorm(nt)
  y <- s + 0.5 * rnorm(nt)
  e <- rnorm(nt)
  S <- c(17L, 90L)
  yy <- y
  yy[S] <- NA
  for (sd in c(1, 1e-2, 1e-4)) for (spike in c(0, 1e3, 1e5)) for (w in c(FALSE, TRUE)) {
    x <- 100 + sd * (s + 0.5 * e)
    x[S] <- x[S] + spike
    wt <- if (w) seq(0.4, 1, length.out = nt)
    conf <- if (w) cbind(sin(seq_len(nt) / 7)) else matrix(numeric(0), nt, 0)
    dims <- c(2L, 1L, 1L, nt)
    run <- DenseNeuroVec(array(c(rbind(x, yy)), dims), NeuroSpace(dims))
    g <- cgb_make_graph(run, topk = 0L, time_weights = wt, confounds = if (w) conf)
    self <- g$col_ind[1:2] == 0L
    got <- sqrt(g$val[1:2][!self] / g$val[1:2][self] * 1e-12 / exp(-1 / 8))
    ref <- ref_pair_r(x, yy, if (w) wt else rep(1, nt), conf)
    expect_equal(got, ref, tolerance = 1e-6, info = paste("sd", sd, "spike", spike, "weighted", w))
  }
})
