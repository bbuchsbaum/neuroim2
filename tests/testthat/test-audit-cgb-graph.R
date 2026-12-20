# Audit 2026-12-20, RESAMPLE-1, RESAMPLE-4 / HEALTH-10: the CGB graph must be
# the one ?cgb_make_graph documents.
#
# The reference below is a plain-R brute force of that documentation: cubic
# window, Gaussian spatial kernel in mm, per-run Pearson r pooled through
# Fisher z with weights n_k - 3, "power" affinity, top-k, a 1e-12 self edge,
# row normalisation. It shares no code with src/cgb.cpp.

cgb_ref_graph <- function(arr, mask_idx, run_ends, window, sigma, spacing,
                          corr_param = 2, topk = 16, resid_fun = NULL) {
  d <- dim(arr)[1:3]
  nt <- dim(arr)[4]
  n <- length(mask_idx)
  series <- matrix(arr, prod(d), nt)[mask_idx, , drop = FALSE] # voxels x time
  starts <- c(1, head(run_ends, -1) + 1)
  omega <- pmax(1, (run_ends - starts + 1) - 3)
  zsum <- matrix(0, n, n)
  for (k in seq_along(run_ends)) {
    x <- t(series[, starts[k]:run_ends[k], drop = FALSE]) # time x voxels
    if (is.null(resid_fun)) {
      r <- stats::cor(x)
    } else {
      # weighted, residualised series: correlation is the cosine of the columns
      x <- resid_fun(k, x)
      cp <- crossprod(x)
      r <- cp / sqrt(outer(diag(cp), diag(cp)))
    }
    r <- pmin(pmax(r, -0.999999), 0.999999)
    zsum <- zsum + omega[k] * atanh(r)
  }
  affinity <- tanh(zsum / sum(omega))
  affinity <- ifelse(affinity > 0, affinity^corr_param, 0)

  ijk <- arrayInd(mask_idx, d)
  w_out <- matrix(0, n, n)
  for (i in seq_len(n)) {
    delta <- sweep(ijk, 2, ijk[i, ])
    in_window <- apply(abs(delta), 1, max) <= window
    in_window[i] <- FALSE
    dist2 <- rowSums(sweep(delta, 2, spacing, "*")^2)
    w <- ifelse(in_window, exp(-dist2 / (2 * sigma^2)) * affinity[i, ], 0)
    if (topk > 0 && sum(w > 0) > topk) {
      keep <- order(w, decreasing = TRUE)[seq_len(topk)]
      w[-keep] <- 0
    }
    w[i] <- 1e-12
    w_out[i, ] <- w / sum(w)
  }
  w_out
}

# CSR graph -> dense voxels x voxels matrix; a repeated column is summed.
cgb_dense <- function(g) {
  n <- length(g$mask_idx)
  rows <- rep(seq_len(n), diff(g$row_ptr))
  cols <- match(g$col_ind + 1L, g$mask_idx)
  w <- matrix(0, n, n)
  for (e in seq_along(rows)) w[rows[e], cols[e]] <- w[rows[e], cols[e]] + g$val[e]
  w
}

cgb_row_cols <- function(g, i) g$col_ind[(g$row_ptr[i] + 1L):g$row_ptr[i + 1L]]

cgb_self_weight <- function(g) {
  vapply(seq_along(g$mask_idx), function(i) {
    e <- (g$row_ptr[i] + 1L):g$row_ptr[i + 1L]
    sum(g$val[e][g$col_ind[e] + 1L == g$mask_idx[i]])
  }, numeric(1))
}

cgb_duplicate_rows <- function(g) {
  sum(vapply(seq_along(g$mask_idx), function(i) anyDuplicated(cgb_row_cols(g, i)) > 0L,
             logical(1)))
}

cgb_fixture <- function(d3 = c(7L, 6L, 5L), nt = 40L, spacing = c(2, 3, 4), seed = 11) {
  set.seed(seed)
  # a shared signal makes every pairwise correlation positive, so no candidate
  # is dropped by the "power" affinity
  arr <- array(rnorm(prod(d3) * nt), c(d3, nt)) + rep(rnorm(nt), each = prod(d3))
  list(arr = arr, d3 = d3, nt = nt, spacing = spacing,
       vec = DenseNeuroVec(arr, NeuroSpace(c(d3, nt), spacing = spacing)))
}

test_that("an interior voxel is linked to all 26 voxels of its 3x3x3 window", {
  skip_on_cran()
  fx <- cgb_fixture()
  g <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 4, topk = 0L)
  centre <- c(4L, 3L, 3L)
  i <- which(g$mask_idx == centre[1] + (centre[2] - 1L) * fx$d3[1] +
               (centre[3] - 1L) * fx$d3[1] * fx$d3[2])
  off <- sweep(arrayInd(cgb_row_cols(g, i) + 1L, fx$d3), 2, centre)
  off <- off[rowSums(abs(off)) > 0, , drop = FALSE]
  expected <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  expected <- expected[rowSums(abs(expected)) > 0, ]
  key <- function(m) sort(paste(m[, 1], m[, 2], m[, 3]))
  expect_equal(nrow(off), 26L)
  expect_equal(key(off), key(expected))
})

test_that("no CGB edge joins voxels more than `window` apart on any axis", {
  skip_on_cran()
  fx <- cgb_fixture()
  for (win in 1:2) {
    g <- cgb_make_graph(fx$vec, window = win, spatial_sigma = 4, topk = 0L)
    from <- arrayInd(rep(g$mask_idx, diff(g$row_ptr)), fx$d3)
    to <- arrayInd(g$col_ind + 1L, fx$d3)
    expect_lte(max(abs(from - to)), win)
  }
})

test_that("cgb_make_graph() equals the brute-force documented graph", {
  skip_on_cran()
  fx <- cgb_fixture()
  for (win in 1:2) for (tk in c(0L, 16L)) {
    g <- cgb_make_graph(fx$vec, window = win, spatial_sigma = 4, topk = tk)
    ref <- cgb_ref_graph(fx$arr, seq_len(prod(fx$d3)), fx$nt, win, 4, fx$spacing, topk = tk)
    expect_equal(cgb_dense(g), ref, tolerance = 1e-9,
                 label = paste("graph, window", win, "topk", tk))
    expect_equal(cgb_duplicate_rows(g), 0L)
  }
})

test_that("cgb_make_graph() equals the documented graph for a masked, multi-run input", {
  skip_on_cran()
  set.seed(5)
  d3 <- c(9L, 9L, 7L)
  nt <- c(30L, 24L)
  gg <- expand.grid(x = 1:9, y = 1:9, z = 1:7)
  mask <- array(with(gg, (x - 5)^2 + (y - 5)^2 + (z - 4)^2 <= 9), d3)
  arr <- array(rnorm(prod(d3) * sum(nt)), c(d3, sum(nt))) +
    rep(rnorm(sum(nt)), each = prod(d3))
  runs <- list(
    DenseNeuroVec(arr[, , , 1:30], NeuroSpace(c(d3, 30L), spacing = c(2, 2, 2.5))),
    DenseNeuroVec(arr[, , , 31:54], NeuroSpace(c(d3, 24L), spacing = c(2, 2, 2.5)))
  )
  g <- cgb_make_graph(runs, mask = mask, window = 2L, spatial_sigma = 3, topk = 0L)
  ref <- cgb_ref_graph(arr, which(mask), cumsum(nt), 2, 3, c(2, 2, 2.5), topk = 0)
  expect_equal(cgb_dense(g), ref, tolerance = 1e-9)
})

test_that("cgb_smooth() output equals the documented graph applied to the data", {
  skip_on_cran()
  fx <- cgb_fixture()
  g <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 4)
  ref_w <- cgb_ref_graph(fx$arr, seq_len(prod(fx$d3)), fx$nt, 1, 4, fx$spacing, topk = 16)
  ref <- array(ref_w %*% matrix(fx$arr, prod(fx$d3), fx$nt), dim(fx$arr))
  expect_equal(as.array(cgb_smooth(fx$vec, g)), ref, tolerance = 1e-9)
})

test_that("unit time weights give the same graph as no time weights", {
  skip_on_cran()
  fx <- cgb_fixture(d3 = c(6L, 5L, 4L))
  for (tk in c(0L, 8L)) {
    g0 <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 3, topk = tk)
    g1 <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 3, topk = tk,
                         time_weights = rep(1, fx$nt))
    # weights of 1 with the implicit intercept are the ordinary Pearson r
    expect_equal(cgb_dense(g1), cgb_dense(g0), tolerance = 1e-8,
                 label = paste("unit-weight graph, topk", tk))
    expect_equal(cgb_duplicate_rows(g1), 0L, label = paste("rows with a repeated column, topk", tk))
    expect_lt(max(cgb_self_weight(g1)), 1e-9, label = paste("largest self weight, topk", tk))
    expect_equal(as.array(cgb_smooth(fx$vec, g1)), as.array(cgb_smooth(fx$vec, g0)),
                 tolerance = 1e-8)
  }
})

test_that("time weights and confounds give the weighted-residual correlation graph", {
  skip_on_cran()
  fx <- cgb_fixture(d3 = c(6L, 5L, 4L))
  set.seed(21)
  w <- runif(fx$nt)
  w[c(3, 7)] <- 0
  conf <- cbind(rnorm(fx$nt), seq_len(fx$nt))
  # independent reference: weighted least-squares residuals from stats::lm.wfit
  resid_fun <- function(k, x) {
    apply(x, 2, function(col) sqrt(w) * stats::lm.wfit(cbind(1, conf), col, w)$residuals)
  }
  for (tk in c(0L, 8L)) {
    g <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 3, topk = tk,
                        time_weights = w, confounds = conf)
    ref <- cgb_ref_graph(fx$arr, seq_len(prod(fx$d3)), fx$nt, 1, 3, fx$spacing,
                         topk = tk, resid_fun = resid_fun)
    expect_equal(cgb_dense(g), ref, tolerance = 1e-8, label = paste("nuisance graph, topk", tk))
    expect_equal(cgb_duplicate_rows(g), 0L)
  }
})

test_that("robust reweighting does not make a voxel its own neighbour", {
  skip_on_cran()
  fx <- cgb_fixture(d3 = c(6L, 5L, 4L))
  for (rb in c("huber", "tukey")) {
    g <- cgb_make_graph(fx$vec, window = 1L, spatial_sigma = 3, topk = 8L, robust = rb)
    expect_lt(max(cgb_self_weight(g)), 1e-9, label = paste("largest self weight,", rb))
    expect_equal(cgb_duplicate_rows(g), 0L, label = paste("rows with a repeated column,", rb))
    row_sums <- vapply(seq_along(g$mask_idx), function(i) {
      sum(g$val[(g$row_ptr[i] + 1L):g$row_ptr[i + 1L]])
    }, numeric(1))
    expect_equal(row_sums, rep(1, length(g$mask_idx)), tolerance = 1e-10)
  }
})
