test_that("cgb graph builds and smooths basic runs", {
  skip_on_cran()
  set.seed(123)
  nx <- 8; ny <- 6; nz <- 4; nt1 <- 60; nt2 <- 45
  sp1 <- NeuroSpace(c(nx, ny, nz, nt1), spacing = c(2, 2, 2))
  sp2 <- NeuroSpace(c(nx, ny, nz, nt2), spacing = c(2, 2, 2))

  arr1 <- array(rnorm(nx * ny * nz * nt1, sd = 0.5), c(nx, ny, nz, nt1))
  arr2 <- array(rnorm(nx * ny * nz * nt2, sd = 0.5), c(nx, ny, nz, nt2))

  pat1 <- base::scale(rnorm(nt1))
  pat2 <- base::scale(rnorm(nt2))
  arr1[3:4, 3:4, 2:3, ] <- arr1[3:4, 3:4, 2:3, ] + rep(pat1, each = 8)
  arr2[3:4, 3:4, 2:3, ] <- arr2[3:4, 3:4, 2:3, ] + rep(pat2, each = 8)

  run1 <- DenseNeuroVec(arr1, sp1)
  run2 <- DenseNeuroVec(arr2, sp2)
  mask <- LogicalNeuroVol(array(TRUE, dim(drop_dim(sp1))), drop_dim(sp1))

  g <- cgb_make_graph(list(run1, run2),
                      mask = mask,
                      window = 1L,
                      spatial_sigma = 2,
                      corr_map = "power",
                      corr_param = 2,
                      topk = 10)

  expect_true(is.list(g))
  expect_equal(length(g$row_ptr), length(g$mask_idx) + 1L)
  expect_true(length(g$val) >= length(g$mask_idx))

  sample_rows <- sample.int(length(g$mask_idx), min(25L, length(g$mask_idx)))
  row_sums <- vapply(sample_rows, function(i) {
    rng <- (g$row_ptr[i] + 1L):g$row_ptr[i + 1L]
    sum(g$val[rng])
  }, numeric(1))
  expect_true(all(abs(row_sums - 1) < 1e-8))

  smoothed <- cgb_smooth(run1, g, passes = 1L, lambda = 1)
  expect_s4_class(smoothed, "DenseNeuroVec")
  expect_equal(dim(smoothed), dim(run1))
})

test_that("cgb graph supports time weights, confounds, and LORO", {
  skip_on_cran()
  set.seed(456)
  nx <- 6; ny <- 5; nz <- 4; nt1 <- 40; nt2 <- 32
  sp1 <- NeuroSpace(c(nx, ny, nz, nt1), spacing = c(2, 2, 2))
  sp2 <- NeuroSpace(c(nx, ny, nz, nt2), spacing = c(2, 2, 2))

  arr1 <- array(rnorm(nx * ny * nz * nt1), c(nx, ny, nz, nt1))
  arr2 <- array(rnorm(nx * ny * nz * nt2), c(nx, ny, nz, nt2))
  run1 <- DenseNeuroVec(arr1, sp1)
  run2 <- DenseNeuroVec(arr2, sp2)
  mask <- LogicalNeuroVol(array(TRUE, dim(drop_dim(sp1))), drop_dim(sp1))

  w1 <- make_time_weights(fd = abs(rnorm(nt1)))
  w2 <- make_time_weights(fd = abs(rnorm(nt2)))
  conf1 <- cbind(seq_len(nt1), as.numeric(base::scale(seq_len(nt1))))
  conf2 <- cbind(seq_len(nt2), as.numeric(base::scale(seq_len(nt2))))

  graphs <- cgb_make_graph(list(run1, run2),
                           mask = mask,
                           window = 1L,
                           spatial_sigma = 1.5,
                           corr_map = "power",
                           corr_param = 2,
                           time_weights = list(w1, w2),
                           confounds = list(conf1, conf2),
                           leave_one_out = TRUE,
                           robust = "huber",
                           robust_c = 1.5)

  expect_length(graphs, 2L)
  lapply(graphs, function(g) {
    expect_equal(length(g$row_ptr), length(g$mask_idx) + 1L)
    sample_rows <- sample.int(length(g$mask_idx), min(10L, length(g$mask_idx)))
    sums <- vapply(sample_rows, function(i) {
      rng <- (g$row_ptr[i] + 1L):g$row_ptr[i + 1L]
      sum(g$val[rng])
    }, numeric(1))
    expect_true(all(abs(sums - 1) < 1e-8))
    invisible()
  })

loro <- cgb_smooth_loro(list(run1, run2), graphs, passes = 1L, lambda = 0.8)
  expect_length(loro, 2L)
  expect_s4_class(loro[[1]], "DenseNeuroVec")
  expect_equal(dim(loro[[2]]), dim(run2))
})

test_that("cgb smoothing preserves voxels outside the mask", {
  skip_on_cran()
  set.seed(99)
  nx <- 5; ny <- 4; nz <- 3; nt <- 20
  sp <- NeuroSpace(c(nx, ny, nz, nt), spacing = c(2, 2, 2))
  arr <- array(rnorm(nx * ny * nz * nt), c(nx, ny, nz, nt))
  # Create a mask excluding a corner block
  mask_arr <- array(TRUE, dim(drop_dim(sp)))
  mask_arr[1:2, 1:2, 1:2] <- FALSE
  mask <- LogicalNeuroVol(mask_arr, drop_dim(sp))
  run <- DenseNeuroVec(arr, sp)

  g <- cgb_make_graph(run,
                      mask = mask,
                      window = 1L,
                      spatial_sigma = 1.5,
                      corr_map = "power",
                      corr_param = 2,
                      topk = 8)
  smoothed <- cgb_smooth(run, g, passes = 1L, lambda = 1)
  arr_out <- as.array(smoothed)
  arr_in <- as.array(run)
  expect_equal(arr_out[!mask_arr], arr_in[!mask_arr])
})

test_that("self-edge is retained even with tiny top-k", {
  skip_on_cran()
  set.seed(42)
  nx <- 4; ny <- 4; nz <- 3; nt <- 15
  sp <- NeuroSpace(c(nx, ny, nz, nt), spacing = c(2, 2, 2))
  run <- DenseNeuroVec(array(rnorm(nx * ny * nz * nt), c(nx, ny, nz, nt)), sp)
  mask <- LogicalNeuroVol(array(TRUE, c(nx, ny, nz)), drop_dim(sp))

  g <- cgb_make_graph(run,
                      mask = mask,
                      window = 1L,
                      spatial_sigma = 2,
                      corr_map = "power",
                      corr_param = 2,
                      topk = 1,
                      add_self = TRUE)

  center_idx <- g$mask_idx
  rp <- g$row_ptr
  for (i in seq_along(center_idx)) {
    cols <- g$col_ind[rp[i]:(rp[i + 1] - 1L)]
    expect_true((center_idx[i] - 1L) %in% cols)
  }
})

test_that("intercept-only confounds reproduce baseline smoothing", {
  skip_on_cran()
  set.seed(321)
  nx <- 4; ny <- 4; nz <- 3; nt <- 25
  sp <- NeuroSpace(c(nx, ny, nz, nt), spacing = c(2, 2, 2))
  run <- DenseNeuroVec(array(rnorm(nx * ny * nz * nt), c(nx, ny, nz, nt)), sp)
  mask <- LogicalNeuroVol(array(TRUE, c(nx, ny, nz)), drop_dim(sp))

  g_plain <- cgb_make_graph(run,
                            mask = mask,
                            window = 1L,
                            spatial_sigma = 1.5,
                            corr_map = "power",
                            corr_param = 2,
                            topk = 6,
                            add_self = TRUE)

  intercepts <- list(matrix(0, nrow = nt, ncol = 0))
  g_proj <- cgb_make_graph(run,
                           mask = mask,
                           window = 1L,
                           spatial_sigma = 1.5,
                           corr_map = "power",
                           corr_param = 2,
                           topk = 6,
                           add_self = TRUE,
                           confounds = intercepts)
  # Compare smoothing outputs rather than CSR internals (ties/top-k ordering
  # may lead to tiny structural differences with equivalent effect)
  s_plain <- cgb_smooth(run, g_plain, passes = 1L, lambda = 1)
  s_proj  <- cgb_smooth(run, g_proj,  passes = 1L, lambda = 1)
  diff <- as.array(s_plain) - as.array(s_proj)
  expect_lt(max(abs(diff)), 1e-6)
})

# ---- properties of cgb_filter() / cgb_smooth() (salvaged from PR #70) ----
# A CGB graph is row-stochastic with non-negative weights, so one pass of
# smoothing is a convex combination: out = W %*% x over the mask. The
# references below rebuild W from the CSR arrays in plain R.

cgb_W <- function(g) {
  n <- length(g$mask_idx)
  rows <- rep(seq_len(n), diff(g$row_ptr))
  cols <- match(g$col_ind + 1L, g$mask_idx)
  w <- matrix(0, n, n)
  for (e in seq_along(rows)) w[rows[e], cols[e]] <- w[rows[e], cols[e]] + g$val[e]
  w
}

cgb_prop_vec <- function(dim3 = c(5L, 4L, 3L), nt = 20L, seed = 1) {
  set.seed(seed)
  # a shared signal keeps pairwise correlations positive
  arr <- array(rnorm(prod(dim3) * nt), c(dim3, nt)) + rep(rnorm(nt), each = prod(dim3))
  DenseNeuroVec(arr, NeuroSpace(c(dim3, nt), spacing = c(2, 2, 2)))
}

cgb_masked <- function(x, mask_idx) {
  arr <- as.array(x)
  nt <- if (length(dim(arr)) == 4L) dim(arr)[4] else 1L
  matrix(arr, ncol = nt)[mask_idx, , drop = FALSE]
}

test_that("cgb_filter(window = NULL) uses the documented auto window and returns W x", {
  skip_on_cran()
  vec <- cgb_prop_vec(seed = 101)
  dim3 <- dim(vec)[1:3]
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  out <- cgb_filter(vec, mask = mask, spatial_sigma = 2, window = NULL,
                    topk = 0L, passes = 1L, lambda = 1, return_graph = TRUE)
  expect_named(out, c("result", "graph"))
  g <- out$graph
  W <- cgb_W(g)
  expect_true(all(g$val >= 0))
  expect_equal(rowSums(W), rep(1, nrow(W)), tolerance = 1e-10)

  # ceiling(2 * sigma / min(spacing)) = ceiling(2 * 2 / 2) = 2: every edge is
  # within 2 voxels on each axis and some edge reaches exactly 2
  ijk <- arrayInd(g$mask_idx, dim3)
  reach <- vapply(seq_along(g$mask_idx), function(i) {
    e <- (g$row_ptr[i] + 1L):g$row_ptr[i + 1L]
    nb <- arrayInd(g$col_ind[e] + 1L, dim3)
    max(abs(sweep(nb, 2, ijk[i, ])))
  }, numeric(1))
  expect_equal(max(reach), 2)

  X <- cgb_masked(vec, g$mask_idx)
  expect_equal(cgb_masked(out$result, g$mask_idx), W %*% X, tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("cgb_filter on a list of runs smooths every run with the pooled graph", {
  skip_on_cran()
  v1 <- cgb_prop_vec(nt = 18L, seed = 102)
  v2 <- cgb_prop_vec(nt = 22L, seed = 103)
  dim3 <- dim(v1)[1:3]
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  sm <- cgb_filter(list(v1, v2), mask = mask, spatial_sigma = 1.5,
                   window = 1L, topk = 6L, leave_one_out = FALSE)
  expect_length(sm, 2L)
  g <- cgb_make_graph(list(v1, v2), mask = mask, spatial_sigma = 1.5,
                      window = 1L, topk = 6L)
  W <- cgb_W(g)
  for (k in 1:2) {
    v <- list(v1, v2)[[k]]
    expect_equal(dim(sm[[k]]), dim(v))
    X <- cgb_masked(v, g$mask_idx)
    Y <- cgb_masked(sm[[k]], g$mask_idx)
    expect_equal(Y, W %*% X, tolerance = 1e-8, ignore_attr = TRUE)
    # convexity: each output lies within that frame's input range
    expect_true(all(sweep(Y, 2, apply(X, 2, min)) >= -1e-10))
    expect_true(all(sweep(Y, 2, apply(X, 2, max)) <= 1e-10))
  }
})

test_that("cgb_filter leave_one_out builds each run's graph from the other run only", {
  skip_on_cran()
  v1 <- cgb_prop_vec(nt = 16L, seed = 104)
  v2 <- cgb_prop_vec(nt = 20L, seed = 105)
  dim3 <- dim(v1)[1:3]
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  out <- cgb_filter(list(v1, v2), mask = mask, spatial_sigma = 1.5,
                    window = 1L, topk = 6L, leave_one_out = TRUE,
                    return_graph = TRUE, passes = 1L, lambda = 0.8)
  expect_named(out, c("result", "graph"))
  expect_length(out$result, 2L)

  # With two runs, run 1's graph uses only run 2's correlations and vice versa
  g_from2 <- cgb_make_graph(v2, mask = mask, spatial_sigma = 1.5, window = 1L, topk = 6L)
  g_from1 <- cgb_make_graph(v1, mask = mask, spatial_sigma = 1.5, window = 1L, topk = 6L)
  expect_equal(cgb_W(out$graph[[1]]), cgb_W(g_from2), tolerance = 1e-10)
  expect_equal(cgb_W(out$graph[[2]]), cgb_W(g_from1), tolerance = 1e-10)

  # lambda = 0.8 blends: out = 0.2 x + 0.8 W x
  W1 <- cgb_W(g_from2)
  X1 <- cgb_masked(v1, out$graph[[1]]$mask_idx)
  expect_equal(cgb_masked(out$result[[1]], out$graph[[1]]$mask_idx),
               0.2 * X1 + 0.8 * W1 %*% X1, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("cgb_filter corr_map controls which neighbours get weight", {
  skip_on_cran()
  vec <- cgb_prop_vec(nt = 24L, seed = 106)
  dim3 <- dim(vec)[1:3]
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  # "soft" with r0 near 1 gives every neighbour zero affinity: only the self
  # edge is left, so smoothing is the identity
  sm_soft <- cgb_filter(vec, mask = mask, spatial_sigma = 2, window = 1L,
                        corr_map = "soft", corr_param = 0.999, topk = 0L)
  expect_equal(as.array(sm_soft), as.array(vec), tolerance = 1e-8)

  # "exp" gives every in-window neighbour a positive affinity, so with topk = 0
  # each row has all 3x3x3 window voxels inside the grid (including itself)
  g_exp <- cgb_make_graph(vec, mask = mask, spatial_sigma = 2, window = 1L,
                          corr_map = "exp", corr_param = 0.8, topk = 0L)
  ijk <- arrayInd(g_exp$mask_idx, dim3)
  in_grid <- apply(ijk, 1, function(p) prod(pmin(p + 1, dim3) - pmax(p - 1, 1) + 1))
  expect_equal(as.numeric(diff(g_exp$row_ptr)), as.numeric(in_grid))
  expect_true(all(g_exp$val > 0))
})

test_that("cgb_smooth on a NeuroVol keeps constants and applies the blend", {
  skip_on_cran()
  vec <- cgb_prop_vec(nt = 18L, seed = 201)
  dim3 <- dim(vec)[1:3]
  sp3 <- make_space(dim3, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), sp3)
  g <- cgb_make_graph(vec, mask = mask, window = 1L, spatial_sigma = 1.5, topk = 6L)
  W <- cgb_W(g)

  const <- NeuroVol(array(3.25, dim3), sp3)
  expect_equal(as.array(cgb_smooth(const, g, passes = 2L, lambda = 0.7)),
               array(3.25, dim3), tolerance = 1e-10)

  set.seed(202)
  vol <- NeuroVol(array(rnorm(prod(dim3)), dim3), sp3)
  sm <- cgb_smooth(vol, g, passes = 1L, lambda = 0.7)
  expect_s4_class(sm, "NeuroVol")
  x <- as.vector(as.array(vol))[g$mask_idx]
  expect_equal(as.vector(as.array(sm))[g$mask_idx],
               as.vector(0.3 * x + 0.7 * W %*% x), tolerance = 1e-8)
})

# ---- validation, make_time_weights, prepare_confounds (salvaged from PR #70) ----

test_that("cgb_filter errors on empty list, non-NeuroVec, bad mask", {
  skip_on_cran()
  set.seed(105)
  dim3 <- c(5L, 4L, 3L)
  vec <- make_vec(dim3, ntime = 15L, spacing = c(2, 2, 2))

  expect_error(cgb_filter(list()), regexp = "non-empty list|NeuroVec")
  expect_error(cgb_filter(list(vec, matrix(1:4, 2, 2))),
               regexp = "NeuroVec")
  expect_error(
    cgb_filter(vec, mask = "not-a-mask", spatial_sigma = 1, window = 1L, topk = 4L),
    regexp = "mask"
  )
})

test_that("cgb_smooth validates passes, lambda, graph, and input class", {
  skip_on_cran()
  set.seed(202)
  dim3 <- c(5L, 4L, 3L)
  vec <- make_vec(dim3, ntime = 15L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))
  g <- cgb_make_graph(vec, mask = mask, window = 1L, spatial_sigma = 1.5, topk = 4L)

  expect_error(cgb_smooth(vec, g, passes = 0L), regexp = "passes")
  expect_error(cgb_smooth(vec, g, lambda = -0.1), regexp = "lambda")
  expect_error(cgb_smooth(vec, g, lambda = 1.5), regexp = "lambda")
  expect_error(cgb_smooth(vec, list(a = 1)), regexp = "Graph|cgb_make_graph")
  expect_error(cgb_smooth(list(1, 2, 3), g), regexp = "NeuroVol|NeuroVec")
})

# ---------------------------------------------------------------------------
# make_time_weights
# ---------------------------------------------------------------------------

test_that("make_time_weights combines fd/dvars/spike with min and prod", {
  set.seed(301)
  n <- 30L
  fd <- abs(rnorm(n, mean = 0.3, sd = 0.2))
  dvars <- abs(rnorm(n, mean = 1, sd = 0.5))
  spike <- abs(rnorm(n, mean = 0, sd = 1))

  w_min <- make_time_weights(fd = fd, dvars = dvars, spike = spike, combine = "min")
  w_prod <- make_time_weights(fd = fd, dvars = dvars, spike = spike, combine = "prod")

  expect_length(w_min, n)
  expect_length(w_prod, n)
  expect_true(all(w_min >= 0 & w_min <= 1))
  expect_true(all(w_prod >= 0 & w_prod <= 1))
  # product of three weights in [0,1] is <= each min-combined weight
  expect_true(all(w_prod <= w_min + 1e-12))
  # high FD should down-weight
  fd_hi <- fd
  fd_hi[5] <- 5
  w_hi <- make_time_weights(fd = fd_hi, dvars = dvars, spike = spike, combine = "min")
  expect_lt(w_hi[5], w_min[5])
})

test_that("make_time_weights errors without series or on length mismatch", {
  expect_error(make_time_weights(), regexp = "fd|dvars|spike")
  expect_error(
    make_time_weights(fd = rnorm(10), dvars = rnorm(8)),
    regexp = "length"
  )
})

test_that("make_time_weights handles NA and non-finite values", {
  set.seed(302)
  n <- 20L
  # All-NA fd -> unit FD weights; dvars drives the result
  dvars <- abs(rnorm(n, sd = 0.3))
  w_na_fd <- make_time_weights(fd = rep(NA_real_, n), dvars = dvars, combine = "min")
  expect_length(w_na_fd, n)
  expect_true(all(is.finite(w_na_fd)))
  expect_true(all(w_na_fd >= 0 & w_na_fd <= 1))

  # Non-finite FD replaced with threshold (mild effect), Inf spike handled
  fd <- abs(rnorm(n, mean = 0.2, sd = 0.05))
  fd[3] <- Inf
  fd[4] <- NaN
  spike <- rnorm(n)
  spike[7] <- Inf
  spike[8] <- -Inf
  w <- make_time_weights(fd = fd, spike = spike, combine = "prod")
  expect_length(w, n)
  expect_true(all(is.finite(w)))
  expect_true(all(w >= 0 & w <= 1))

  # Constant dvars -> scale produces non-finite z; still valid weights
  w_const <- make_time_weights(dvars = rep(1, n), combine = "min")
  expect_true(all(is.finite(w_const)))
  expect_true(all(w_const >= 0 & w_const <= 1))
})

# ---------------------------------------------------------------------------
# prepare_confounds
# ---------------------------------------------------------------------------

test_that("prepare_confounds single matrix reused across equal-length runs", {
  set.seed(401)
  T <- 20L
  mat <- cbind(seq_len(T), rnorm(T))
  # Length-1 list is reused for every run (documented single-matrix reuse path)
  prep <- prepare_confounds(list(mat), run_lengths = c(T, T),
                            include_intercept = TRUE, scale_cols = FALSE)

  expect_named(prep, c("Q_list", "sqrtw_list"))
  expect_length(prep$Q_list, 2L)
  expect_length(prep$sqrtw_list, 2L)
  expect_equal(nrow(prep$Q_list[[1]]), T)
  expect_equal(nrow(prep$Q_list[[2]]), T)
  # intercept + 2 confound cols (rank may drop if collinear, but >= 1)
  expect_gte(ncol(prep$Q_list[[1]]), 1L)
  expect_equal(length(prep$sqrtw_list[[1]]), T)
  expect_equal(prep$sqrtw_list[[1]], rep(1, T))
})

test_that("prepare_confounds NULL confounds, scale_cols, no intercept", {
  set.seed(402)
  rl <- c(15L, 18L)
  # NULL confounds with run_lengths only (intercept projector)
  prep_null <- prepare_confounds(NULL, run_lengths = rl, include_intercept = TRUE)
  expect_length(prep_null$Q_list, 2L)
  expect_equal(ncol(prep_null$Q_list[[1]]), 1L)
  expect_equal(nrow(prep_null$Q_list[[1]]), 15L)
  expect_equal(nrow(prep_null$Q_list[[2]]), 18L)

  # include_intercept = FALSE with NULL confounds -> zero-column Q
  prep_none <- prepare_confounds(NULL, run_lengths = rl, include_intercept = FALSE)
  expect_equal(ncol(prep_none$Q_list[[1]]), 0L)
  expect_equal(nrow(prep_none$Q_list[[1]]), 15L)

  # scale_cols = TRUE on real confounds
  conf <- list(
    cbind(rnorm(15), rnorm(15)),
    cbind(rnorm(18), rnorm(18))
  )
  tw <- list(runif(15), runif(18))
  prep_sc <- prepare_confounds(conf, time_weights = tw, run_lengths = rl,
                               include_intercept = FALSE, scale_cols = TRUE)
  expect_equal(nrow(prep_sc$Q_list[[1]]), 15L)
  expect_gte(ncol(prep_sc$Q_list[[1]]), 1L)
  expect_true(all(prep_sc$sqrtw_list[[1]] >= 0))
  expect_equal(length(prep_sc$sqrtw_list[[2]]), 18L)
})

test_that("prepare_confounds length mismatch errors", {
  T <- 12L
  mat <- matrix(rnorm(T * 2), T, 2)

  expect_error(prepare_confounds(mat), regexp = "run_lengths")
  expect_error(
    prepare_confounds(list(mat), run_lengths = c(T, T + 1L)),
    regexp = "rows|length"
  )
  expect_error(
    prepare_confounds(list(mat, mat), run_lengths = c(T, T),
                      time_weights = list(runif(T), runif(T - 1L))),
    regexp = "time_weights|length"
  )
  # Bare vector is not allowed when there is more than one run
  expect_error(
    prepare_confounds(list(mat, mat), run_lengths = c(T, T),
                      time_weights = runif(T)),
    regexp = "time_weights"
  )
  expect_error(
    prepare_confounds(list(mat, mat, mat), run_lengths = c(T, T)),
    regexp = "confounds|length"
  )
})
