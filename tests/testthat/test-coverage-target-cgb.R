## Coverage targets for exported CGB / nuisance APIs
## (cgb_filter, cgb_smooth NeuroVol path, make_time_weights, prepare_confounds)

library(neuroim2)

# Helpers are auto-loaded under test_check(); source for standalone test_file().
if (!exists("make_vec", mode = "function")) {
  helper <- local({
    candidates <- c(
      "helper-neuroim2.R",
      file.path("tests", "testthat", "helper-neuroim2.R")
    )
    hit <- candidates[file.exists(candidates)][1]
    if (is.na(hit)) stop("Cannot find helper-neuroim2.R")
    hit
  })
  source(helper, local = FALSE)
}

# ---------------------------------------------------------------------------
# cgb_filter
# ---------------------------------------------------------------------------

test_that("cgb_filter single NeuroVec with auto window and return_graph", {
  skip_on_cran()
  set.seed(101)
  dim3 <- c(5L, 4L, 3L)
  vec <- make_vec(dim3, ntime = 20L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  out <- cgb_filter(vec, mask = mask, spatial_sigma = 2, window = NULL,
                    topk = 8L, passes = 1L, lambda = 1,
                    return_graph = TRUE)

  expect_type(out, "list")
  expect_named(out, c("result", "graph"))
  expect_s4_class(out$result, "DenseNeuroVec")
  expect_equal(dim(out$result), dim(vec))
  expect_true(is.list(out$graph))
  expect_true(all(c("row_ptr", "col_ind", "val", "mask_idx") %in% names(out$graph)))
  expect_equal(length(out$graph$row_ptr), length(out$graph$mask_idx) + 1L)
  # Auto window from spatial_sigma/spacing should be >= 1
  expect_gte(length(out$graph$val), length(out$graph$mask_idx))
})

test_that("cgb_filter list of runs without LORO returns list of smoothed vecs", {
  skip_on_cran()
  set.seed(102)
  dim3 <- c(5L, 4L, 3L)
  v1 <- make_vec(dim3, ntime = 18L, spacing = c(2, 2, 2))
  v2 <- make_vec(dim3, ntime = 22L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  sm <- cgb_filter(list(v1, v2), mask = mask, spatial_sigma = 1.5,
                   window = 1L, topk = 6L, leave_one_out = FALSE)

  expect_type(sm, "list")
  expect_length(sm, 2L)
  expect_s4_class(sm[[1]], "DenseNeuroVec")
  expect_s4_class(sm[[2]], "DenseNeuroVec")
  expect_equal(dim(sm[[1]]), dim(v1))
  expect_equal(dim(sm[[2]]), dim(v2))
})

test_that("cgb_filter leave_one_out + return_graph on two runs", {
  skip_on_cran()
  set.seed(103)
  dim3 <- c(5L, 4L, 3L)
  v1 <- make_vec(dim3, ntime = 16L, spacing = c(2, 2, 2))
  v2 <- make_vec(dim3, ntime = 20L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  out <- cgb_filter(list(v1, v2), mask = mask, spatial_sigma = 1.5,
                    window = 1L, topk = 6L,
                    leave_one_out = TRUE, return_graph = TRUE,
                    passes = 1L, lambda = 0.8)

  expect_named(out, c("result", "graph"))
  expect_length(out$result, 2L)
  expect_length(out$graph, 2L)
  expect_s4_class(out$result[[1]], "DenseNeuroVec")
  expect_equal(dim(out$result[[2]]), dim(v2))
  expect_true(all(c("row_ptr", "col_ind", "val", "mask_idx") %in% names(out$graph[[1]])))
})

test_that("cgb_filter corr_map exp and soft produce valid smoothed output", {
  skip_on_cran()
  set.seed(104)
  dim3 <- c(5L, 4L, 3L)
  vec <- make_vec(dim3, ntime = 24L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  sm_exp <- cgb_filter(vec, mask = mask, spatial_sigma = 2, window = 1L,
                       corr_map = "exp", corr_param = 0.8, topk = 8L)
  sm_soft <- cgb_filter(vec, mask = mask, spatial_sigma = 2, window = 1L,
                        corr_map = "soft", corr_param = 0.1, topk = 8L)

  expect_s4_class(sm_exp, "DenseNeuroVec")
  expect_s4_class(sm_soft, "DenseNeuroVec")
  expect_equal(dim(sm_exp), dim(vec))
  expect_equal(dim(sm_soft), dim(vec))
  expect_true(all(is.finite(as.array(sm_exp))))
  expect_true(all(is.finite(as.array(sm_soft))))
  # Different affinity maps should generally change the smoothed values
  expect_gt(max(abs(as.array(sm_exp) - as.array(sm_soft))), 0)
})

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

# ---------------------------------------------------------------------------
# cgb_smooth
# ---------------------------------------------------------------------------

test_that("cgb_smooth NeuroVol (3D) path returns NeuroVol", {
  skip_on_cran()
  set.seed(201)
  dim3 <- c(5L, 4L, 3L)
  vec <- make_vec(dim3, ntime = 18L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))
  g <- cgb_make_graph(vec, mask = mask, window = 1L, spatial_sigma = 1.5,
                      topk = 6L)

  vol <- NeuroVol(array(rnorm(prod(dim3)), dim3), make_space(dim3, spacing = c(2, 2, 2)))
  sm <- cgb_smooth(vol, g, passes = 1L, lambda = 0.7)

  expect_s4_class(sm, "NeuroVol")
  expect_equal(dim(sm), dim3)
  expect_true(all(is.finite(as.array(sm))))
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
