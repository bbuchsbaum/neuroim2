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
  # 40,000 equal values within one 15 mm cell: the old scan made n^2 = 1.6e9
  # comparisons (several seconds even optimised); the bucket maximum makes it
  # linear. The margin is two orders of magnitude.
  prune <- get("prune_local_maxima_cpp", envir = asNamespace("neuroim2"))
  n <- 40000
  cs <- cbind(seq(0, 10, length.out = n), 0, 0)
  el <- system.time(res <- prune(cs, rep(1, n), 15))[["elapsed"]]
  expect_identical(res, seq_len(n))
  expect_lt(el, 1.5)
})
