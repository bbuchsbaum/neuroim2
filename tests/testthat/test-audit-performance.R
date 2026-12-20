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

# ---------------------------------------------------------------------------
# PERF-7: SparseNeuroVec(<4D array>, space, mask) copied each volume out
# separately. PERF-8: vectors() built an index matrix per element. PERF-9:
# sparse + sparse on one mask scattered both operands. VEC-17: sparse[,,,t]
# gathered every time point before keeping one.
# ---------------------------------------------------------------------------

make_sparse_case <- function(seed = 11, d = c(6L, 5L, 4L, 9L), p = 0.4) {
  set.seed(seed)
  arr <- array(stats::rnorm(prod(d)), d)
  arr[2, 2, 2, 3] <- NA
  m <- array(stats::runif(prod(d[1:3])) < p, d[1:3])
  m[1, 1, 1] <- TRUE
  list(arr = arr, mask = m, sp = NeuroSpace(d, c(2, 2, 3)))
}

test_that("SparseNeuroVec(<4D array>) stores the masked voxels of every volume", {
  cs <- make_sparse_case()
  d <- dim(cs$arr)
  idx <- which(cs$mask)
  ref <- vapply(seq_len(d[4]), function(t) as.vector(cs$arr[, , , t])[idx],
                numeric(length(idx)))
  ref <- t(matrix(ref, length(idx)))                     # time x voxels
  for (msk in list(cs$mask, as.vector(cs$mask),
                   LogicalNeuroVol(cs$mask, drop_dim(cs$sp)))) {
    sv <- SparseNeuroVec(cs$arr, cs$sp, msk)
    expect_identical(sv@data, ref)
    expect_identical(which(as.logical(sv@mask)), idx)
  }
  # Integer and logical arrays are stored as double, as before.
  ai <- array(as.integer(round(cs$arr * 10)), d)
  expect_identical(SparseNeuroVec(ai, cs$sp, cs$mask)@data, ref_int <- {
    r <- t(matrix(ai, prod(d[1:3]), d[4])[idx, , drop = FALSE]); storage.mode(r) <- "double"; r
  })
  al <- array(cs$arr > 0, d)
  expect_identical(SparseNeuroVec(al, cs$sp, cs$mask)@data,
                   { r <- t(matrix(al, prod(d[1:3]), d[4])[idx, , drop = FALSE]) + 0; r })
  # One volume.
  a1 <- cs$arr[, , , 1, drop = FALSE]
  sv1 <- SparseNeuroVec(a1, NeuroSpace(c(d[1:3], 1L), c(2, 2, 3)), cs$mask)
  expect_identical(sv1@data, matrix(as.vector(a1)[idx], 1))
})

test_that("vectors() returns each voxel's series for dense and sparse images", {
  cs <- make_sparse_case(12)
  d <- dim(cs$arr)
  dv <- DenseNeuroVec(cs$arr, cs$sp)
  sv <- SparseNeuroVec(cs$arr, cs$sp, cs$mask)
  vd <- vectors(dv)
  vs <- vectors(sv)
  nv <- prod(d[1:3])
  expect_length(vd, nv)
  expect_length(vs, nv)
  M <- matrix(cs$arr, nv, d[4])
  for (i in c(1L, 7L, 25L, nv, which(!cs$mask)[1:3])) {
    expect_identical(vd[[i]], M[i, ])
    expect_identical(vs[[i]], if (cs$mask[i]) M[i, ] else numeric(d[4]))
  }
  expect_identical(vd[c(2, 3)], list(M[2, ], M[3, ]))
  expect_error(vd[[nv + 1L]])
  expect_error(vs[[0L]])
  # Integer storage keeps its type.
  di <- DenseNeuroVec(array(1:prod(d), d), cs$sp)
  expect_identical(vectors(di)[[5]], as.integer(5L + (seq_len(d[4]) - 1L) * nv))
})

test_that("Arith on two SparseNeuroVecs with one mask equals the dense arithmetic", {
  cs <- make_sparse_case(13)
  arr2 <- array(stats::rnorm(length(cs$arr)), dim(cs$arr))
  arr2[3, 1, 1, 2] <- 0
  s1 <- SparseNeuroVec(cs$arr, cs$sp, cs$mask)
  s2 <- SparseNeuroVec(arr2, cs$sp, cs$mask)
  idx <- which(cs$mask)
  M1 <- matrix(cs$arr, ncol = dim(cs$arr)[4])[idx, ]
  M2 <- matrix(arr2, ncol = dim(cs$arr)[4])[idx, ]
  for (op in list(`+`, `-`, `*`, `/`, `^`, `%%`)) {
    r <- op(s1, s2)
    expect_s4_class(r, "SparseNeuroVec")
    expect_identical(which(as.logical(r@mask)), idx)
    expect_identical(r@data, t(op(M1, M2)))
  }
  r0 <- s1 - s1
  expect_identical(which(as.logical(r0@mask)), idx)       # x - x keeps the mask
  # Different masks still take the union.
  m2 <- cs$mask; m2[1, 1, 1] <- FALSE; m2[6, 5, 4] <- TRUE
  s3 <- SparseNeuroVec(arr2, cs$sp, m2)
  r3 <- s1 + s3
  expect_identical(which(as.logical(r3@mask)), sort(union(idx, which(m2))))
})

test_that("sparse[,,,t] equals the dense extraction", {
  cs <- make_sparse_case(14)
  sv <- SparseNeuroVec(cs$arr, cs$sp, cs$mask)
  dense <- cs$arr
  for (t in seq_len(dim(dense)[4])) dense[, , , t][!cs$mask] <- 0
  expect_identical(sv[, , , 3], dense[, , , 3])
  expect_identical(sv[, , , c(5, 2)], dense[, , , c(5, 2)])
  expect_identical(sv[2:4, 1:3, 2, 4, drop = FALSE], dense[2:4, 1:3, 2, 4, drop = FALSE])
  expect_identical(sv[, , 1, ], dense[, , 1, ])
  expect_identical(sv[1, 1, 1, ], dense[1, 1, 1, ])
})

# ---------------------------------------------------------------------------
# FILTER-12: laplace_enhance() built the M x M weight matrices of every level
# (about 37 KB per in-mask voxel). The reference outputs in
# fixtures/laplace_enhance_ref.rds were written by the matrix implementation
# (commit db1f2054) from the cases below, masked and unmasked:
#   out <- lapply(cs$args, function(a) list(
#     masked = as.array(do.call(laplace_enhance, c(list(cs$vol, cs$mask), a))),
#     full   = as.array(do.call(laplace_enhance, c(list(cs$vol), a)))))
# ---------------------------------------------------------------------------

laplace_cases <- function() {
  set.seed(42)
  d <- c(10L, 9L, 6L)
  g <- as.matrix(expand.grid(seq_len(d[1]), seq_len(d[2]), seq_len(d[3])))
  base <- 50 + 30 * (g[, 1] > 5) + 10 * sin(g[, 2] / 2) + 5 * g[, 3]
  arr <- array(base + stats::rnorm(prod(d), 0, 4), d)
  sp <- NeuroSpace(d, c(2, 2, 2.5))
  m <- array(FALSE, d); m[2:9, 2:8, 1:5] <- TRUE; m[5, 5, 3] <- FALSE
  list(vol = NeuroVol(arr, sp), mask = LogicalNeuroVol(m, sp),
       args = list(
         list(k = 1, use_normalization_free = TRUE),
         list(k = 2, use_normalization_free = TRUE),
         list(k = 3, use_normalization_free = TRUE),
         list(k = 1, use_normalization_free = FALSE),
         list(k = 2, use_normalization_free = FALSE),
         list(k = 3, use_normalization_free = FALSE),
         list(k = 2, h = 0.2, search_radius = 1, patch_size = 5),
         list(k = 2, h = 2, mapping_params = list(base = list(a = 5, width = 2),
                                                 detail1 = list(a = 3, width = 0.5)))))
}

test_that("laplace_enhance() reproduces the matrix implementation", {
  ref <- readRDS(test_path("fixtures", "laplace_enhance_ref.rds"))
  cs <- laplace_cases()
  for (i in seq_along(cs$args)) {
    a <- cs$args[[i]]
    got_m <- as.array(do.call(laplace_enhance, c(list(cs$vol, cs$mask), a)))
    got_f <- as.array(do.call(laplace_enhance, c(list(cs$vol), a)))
    expect_equal(got_m, ref[[i]]$masked, tolerance = 1e-12)
    expect_equal(got_f, ref[[i]]$full, tolerance = 1e-12)
    # Voxels outside the mask are returned unchanged.
    expect_identical(got_m[!as.logical(cs$mask)], as.array(cs$vol)[!as.logical(cs$mask)])
  }
})
