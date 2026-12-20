# Audit 2026-12-20, RESAMPLE-5: cgb_smooth() must refuse a graph that does not
# belong to the image, and the compiled CGB routines must reject malformed
# arguments with an R error.
#
# Before the fix every call below either wrote outside the image buffer (a
# segfault, or garbage that killed the session at the next gc()) or read
# outside it. They are safe to run in-process only because the checks now
# stop them before any memory is touched.

cgb_small_vec <- function(d3, nt = 12L, seed = 1) {
  set.seed(seed)
  DenseNeuroVec(array(rnorm(prod(d3) * nt), c(d3, nt)),
                NeuroSpace(c(d3, nt), spacing = c(2, 2, 2)))
}

test_that("cgb_smooth() refuses a graph built for a different grid", {
  skip_on_cran()
  big <- cgb_small_vec(c(8L, 8L, 6L))
  small <- cgb_small_vec(c(4L, 4L, 4L))
  g_big <- cgb_make_graph(big, window = 1L, spatial_sigma = 2)
  g_small <- cgb_make_graph(small, window = 1L, spatial_sigma = 2)

  # graph larger than the image: used to write far outside the output buffer
  expect_error(cgb_smooth(small, g_big), "8 x 8 x 6.*4 x 4 x 4")
  # graph smaller than the image: used to smooth the wrong voxels silently
  expect_error(cgb_smooth(big, g_small), "4 x 4 x 4.*8 x 8 x 6")
  # same number of voxels, different shape
  reshaped <- cgb_small_vec(c(8L, 6L, 8L))
  expect_error(cgb_smooth(reshaped, g_big), "8 x 8 x 6.*8 x 6 x 8")
  # a volume goes through the same check
  expect_error(cgb_smooth(small[[1]], g_big), "8 x 8 x 6.*4 x 4 x 4")
  # leave-one-run-out helper
  expect_error(cgb_smooth_loro(list(small), list(g_big)), "8 x 8 x 6.*4 x 4 x 4")

  # the matching pairs still work
  expect_s4_class(cgb_smooth(small, g_small), "DenseNeuroVec")
  expect_s4_class(cgb_smooth(small[[1]], g_small), "NeuroVol")
})

test_that("cgb_smooth() refuses a graph whose arrays are inconsistent", {
  skip_on_cran()
  v <- cgb_small_vec(c(4L, 4L, 4L))
  g <- cgb_make_graph(v, window = 1L, spatial_sigma = 2)
  nvox <- 64L

  bad <- g
  bad$col_ind[5] <- nvox # 0-based, so the largest valid value is nvox - 1
  expect_error(cgb_smooth(v, bad), "col_ind")

  bad <- g
  bad$col_ind[5] <- -1L
  expect_error(cgb_smooth(v, bad), "col_ind")

  bad <- g
  bad$col_ind[5] <- NA_integer_
  expect_error(cgb_smooth(v, bad), "col_ind")

  bad <- g
  bad$mask_idx[2] <- nvox + 1L
  expect_error(cgb_smooth(v, bad), "mask_idx")

  bad <- g
  bad$mask_idx[2] <- 0L
  expect_error(cgb_smooth(v, bad), "mask_idx")

  bad <- g
  bad$row_ptr <- head(g$row_ptr, -1)
  expect_error(cgb_smooth(v, bad), "row_ptr")

  bad <- g
  bad$row_ptr[3] <- g$row_ptr[length(g$row_ptr)] + 100L
  expect_error(cgb_smooth(v, bad), "row_ptr")

  bad <- g
  bad$val <- head(g$val, -1)
  expect_error(cgb_smooth(v, bad), "val")

  # a graph without dims3d (hand-built) is still checked against the image
  bad <- g
  bad$dims3d <- NULL
  bad$mask_idx[2] <- nvox + 1L
  expect_error(cgb_smooth(v, bad), "mask_idx")
  ok <- g
  ok$dims3d <- NULL
  expect_equal(as.array(cgb_smooth(v, ok)), as.array(cgb_smooth(v, g)))
})

test_that("cgb_smooth() rejects bad passes and lambda with a clear message", {
  skip_on_cran()
  v <- cgb_small_vec(c(4L, 4L, 4L))
  g <- cgb_make_graph(v, window = 1L, spatial_sigma = 2)
  expect_error(cgb_smooth(v, g, passes = 0L), "passes")
  expect_error(cgb_smooth(v, g, passes = NA), "passes")
  expect_error(cgb_smooth(v, g, lambda = NA_real_), "lambda")
  expect_error(cgb_smooth(v, g, lambda = 1.5), "lambda")
})

test_that("apply_cgb_graph_cpp() raises R errors for malformed graphs", {
  skip_on_cran()
  a <- array(rnorm(8), c(2L, 2L, 2L))
  apply_graph <- function(row_ptr, col_ind, val, mask_idx, arr = a) {
    neuroim2:::apply_cgb_graph_cpp(arr, row_ptr, col_ind, val, mask_idx, 1L, 1)
  }
  expect_error(apply_graph(c(0L, 1L), 2000000000L, 1, 1L), "col_ind")
  expect_error(apply_graph(c(0L, 1L), NA_integer_, 1, 1L), "col_ind")
  expect_error(apply_graph(c(0L, 1L), 0L, 1, 2000000000L), "mask_idx")
  expect_error(apply_graph(c(0L, 1L), 0L, 1, NA_integer_), "mask_idx")
  expect_error(apply_graph(0L, 0L, 1, 1:8), "row_ptr")
  expect_error(apply_graph(c(0L, 500000000L), 0L, 1, 1L), "row_ptr")
  expect_error(apply_graph(c(1L, 0L), 0L, 1, 1L), "row_ptr")
  expect_error(apply_graph(c(0L, 1L), 0L, numeric(0), 1L), "val")
  expect_error(apply_graph(c(0L, 1L), 0L, 1, 1L, arr = matrix(rnorm(4), 2, 2)), "3D or 4D")
  expect_error(apply_graph(c(0L, 1L), 0L, 1, 1L, arr = rnorm(8)), "3D or 4D")
  # zero-length graph on a real image: nothing to do, input returned
  expect_equal(apply_graph(0L, integer(0), numeric(0), integer(0)), a)
  # a well-formed one-edge graph: voxel 1 takes the value of voxel 2
  out <- apply_graph(c(0L, 1L), 1L, 1, 1L)
  expect_equal(out[1], a[2])
  expect_equal(out[-1], a[-1])
})

test_that("the CGB graph builders raise R errors for malformed arguments", {
  skip_on_cran()
  set.seed(1)
  arr <- array(rnorm(64), c(2L, 2L, 2L, 8L))
  build <- function(arr = arr0, mask_idx = 1:8, run_ends = 8L, window = 1L, sigma = 2,
                    spacing = c(1, 1, 1), run_weights = numeric()) {
    neuroim2:::build_cgb_graph_cpp(arr, mask_idx, run_ends, window, sigma, spacing,
                                   0L, 2, 4L, -1L, run_weights, TRUE)
  }
  arr0 <- arr
  expect_error(build(mask_idx = 9L), "mask_idx")
  expect_error(build(mask_idx = 0L), "mask_idx")
  expect_error(build(mask_idx = 2000000000L), "mask_idx")
  expect_error(build(mask_idx = NA_integer_), "mask_idx")
  expect_error(build(run_ends = c(100000000L, 8L)), "run_ends")
  expect_error(build(run_ends = c(-5L, 8L)), "run_ends")
  expect_error(build(run_ends = NA_integer_), "run_ends")
  expect_error(build(run_ends = 7L), "run_ends")
  expect_error(build(run_ends = integer(0)), "run_ends")
  expect_error(build(spacing = 1), "spacing")
  expect_error(build(spacing = c(1, NA, 1)), "spacing")
  expect_error(build(window = NA_integer_), "window")
  expect_error(build(window = -1L), "window")
  expect_error(build(sigma = NA_real_), "spatial_sigma")
  expect_error(build(arr = array(0, c(2L, 2L, 2L))), "4D")
  expect_error(build(arr = as.numeric(1:64)), "4D")
  # an empty mask is a valid, empty graph
  g <- build(mask_idx = integer(0))
  expect_equal(g$row_ptr, 0L)
  expect_length(g$col_ind, 0L)
  # a window wider than the volume is the same as one that just covers it
  expect_equal(build(window = 50L), build(window = 1L))

  q <- list(matrix(1 / sqrt(8), 8, 1))
  sw <- list(rep(1, 8))
  build_nuis <- function(mask_idx = 1:8, run_ends = 8L, Q = q, sqrtw = sw, spacing = c(1, 1, 1)) {
    neuroim2:::build_cgb_graph_nuis_cpp(arr, mask_idx, run_ends, 1L, 2, spacing,
                                        0L, 2, 4L, -1L, numeric(), Q, sqrtw, TRUE)
  }
  expect_error(build_nuis(mask_idx = 2000000000L), "mask_idx")
  expect_error(build_nuis(mask_idx = NA_integer_), "mask_idx")
  expect_error(build_nuis(run_ends = c(-5L, 8L)), "run_ends")
  expect_error(build_nuis(spacing = c(1, 1)), "spacing")
  # projector with too few rows for its run, or weights of the wrong length
  expect_error(build_nuis(Q = list(matrix(1, 2, 1))), "Q_list")
  expect_error(build_nuis(sqrtw = list(1)), "sqrtw_list")
  expect_error(build_nuis(Q = list(q[[1]], q[[1]])), "Q_list")
  expect_type(build_nuis(), "list")
})
