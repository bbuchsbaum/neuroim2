context("plot_montage coverage")

library(neuroim2)

test_that("plot_montage produces a ggplot for a DenseNeuroVol", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(10L, 10L, 10L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  p <- plot_montage(vol)
  expect_s3_class(p, "gg")
})

test_that("plot_montage works with explicit zlevels", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(10L, 10L, 10L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  p <- plot_montage(vol, zlevels = c(2L, 5L, 8L))
  expect_s3_class(p, "gg")
})

test_that("plot_montage works with range='data'", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(10L, 10L, 10L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  p <- plot_montage(vol, range = "data")
  expect_s3_class(p, "gg")
})

test_that("plot_montage works with ncol and title/subtitle/caption", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(10L, 10L, 10L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  p <- plot_montage(vol, ncol = 3L, title = "T", subtitle = "S", caption = "C")
  expect_s3_class(p, "gg")
})

test_that("plot_montage works along different axes", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(10L, 10L, 10L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(1000), c(10, 10, 10)), sp)
  p1 <- plot_montage(vol, along = 1L, zlevels = c(3L, 6L))
  expect_s3_class(p1, "gg")
  p2 <- plot_montage(vol, along = 2L, zlevels = c(3L, 6L))
  expect_s3_class(p2, "gg")
})

test_that("plot_montage works with downsample > 1", {
  skip_if_not_installed("patchwork")
  sp <- NeuroSpace(c(20L, 20L, 20L), c(1, 1, 1))
  vol <- DenseNeuroVol(array(rnorm(8000), c(20, 20, 20)), sp)
  p <- plot_montage(vol, downsample = 2L, zlevels = c(5L, 10L))
  expect_s3_class(p, "gg")
})

# ---- argument validation (salvaged from PR #70) ----

test_that("plot_montage rejects invalid label_size and n_slices", {
  skip_if_not_installed("patchwork")
  vol <- make_vol(c(6L, 6L, 6L))
  expect_error(plot_montage(vol, label_size = 0), "label_size.*positive")
  expect_error(plot_montage(vol, n_slices = 0), "n_slices.*positive whole")
})

test_that("plot_checkerboard rejects labels that are not length 2", {
  bg <- make_vol(c(8L, 8L, 8L))
  expect_error(plot_checkerboard(bg, bg, zlevels = 3L, labels = c("a", "b", "c")),
               "labels.*length 2")
})
