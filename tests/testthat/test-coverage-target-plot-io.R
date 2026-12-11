## Plot / IO coverage for uncommon exported plot_* options and error paths.
## Prefer exported APIs (plot_ortho / plot_montage / plot_checkerboard) so
## draw_plot_panel_grid is exercised via assemble=FALSE + draw=TRUE.

library(neuroim2)

if (!exists("make_vol", mode = "function")) {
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
# plot_ortho — assemble=FALSE + draw=TRUE hits draw_plot_panel_grid
# ---------------------------------------------------------------------------

test_that("plot_ortho draw+disassembled path and mm/error edges", {
  set.seed(101)
  vol <- make_vol(c(8L, 8L, 8L), spacing = c(2, 2, 2), origin = c(-7, -7, -7))
  ov <- DenseNeuroVol(as.array(vol) * 0.1, space(vol))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  panels <- plot_ortho(
    vol,
    overlay = ov,
    assemble = FALSE,
    draw = TRUE,
    title = "ortho",
    subtitle = "sub",
    caption = "cap",
    style = "dark",
    crop = FALSE,
    crosshair = FALSE,
    annotate = TRUE,
    ov_alpha_mode = "soft"
  )
  expect_type(panels, "list")
  expect_true(all(c("axial", "coronal", "sagittal") %in% names(panels)))

  # unit=mm outside the image
  expect_error(
    plot_ortho(vol, coord = c(999, 999, 999), unit = "mm", draw = FALSE),
    "outside|coord"
  )
  expect_error(
    plot_ortho(vol, coord = c(NA, 1, 1), draw = FALSE),
    "length-3|coord"
  )
})

# ---------------------------------------------------------------------------
# plot_montage — uncommon options and matrix / NeuroSlice list fallbacks
# ---------------------------------------------------------------------------

test_that("plot_montage report style, crop=FALSE, and NeuroSlice list input", {
  set.seed(102)
  vol <- make_vol(c(10L, 10L, 8L))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  p <- plot_montage(
    vol,
    zlevels = c(2L, 4L, 6L),
    ncol = 3L,
    style = "report",
    crop = FALSE,
    title = "montage",
    subtitle = "slices",
    caption = "cap",
    draw = TRUE
  )
  expect_true(inherits(p, c("neuro_fig", "patchwork", "ggplot", "gg")))

  # List of NeuroSlice objects
  slices <- lapply(c(2L, 5L), function(z) slice(vol, z, along = 3L))
  p2 <- plot_montage(slices, ncol = 2L, style = "light", draw = FALSE,
                     title = "slice-list")
  expect_true(inherits(p2, c("neuro_fig", "patchwork", "ggplot", "gg")))
})

test_that("plot_montage rejects invalid label_size / n_slices", {
  vol <- make_vol(c(6L, 6L, 6L))
  expect_error(plot_montage(vol, label_size = 0), "label_size")
  expect_error(plot_montage(vol, n_slices = 0), "n_slices")
})

# ---------------------------------------------------------------------------
# plot_checkerboard — draw_plot_panel_grid + uncommon args
# ---------------------------------------------------------------------------

test_that("plot_checkerboard assemble=FALSE draw=TRUE and validation", {
  set.seed(103)
  bg <- make_vol(c(8L, 8L, 8L))
  mv <- DenseNeuroVol(as.array(bg) + rnorm(length(as.array(bg)), sd = 0.2),
                      space(bg))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  panels <- plot_checkerboard(
    bg, mv,
    zlevels = c(3L, 5L),
    tile = 2L,
    assemble = FALSE,
    draw = TRUE,
    style = "dark",
    title = "check",
    subtitle = "board",
    caption = "cap",
    labels = c("fixed", "moving")
  )
  expect_type(panels, "list")
  expect_equal(length(panels), 2L)

  expect_error(plot_checkerboard(bg, mv, zlevels = 3L, tile = 0), "tile")
  expect_error(
    plot_checkerboard(bg, mv, zlevels = 3L, labels = c("a", "b", "c")),
    "labels"
  )
})
