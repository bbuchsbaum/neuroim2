library(testthat)

test_that("a signed scale draws only the colorbar arm that has supra-threshold data", {
  # Values reach -0.43 and +0.98; with a 0.5 threshold no voxel is drawn blue.
  vals <- c(seq(-0.43, 0.98, length.out = 200))
  sc <- neuroim2:::overlay_scale(vals, thresh = 0.5, ov_symmetric = TRUE)
  expect_true(sc$diverging)
  expect_false(sc$shown_lo)
  expect_true(sc$shown_hi)
  tokens <- neuroim2:::neuro_style_tokens("dark")
  cb <- neuroim2:::neuro_colorbar(sc$lim, sc$pal, thresh = 0.5, diverging = TRUE,
                                  skip = sc$skip, tokens = tokens,
                                  show_lo = sc$shown_lo, show_hi = sc$shown_hi)
  # The one-armed bar starts at the threshold and ends at the cap.
  expect_equal(min(cb$data$ymin), 0.5)
  expect_equal(max(cb$data$ymax), sc$lim[2])
  # Every bin shows the colour the overlay gives that value.
  mid <- (cb$data$ymin + cb$data$ymax) / 2
  pos <- neuroim2:::overlay_positions(mid, sc$lim, thresh = 0.5, diverging = TRUE, skip = sc$skip)
  expect_identical(toupper(cb$data$fill),
                   toupper(sc$pal[neuroim2:::palette_index(pos, length(sc$pal))]))

  # Both signs present: both arms stay.
  sc2 <- neuroim2:::overlay_scale(c(-0.9, 0.9, 0.1), thresh = 0.5)
  expect_true(sc2$shown_lo && sc2$shown_hi)
})

test_that("a two-armed bar leaves the sub-threshold interval empty and squeezes it", {
  sc <- neuroim2:::overlay_scale(c(-5, 5), thresh = 2)
  cb <- neuroim2:::neuro_colorbar(sc$lim, sc$pal, thresh = 2, diverging = TRUE,
                                  skip = sc$skip, tokens = neuroim2:::neuro_style_tokens("light"))
  mid <- (cb$data$ymin + cb$data$ymax) / 2
  # No colour is drawn for values no voxel can take ...
  expect_true(all(is.na(cb$data$fill[abs(mid) < 2])))
  expect_false(anyNA(cb$data$fill[abs(mid) >= 2 + 1e-9]))
  # ... and that interval takes 12% of the bar's length, each arm 44%.
  tr <- ggplot2::layer_scales(cb)$y$trans$transform
  len <- function(a, b) tr(b) - tr(a)
  total <- len(sc$lim[1], sc$lim[2])
  expect_equal(len(-2, 2) / total, 0.12, tolerance = 1e-6)
  expect_equal(len(2, sc$lim[2]) / total, 0.44, tolerance = 1e-6)
  # The inverse is exact, so ticks land on their values.
  inv <- ggplot2::layer_scales(cb)$y$trans$inverse
  v <- c(-5, -3, -2, -1, 0, 1.5, 2, 4.2)
  expect_equal(inv(tr(v)), v)
})

test_that("automatic slices are evenly spaced", {
  bg <- read_vol(system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2"))
  for (n in c(5L, 8L, 12L)) {
    z <- neuroim2:::default_slice_levels(bg, along = 3L, n = n)
    expect_length(unique(diff(z)), 1L)
  }
  expect_equal(neuroim2:::even_slice_levels(22, 35, 8, 48), 22:29 * 2 - 22)
  expect_true(all(neuroim2:::even_slice_levels(1, 48, 30, 48) <= 48))
  # Slices stay within half a step of the requested range.
  cases <- list(c(10, 12, 8, 50), c(5, 45.6, 4, 46), c(22, 35, 8, 48), c(3, 40, 12, 41))
  # When the rounded step would overshoot, the step is kept (ends covered)
  # and fewer slices are drawn, rather than bunching slices in the middle.
  z <- neuroim2:::even_slice_levels(18, 37, 12, 48)
  expect_lte(min(z), 19)
  expect_gte(max(z), 36)
  set.seed(11)
  rand <- replicate(3000, {
    dmax <- sample(10:120, 1); lo <- runif(1, 1, dmax); hi <- runif(1, lo, dmax)
    c(lo, hi, sample(1:16, 1), dmax)
  }, simplify = FALSE)
  cases <- c(cases, rand)
  for (cs in cases) {
    z <- neuroim2:::even_slice_levels(cs[1], cs[2], cs[3], cs[4])
    st <- if (length(z) > 1L) diff(z)[1] else 0
    expect_length(unique(diff(z)), min(1L, length(z) - 1L))
    tol <- (if (length(z) > 1L) st / 2 else 0.5) + 1e-9  # one slice: nearest voxel
    expect_true(all(z >= cs[1] - tol & z <= cs[2] + tol), info = paste(cs, collapse = ","))
    expect_true(all(z >= 1 & z <= cs[4]))
  }
})

test_that("a negative-only map keeps its magnitude on the cold arm", {
  vals <- c(seq(-5.8, -2, length.out = 50), rep(0, 50))
  sc <- neuroim2:::overlay_scale(vals, thresh = 2)
  expect_true(sc$diverging)
  expect_true(sc$shown_lo)
  expect_false(sc$shown_hi)
  pos <- neuroim2:::overlay_positions(c(-2.5, -5), sc$lim, thresh = 2, diverging = TRUE, skip = sc$skip)
  cols <- sc$pal[neuroim2:::palette_index(pos, length(sc$pal))]
  expect_false(identical(cols[1], cols[2]))   # magnitude is visible
  expect_true(all(pos < 0.5))                 # on the negative arm
  cb <- neuroim2:::neuro_colorbar(sc$lim, sc$pal, thresh = 2, diverging = TRUE, skip = sc$skip,
                                  tokens = neuroim2:::neuro_style_tokens("light"),
                                  show_lo = sc$shown_lo, show_hi = sc$shown_hi)
  expect_equal(max(cb$data$ymax), -2)
  expect_equal(min(cb$data$ymin), sc$lim[1])
})

test_that("a one-sided thresholded bar starts at the threshold", {
  sc <- neuroim2:::overlay_scale(seq(0, 6, length.out = 100), thresh = 2)
  expect_false(sc$diverging)
  tok <- neuroim2:::neuro_style_tokens("light")
  cb <- neuroim2:::neuro_colorbar(sc$lim, sc$pal, thresh = 2, diverging = FALSE, skip = sc$skip,
                                  tokens = tok, show_lo = sc$shown_lo, show_hi = sc$shown_hi)
  expect_equal(min(cb$data$ymin), 2)
  expect_false(anyNA(cb$data$fill))
  mid <- (cb$data$ymin + cb$data$ymax) / 2
  pos <- neuroim2:::overlay_positions(mid, sc$lim, thresh = 2, diverging = FALSE, skip = sc$skip)
  expect_identical(toupper(cb$data$fill), toupper(sc$pal[neuroim2:::palette_index(pos, length(sc$pal))]))
  b <- ggplot2::ggplot_build(cb)$layout$panel_params[[1]]$y$breaks
  expect_equal(range(b[is.finite(b)]), c(2, sc$lim[2]))

  # A sequential scale forced onto signed data keeps the lower part of the bar:
  # supra-threshold negatives exist and must not be hidden.
  sc2 <- neuroim2:::overlay_scale(c(-5, seq(0, 6, length.out = 50)), thresh = 2,
                                  ov_symmetric = FALSE)
  expect_true(sc2$shown_lo)
  cb2 <- neuroim2:::neuro_colorbar(sc2$lim, sc2$pal, thresh = 2, diverging = FALSE,
                                   skip = sc2$skip, tokens = tok,
                                   show_lo = sc2$shown_lo, show_hi = sc2$shown_hi)
  expect_lt(min(cb2$data$ymin), 2)
})

test_that("the key spells out both signs of a two-sided threshold", {
  skip_if_not_installed("patchwork")
  key <- neuroim2:::overlay_key(2, TRUE, "z", neuroim2:::neuro_style_tokens("report"))
  txt <- paste(grob_labels(key), collapse = " ")
  expect_match(txt, 'italic("z") <= -"2" ~ "or" ~ italic("z") >= "2"', fixed = TRUE)
})

test_that("plot_ortho draws its edge fades beneath the overlay", {
  bg <- read_vol(system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2"))
  ov <- bg; ov[] <- 0
  ov[24, 28, 10] <- 5
  tiles <- plot_ortho(bg, coord = c(24, 28, 10), overlay = ov, ov_thresh = 1,
                      assemble = FALSE)
  for (p in tiles[c("coronal", "sagittal")]) {
    custom <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomCustomAnn"), logical(1)))
    is_overlay <- vapply(p$layers[custom], function(l) {
      g <- l$geom_params$grob
      inherits(g, "rastergrob") && nrow(g$raster) > 2L && ncol(g$raster) > 2L
    }, logical(1))
    expect_true(any(is_overlay))
    # The overlay is the last image layer drawn.
    expect_identical(custom[is_overlay][[1L]], max(custom))
  }
})

test_that("ortho letters sit at the middle of their own side", {
  bg <- read_vol(system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2"))
  tiles <- plot_ortho(bg, assemble = FALSE)
  for (p in tiles) {
    lim <- p$coordinates$limits
    xy <- do.call(rbind, lapply(tile_text_data(p), function(d) {
      d[nchar(as.character(d$label)) == 1L, c("x", "y"), drop = FALSE]
    }))
    lr <- xy[abs(xy$x - mean(lim$x)) > 0.3 * diff(lim$x), ]
    expect_equal(nrow(lr), 2L)
    expect_true(all(abs(lr$y - mean(lim$y)) < 1e-9))
  }
})

test_that("outer margins shrink on a short README strip", {
  expect_equal(neuroim2:::figure_margin(c(10, 7.5)), 0.25)
  expect_lt(neuroim2:::figure_margin(c(7.5, 1.9)), 0.1)
  expect_gte(neuroim2:::figure_margin(c(2, 1)), 0.06)
})

test_that("cubic colour upsampling keeps the extent, the colours of flat regions, and no overshoot", {
  m <- matrix("#000000", 20, 30)
  m[6:15, 11:20] <- "#FFFFFF"
  r <- grDevices::as.raster(m)
  up <- neuroim2:::upsample_colour_raster(r, target = 120L)
  expect_equal(dim(up), c(80L, 120L))
  um <- as.matrix(up)
  expect_identical(toupper(um[1, 1]), "#000000FF")
  expect_identical(toupper(um[40, 60]), "#FFFFFFFF")
  rgb <- grDevices::col2rgb(as.vector(um))
  expect_true(all(rgb >= 0 & rgb <= 255))
  # Already fine rasters are left alone.
  big <- grDevices::as.raster(matrix("#808080", 400, 400))
  expect_identical(neuroim2:::upsample_colour_raster(big), big)
})

test_that("tile background data stay on the native voxel grid when upsampled for display", {
  bg <- read_vol(system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2"))
  tiles <- plot_overlay(bg, bg, zlevels = 24L, ov_thresh = 1e9, assemble = FALSE,
                        colorbar = FALSE)
  d <- ggplot2::ggplot_build(tiles[[1]])$data[[1]]
  expect_equal(nrow(d), prod(dim(bg)[1:2]))
  expect_s3_class(tiles[[1]]$layers[[1]]$geom, "GeomRaster")
})
