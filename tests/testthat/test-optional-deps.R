library(testthat)
library(neuroim2)

# mmap, bigstatsr, RNiftyReg and patchwork are Suggests, so that neuroim2
# installs and loads where they are unavailable (webR). Every entry point that
# needs one must stop with an install message before doing any work, and
# everything else must keep working without them. A missing package is
# simulated by mocking .pkg_available(), the one place the checks consult; the
# same tests also run unmocked in a library that really lacks the packages.

hide <- function(pkgs, env = parent.frame()) {
  local_mocked_bindings(
    .pkg_available = function(pkg) {
      !(pkg %in% pkgs) && requireNamespace(pkg, quietly = TRUE)
    },
    .package = "neuroim2",
    .env = env
  )
}

expect_missing_pkg <- function(expr, pkg) {
  err <- expect_error(expr, class = "neuroim2_missing_package")
  msg <- conditionMessage(err)
  expect_match(msg, sprintf("Package .?%s.? is required", pkg))
  expect_match(msg, sprintf("install.packages(\"%s\")", pkg), fixed = TRUE)
  invisible(err)
}

vec_file <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
mask_file <- system.file("extdata", "global_mask2.nii.gz", package = "neuroim2")
anat_file <- system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2")

test_that(".pkg_available is what the helpers consult", {
  hide("mmap")
  expect_false(neuroim2:::.pkg_available("mmap"))
  expect_true(neuroim2:::.pkg_available("stats"))
  expect_missing_pkg(neuroim2:::.require_mmap(), "mmap")
})

test_that("each .require_* helper names its own package", {
  hide(c("mmap", "bigstatsr", "RNiftyReg", "patchwork"))
  expect_missing_pkg(neuroim2:::.require_mmap(), "mmap")
  expect_missing_pkg(neuroim2:::.require_bigstatsr(), "bigstatsr")
  expect_missing_pkg(neuroim2:::.require_rniftyreg(), "RNiftyReg")
  expect_missing_pkg(neuroim2:::.require_patchwork(), "patchwork")
  expect_match(conditionMessage(expect_error(neuroim2:::.require_patchwork())),
               "assemble = FALSE", fixed = TRUE)
})

test_that("ordinary reads do not need mmap", {
  ref_vec <- read_vec(vec_file)
  mask <- read_vol(mask_file) > 0
  ref_masked <- read_vec(vec_file, mask = mask)
  hide("mmap")
  expect_equal(as.array(read_vec(vec_file)), as.array(ref_vec))
  masked <- read_vec(vec_file, mask = mask)
  expect_s4_class(masked, "SparseNeuroVec")
  expect_equal(as.matrix(masked), as.matrix(ref_masked))
  fb <- read_vec(vec_file, mode = "filebacked")
  expect_equal(as.array(fb[, , , 1:2]), as.array(ref_vec[, , , 1:2]))
  expect_equal(as.array(read_vol(vec_file)), as.array(ref_vec[[1]]))
})

test_that("memory-mapped entry points stop with the mmap install message", {
  hide("mmap")
  expect_missing_pkg(read_vec(vec_file, mode = "mmap"), "mmap")
  expect_missing_pkg(MappedNeuroVec(vec_file), "mmap")
  meta <- neuroim2:::.read_volume_header(vec_file)
  expect_missing_pkg(neuroim2:::.getMMapMode("FLOAT"), "mmap")
  expect_missing_pkg(neuroim2:::.mmap_open(meta), "mmap")
  expect_missing_pkg(neuroim2:::read_mapped_series(meta, 1:3), "mmap")
  expect_missing_pkg(neuroim2:::read_mapped_data(meta, 1:3), "mmap")
})

test_that("a gzipped image is not inflated when mmap is unavailable", {
  gz <- tempfile(fileext = ".nii.gz")
  on.exit(unlink(gz), add = TRUE)
  write_vec(read_vec(vec_file), gz)
  before <- list.files(tempdir(), pattern = "^neuroim2-mmap-")
  hide("mmap")
  expect_missing_pkg(read_vec(gz, mode = "mmap"), "mmap")
  expect_setequal(list.files(tempdir(), pattern = "^neuroim2-mmap-"), before)
})

test_that("as_mmap stops before writing a file when mmap is unavailable", {
  vec <- read_vec(vec_file)
  sparse <- as.sparse(vec, vec[[1]] > 0)
  fb <- read_vec(vec_file, mode = "filebacked")
  out <- tempfile(fileext = ".nii")
  hide("mmap")
  expect_missing_pkg(as_mmap(vec, file = out), "mmap")
  expect_false(file.exists(out))
  expect_missing_pkg(as_mmap(sparse, file = out), "mmap")
  expect_false(file.exists(out))
  expect_missing_pkg(as_mmap(fb), "mmap")
})

test_that("BigNeuroVec entry points stop with the bigstatsr install message", {
  vec <- read_vec(vec_file)
  mask <- vec[[1]] > 0
  hide("bigstatsr")
  expect_missing_pkg(BigNeuroVec(vec@.Data, space(vec), mask), "bigstatsr")
  expect_missing_pkg(read_vec(vec_file, mask = mask, mode = "bigvec"), "bigstatsr")
})

test_that("BigNeuroVec validity requires an FBM in the data slot", {
  sp <- NeuroSpace(c(2, 2, 1, 2))
  mask <- LogicalNeuroVol(array(TRUE, c(2, 2, 1)), drop_dim(sp))
  expect_error(
    new("BigNeuroVec", space = sp, mask = mask,
        map = IndexLookupVol(space(mask), 1:4), data = matrix(0, 2, 4)),
    "FBM"
  )
})

test_that("BigNeuroVec still builds and reads when bigstatsr is installed", {
  skip_if_not_installed("bigstatsr")
  vec <- read_vec(vec_file)
  mask <- vec[[1]] > 0
  bv <- BigNeuroVec(vec@.Data, space(vec), mask)
  expect_true(validObject(bv))
  expect_true(inherits(bv@data, "FBM"))
  idx <- which(as.logical(mask))[1:5]
  expect_equal(series(bv, idx), series(vec, idx))
})

test_that("resampling an image stops with the RNiftyReg install message", {
  vol <- read_vol(vec_file)
  sp2 <- NeuroSpace(dim(vol) * 2L, spacing(vol) / 2, trans = trans(vol))
  hide("RNiftyReg")
  expect_missing_pkg(resample(vol, vol), "RNiftyReg")
  expect_missing_pkg(resample(vol, sp2), "RNiftyReg")
  expect_missing_pkg(resample_to(vol, sp2), "RNiftyReg")
  expect_missing_pkg(deoblique(vol), "RNiftyReg")
  cvol <- ClusteredNeuroVol(vol > 0, rep(1L, sum(vol > 0)))
  expect_missing_pkg(resample(cvol, sp2), "RNiftyReg")
  # Geometry alone needs no resampling engine.
  expect_s4_class(deoblique(space(vol)), "NeuroSpace")
})

test_that("assemble = FALSE returns plain ggplot panels without patchwork", {
  bg <- read_vol(anat_file)
  stat <- bg
  stat[] <- (bg[] > stats::quantile(bg[], 0.7)) * 3
  moving <- bg
  hide("patchwork")
  is_panels <- function(p) is.list(p) && length(p) > 0 &&
    all(vapply(p, inherits, logical(1), "ggplot"))
  expect_true(is_panels(plot_ortho(bg, assemble = FALSE)))
  expect_true(is_panels(plot_overlay(bg, stat, ov_thresh = 1, assemble = FALSE)))
  # The report style adds a key strip, itself a patchwork element.
  expect_true(is_panels(plot_overlay(bg, stat, ov_thresh = 1, style = "report",
                                     legend = TRUE, assemble = FALSE)))
  expect_true(is_panels(plot_checkerboard(bg, moving, legend = TRUE, assemble = FALSE)))
  expect_true(is_panels(plot_edge_overlay(bg, bg, moving, compute_edges = TRUE,
                                          legend = TRUE, assemble = FALSE)))
  # draw = TRUE with assemble = FALSE draws the panels with grid alone.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_true(is_panels(plot_ortho(bg, assemble = FALSE, draw = TRUE)))
})

test_that("assembled figures stop with the patchwork install message", {
  bg <- read_vol(anat_file)
  stat <- bg
  stat[] <- (bg[] > stats::quantile(bg[], 0.7)) * 3
  hide("patchwork")
  expect_missing_pkg(plot_ortho(bg), "patchwork")
  expect_missing_pkg(plot_overlay(bg, stat, ov_thresh = 1), "patchwork")
  expect_missing_pkg(plot_checkerboard(bg, bg), "patchwork")
  expect_missing_pkg(plot_edge_overlay(bg, bg, bg, compute_edges = TRUE), "patchwork")
  expect_missing_pkg(plot_montage(bg), "patchwork")
  expect_missing_pkg(plot(bg, stat), "patchwork")
  # The single-volume plot() method is plain ggplot2.
  expect_s3_class(plot(bg), "ggplot")
})

test_that("ncol is validated whether or not the figure is assembled", {
  bg <- read_vol(anat_file)
  stat <- bg
  stat[] <- (bg[] > stats::quantile(bg[], 0.7)) * 3
  hide("patchwork")
  for (bad in list(0L, 2.5, -1, NA_real_, c(2, 3), "2")) {
    expect_error(plot_overlay(bg, stat, ov_thresh = 1, ncol = bad, assemble = FALSE),
                 "`ncol`", info = format(bad))
    expect_error(plot_checkerboard(bg, bg, ncol = bad, assemble = FALSE),
                 "`ncol`", info = format(bad))
    expect_error(plot_edge_overlay(bg, bg, bg, compute_edges = TRUE, ncol = bad,
                                   assemble = FALSE), "`ncol`", info = format(bad))
    # Checked before the patchwork requirement, as without the package.
    expect_error(plot_overlay(bg, stat, ov_thresh = 1, ncol = bad), "`ncol`",
                 class = "rlang_error", info = format(bad))
  }
  expect_length(plot_overlay(bg, stat, ov_thresh = 1, zlevels = 20:23, ncol = 2,
                             assemble = FALSE), 4L)
})

test_that("plot() of two volumes points to plot_overlay when patchwork is missing", {
  bg <- read_vol(anat_file)
  stat <- bg
  stat[] <- (bg[] > stats::quantile(bg[], 0.7)) * 3
  hide("patchwork")
  err <- expect_missing_pkg(plot(bg, stat), "patchwork")
  msg <- conditionMessage(err)
  expect_match(msg, "plot_overlay", fixed = TRUE)
  expect_no_match(msg, "Pass `assemble = FALSE`", fixed = TRUE)
})
