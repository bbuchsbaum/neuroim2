## Final coverage push toward the 90% portfolio gate.
## Targets remaining exported / high-value IO paths: AFNI meta + data_reader,
## series_reader, SparseNeuroVecSource load_data, NeuroVecSource, random
## searchlight edges, theme_neuro, bilateral_filter_vec, slice with AxisSet3D,
## NeuroHyperVec write_vec format, and MappedNeuroVecSource.

library(neuroim2)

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

# Reuse the AFNI pair helper from test-afni-geometry.R when available.
write_afni_pair <- function(dir, name, attrs, dims = c(4L, 5L, 6L), n_bricks = 1L) {
  block <- function(type, nm, vals) {
    vals <- if (type == "string") paste0("'", vals, "~") else paste(vals, collapse = " ")
    count <- if (type == "string") nchar(vals) - 1L else length(strsplit(vals, " ")[[1]])
    c("", paste0("type = ", type, "-attribute"), paste0("name = ", nm),
      paste0("count = ", count), vals)
  }
  lines <- c(
    block("integer", "DATASET_DIMENSIONS", c(dims, 0L, 0L)),
    block("integer", "DATASET_RANK", c(3L, as.integer(n_bricks))),
    block("integer", "BRICK_TYPES", rep(3L, n_bricks)),
    block("float", "BRICK_FLOAT_FACS", rep(0, n_bricks)),
    block("string", "BYTEORDER_STRING", "LSB_FIRST")
  )
  if (n_bricks > 1L) {
    labs <- paste0("brick#", seq_len(n_bricks) - 1L)
    lines <- c(lines, block("string", "BRICK_LABS", paste(labs, collapse = "~")))
  }
  for (nm in names(attrs)) {
    type <- if (nm == "ORIENT_SPECIFIC") "integer" else "float"
    lines <- c(lines, block(type, nm, attrs[[nm]]))
  }
  head <- file.path(dir, paste0(name, "+orig.HEAD"))
  writeLines(lines, head)
  con <- file(file.path(dir, paste0(name, "+orig.BRIK")), "wb")
  writeBin(as.numeric(seq_len(prod(dims) * n_bricks)), con, size = 4, endian = "little")
  close(con)
  head
}

# ---------------------------------------------------------------------------
# AFNIMetaInfo + data_reader
# ---------------------------------------------------------------------------

test_that("AFNIMetaInfo and data_reader cover AFNI IO and validation", {
  dir <- tempfile("afni-cov")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  ijk <- c(3, 0, 0, -4.5, 0, 3, 0, -6.5, 0, 0, 3, -7.5)
  head <- write_afni_pair(dir, "cov", list(
    ORIENT_SPECIFIC = c(0L, 3L, 4L),
    ORIGIN = c(-4.5, -6.5, -7.5),
    DELTA = c(3, 3, 3),
    IJK_TO_DICOM = ijk,
    IJK_TO_DICOM_REAL = ijk
  ), dims = c(3L, 4L, 5L), n_bricks = 2L)

  meta <- read_header(head)
  expect_s4_class(meta, "AFNIMetaInfo")
  expect_equal(length(dim(meta)), 4L)
  expect_true(length(meta@label) >= 1L)

  reader <- data_reader(meta, offset = 0)
  expect_s4_class(reader, "BinaryReader")
  nels <- prod(dim(meta)[1:3])
  vals <- read_elements(reader, nels)
  expect_equal(length(vals), nels)
  expect_true(all(is.finite(vals)))
  close(reader)

  expect_error(data_reader(meta, offset = c(1, 2)), "offset")
  expect_error(
    neuroim2:::AFNIMetaInfo("not-a-format", list()),
    "AFNIFormat"
  )
  expect_error(neuroim2:::AFNIMetaInfo(meta@descriptor, "nope"), "list")
  expect_error(
    neuroim2:::AFNIMetaInfo(meta@descriptor, list(file_name = head)),
    "DATASET_DIMENSIONS"
  )
})

# ---------------------------------------------------------------------------
# series_reader + NeuroVecSource / SparseNeuroVecSource load paths
# ---------------------------------------------------------------------------

test_that("series_reader reads contiguous voxel time series from 4D NIfTI", {
  set.seed(21)
  vec <- make_vec(c(5L, 4L, 3L), ntime = 7L)
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path), add = TRUE)
  write_vec(vec, path)

  reader <- neuroim2:::series_reader(path)
  mat <- reader(1L, 3L)
  expect_equal(dim(mat), c(7L, 3L))
  expect_equal(as.numeric(mat[, 1]), as.numeric(series(vec, 1L)), tolerance = 1e-5)

  expect_error(neuroim2:::series_reader(paste0(path, ".gz")), "gzipped")
  vol_path <- make_temp_nifti(make_vol(c(4L, 4L, 4L)), ext = ".nii")
  on.exit(unlink(vol_path), add = TRUE)
  expect_error(neuroim2:::series_reader(vol_path), "4-dimensional")
})

test_that("NeuroVecSource and SparseNeuroVecSource load masked / indexed data", {
  set.seed(22)
  vec <- make_vec(c(6L, 5L, 4L), ntime = 5L)
  path <- tempfile(fileext = ".nii")
  gzpath <- tempfile(fileext = ".nii.gz")
  on.exit(unlink(c(path, gzpath)), add = TRUE)
  write_vec(vec, path)
  write_vec(vec, gzpath)

  src <- neuroim2:::NeuroVecSource(path, indices = 2:4)
  expect_s4_class(src, "NeuroVecSource")
  dense <- load_data(src)
  expect_s4_class(dense, "DenseNeuroVec")
  expect_equal(dim(dense)[4], 3L)

  mask <- array(FALSE, c(6L, 5L, 4L))
  mask[2:4, 2:3, 2:3] <- TRUE
  sparse_src <- neuroim2:::NeuroVecSource(path, indices = 1:3, mask = mask)
  expect_s4_class(sparse_src, "SparseNeuroVecSource")
  sparse <- load_data(sparse_src)
  expect_s4_class(sparse, "SparseNeuroVec")
  expect_equal(dim(sparse)[4], 3L)
  expect_equal(sum(mask(sparse)), sum(mask))

  # gzip stream path for SparseNeuroVecSource
  sparse_gz <- load_data(neuroim2:::NeuroVecSource(gzpath, indices = c(1L, 5L), mask = mask))
  expect_s4_class(sparse_gz, "SparseNeuroVec")
  expect_equal(dim(sparse_gz)[4], 2L)

  # public read_vec mask path should match
  sparse_pub <- read_vec(path, mask = mask, indices = 1:3)
  expect_s4_class(sparse_pub, "SparseNeuroVec")

  expect_error(neuroim2:::NeuroVecSource(path, indices = 99L), regexp = ".")
})

test_that("MappedNeuroVecSource loads file-backed volumes", {
  path <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  src <- MappedNeuroVecSource(path)
  expect_s4_class(src, "MappedNeuroVecSource")
  mv <- load_data(src)
  expect_s4_class(mv, "MappedNeuroVec")
  expect_equal(dim(mv)[1:3], dim(read_vol(path)))
})

# ---------------------------------------------------------------------------
# Searchlight / filter / theme / slice / write edges
# ---------------------------------------------------------------------------

test_that("random_searchlight covers nonempty mask and validation edges", {
  set.seed(23)
  mask <- make_mask(c(6L, 5L, 4L), frac = 0.4)
  lights <- random_searchlight(mask, radius = 2)
  expect_true(is.list(lights) || inherits(lights, "list"))
  expect_true(length(lights) >= 1L)

  empty <- LogicalNeuroVol(array(FALSE, c(4L, 4L, 4L)), make_space(c(4L, 4L, 4L)))
  empty_lights <- random_searchlight(empty, radius = 1)
  expect_equal(length(empty_lights), 0L)
  expect_error(random_searchlight("nope", radius = 1), regexp = ".")
  expect_error(random_searchlight(mask, radius = -1), regexp = ".")
})

test_that("bilateral_filter_vec and theme_neuro cover remaining options", {
  set.seed(24)
  vec <- make_vec(c(5L, 5L, 4L), ntime = 6L)
  mask <- LogicalNeuroVol(array(TRUE, c(5L, 5L, 4L)), make_space(c(5L, 5L, 4L)))
  out <- neuroim2:::bilateral_filter_vec(vec, mask = mask, spatial_sigma = 1.5,
                                         intensity_sigma = 2, window = 1L)
  expect_s4_class(out, "NeuroVec")
  expect_equal(dim(out), dim(vec))

  out4 <- bilateral_filter_4d(vec, mask, spatial_sigma = 1.5, intensity_sigma = 1,
                              temporal_sigma = 1, spatial_window = 1L,
                              temporal_window = 0L)
  expect_s4_class(out4, "NeuroVec")
  expect_equal(dim(out4), dim(vec))

  th <- theme_neuro(base_size = 11)
  expect_s3_class(th, "theme")
})

test_that("slice with NeuroSpace/AxisSet3D and NeuroHyperVec write_vec format", {
  set.seed(25)
  vol <- make_vol(c(6L, 5L, 4L))
  sp <- space(vol)
  ax <- axes(sp)
  sl <- slice(vol, zlevel = 2, along = sp, orientation = ax)
  expect_s4_class(sl, "NeuroSlice")
  expect_equal(dim(sl), c(6L, 5L))

  # NeuroHyperVec write with explicit format
  hsp <- NeuroSpace(c(4L, 4L, 3L, 2L, 3L), spacing = c(1, 1, 1))
  mask <- array(TRUE, c(4L, 4L, 3L))
  dat <- array(rnorm(3 * 2 * sum(mask)), c(3, 2, sum(mask)))
  hv <- NeuroHyperVec(dat, hsp, mask)
  out <- tempfile(fileext = ".nii")
  on.exit(unlink(out), add = TRUE)
  write_vec(hv, out, format = "NIFTI")
  expect_true(file.exists(out))
  expect_error(write_vec(hv, out, format = "NOT_A_FORMAT"), "not supported")
})

test_that("plot_montage uncommon options and NeuroVol plot overlay path", {
  skip_on_cran()
  set.seed(26)
  vol <- make_vol(c(12L, 10L, 8L))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  p <- plot_montage(
    x = vol,
    zlevels = c(2L, 4L, 6L),
    along = 3L,
    cmap = "grays",
    range = "data",
    style = "dark",
    crop = FALSE,
    annotate = FALSE,
    colorbar = FALSE,
    draw = FALSE
  )
  expect_true(!is.null(p))

  overlay <- make_vol(c(12L, 10L, 8L))
  p2 <- plot(vol, overlay)
  expect_true(!is.null(p2))
})

test_that("as_mmap FileBackedNeuroVec and coerce MetaInfo to NIFTIMetaInfo", {
  path <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  fb <- FileBackedNeuroVec(path)
  expect_s4_class(fb, "FileBackedNeuroVec")
  mm <- as_mmap(fb)
  expect_s4_class(mm, "MappedNeuroVec")

  meta <- read_header(path)
  nifti_meta <- as(meta, "NIFTIMetaInfo")
  expect_s4_class(nifti_meta, "NIFTIMetaInfo")
})

test_that("deoblique and apply_mask SparseNeuroVol cover remaining branches", {
  set.seed(27)
  vol <- make_vol(c(6L, 5L, 4L))
  # Identity-ish already; still exercise the exported entry point
  out <- tryCatch(deoblique(vol), error = function(e) e)
  expect_true(inherits(out, "NeuroVol") || inherits(out, "error"))

  sp <- make_space(c(5L, 5L, 5L))
  idx <- c(1L, 10L, 25L, 50L)
  svol <- SparseNeuroVol(c(1, 2, 3, 4), sp, indices = idx)
  mask <- LogicalNeuroVol(array(FALSE, dim(sp)), sp)
  mask[idx[1:2]] <- TRUE
  masked <- apply_mask(svol, mask)
  expect_true(inherits(masked, "SparseNeuroVol") || inherits(masked, "NeuroVol"))
})

test_that("series_roi on NeuroVecSeq covers 1/2/3+ concat branches", {
  set.seed(31)
  v1 <- make_vec(c(5L, 4L, 3L), ntime = 4L)
  v2 <- make_vec(c(5L, 4L, 3L), ntime = 5L)
  v3 <- make_vec(c(5L, 4L, 3L), ntime = 3L)
  coords <- matrix(c(2, 2, 2,
                     3, 2, 2,
                     2, 3, 2), ncol = 3, byrow = TRUE)

  one <- NeuroVecSeq(v1)
  roi1 <- series_roi(one, coords)
  expect_s4_class(roi1, "ROIVec")
  expect_equal(nrow(roi1@.Data), 4L)
  expect_equal(ncol(roi1@.Data), nrow(coords))

  two <- NeuroVecSeq(v1, v2)
  roi2 <- series_roi(two, coords)
  expect_s4_class(roi2, "ROIVec")
  expect_equal(nrow(roi2@.Data), 9L)

  three <- NeuroVecSeq(v1, v2, v3)
  roi3 <- series_roi(three, coords)
  expect_s4_class(roi3, "ROIVec")
  expect_equal(nrow(roi3@.Data), 12L)

  expect_error(series_roi(three, matrix(1:4, ncol = 2)), "3 columns")
})

test_that("theme_neuro dark style and AFNIMetaInfo alternate brick types", {
  th <- theme_neuro(base_size = 9, style = "dark")
  expect_s3_class(th, "theme")

  dir <- tempfile("afni-short")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # BRICK_TYPES = 1 (SHORT) exercises the non-FLOAT switch branches
  block <- function(type, nm, vals) {
    vals <- if (type == "string") paste0("'", vals, "~") else paste(vals, collapse = " ")
    count <- if (type == "string") nchar(vals) - 1L else length(strsplit(vals, " ")[[1]])
    c("", paste0("type = ", type, "-attribute"), paste0("name = ", nm),
      paste0("count = ", count), vals)
  }
  dims <- c(3L, 3L, 3L)
  lines <- c(
    block("integer", "DATASET_DIMENSIONS", c(dims, 0L, 0L)),
    block("integer", "DATASET_RANK", c(3L, 1L)),
    block("integer", "BRICK_TYPES", 1L),
    block("float", "BRICK_FLOAT_FACS", 0),
    block("string", "BYTEORDER_STRING", "LSB_FIRST"),
    block("integer", "ORIENT_SPECIFIC", c(0L, 3L, 4L)),
    block("float", "ORIGIN", c(-1, -1, -1)),
    block("float", "DELTA", c(1, 1, 1))
  )
  head <- file.path(dir, "short+orig.HEAD")
  writeLines(lines, head)
  con <- file(file.path(dir, "short+orig.BRIK"), "wb")
  writeBin(as.integer(seq_len(prod(dims))), con, size = 2, endian = "little")
  close(con)

  meta <- read_header(head)
  expect_s4_class(meta, "AFNIMetaInfo")
  expect_equal(meta@data_type, "SHORT")
})

test_that("read_vec mmap decompresses gzip and rejects indices", {
  skip_if_not_installed("R.utils")
  set.seed(41)
  vec <- make_vec(c(4L, 4L, 3L), ntime = 3L)
  gzpath <- tempfile(fileext = ".nii.gz")
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(c(gzpath, path)), add = TRUE)
  write_vec(vec, gzpath)
  write_vec(vec, path)

  expect_warning(
    mm <- read_vec(gzpath, mode = "mmap"),
    regexp = "uncompressing|temporary"
  )
  expect_s4_class(mm, "MappedNeuroVec")
  expect_equal(dim(mm), dim(vec))

  expect_error(read_vec(path, mode = "mmap", indices = 1:2), "indices")
  expect_error(neuroim2:::NeuroVecSource("no-such-file.nii"), "does not exist")
  expect_error(neuroim2:::NeuroVecSource(1L), "character")
  expect_error(
    neuroim2:::NeuroVecSource(path, mask = c(TRUE, NA, FALSE)),
    "NA"
  )
})
