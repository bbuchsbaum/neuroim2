## Data sources and IO edges (salvaged from PR #70): series_reader,
## NeuroVecSource / SparseNeuroVecSource / MappedNeuroVecSource, random
## searchlight, bilateral_filter_vec, theme_neuro, slice with AxisSet3D,
## NeuroHyperVec write_vec, FileBackedNeuroVec as_mmap, series_roi on
## NeuroVecSeq and read_vec mmap of gzip. AFNI reader tests are in
## test-afni-geometry.R.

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

  expect_error(neuroim2:::NeuroVecSource(path, indices = 99L), "exceeds 4th dimension")
})

test_that("MappedNeuroVecSource loads file-backed volumes", {
  path <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  src <- MappedNeuroVecSource(path)
  expect_s4_class(src, "MappedNeuroVecSource")
  skip_if_not_installed("mmap")
  mv <- load_data(src)
  expect_s4_class(mv, "MappedNeuroVec")
  expect_equal(dim(mv)[1:3], dim(read_vol(path)))
  expect_equal(as.array(mv), as.array(read_vec(path)), ignore_attr = TRUE)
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
  expect_error(random_searchlight("nope", radius = 1), "must be a <NeuroVol>", fixed = TRUE)
  expect_error(random_searchlight(mask, radius = -1), "must be positive")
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
  expect_s3_class(theme_neuro(base_size = 9, style = "dark"), "theme")
})

test_that("slice with NeuroSpace/AxisSet3D and NeuroHyperVec write_vec format", {
  set.seed(25)
  vol <- make_vol(c(6L, 5L, 4L))
  sp <- space(vol)
  ax <- axes(sp)
  sl <- slice(vol, zlevel = 2, along = sp, orientation = ax)
  expect_s4_class(sl, "NeuroSlice")
  expect_equal(dim(sl), c(6L, 5L))
  # on an LPI grid the axial slice is the plain array slice
  expect_equal(unclass(as.array(sl))[, ], as.array(vol)[, , 2], ignore_attr = TRUE)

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


test_that("as_mmap FileBackedNeuroVec and coerce MetaInfo to NIFTIMetaInfo", {
  path <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  fb <- FileBackedNeuroVec(path)
  expect_s4_class(fb, "FileBackedNeuroVec")

  meta <- read_header(path)
  nifti_meta <- as(meta, "NIFTIMetaInfo")
  expect_s4_class(nifti_meta, "NIFTIMetaInfo")
  expect_equal(dim(nifti_meta), dim(meta))
  expect_equal(trans(nifti_meta), trans(meta))

  skip_if_not_installed("mmap")
  mm <- as_mmap(fb)
  expect_s4_class(mm, "MappedNeuroVec")
  expect_equal(as.array(mm), as.array(fb), ignore_attr = TRUE)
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
  expect_equal(unclass(roi2@.Data), rbind(series(v1, coords), series(v2, coords)),
               ignore_attr = TRUE)

  three <- NeuroVecSeq(v1, v2, v3)
  roi3 <- series_roi(three, coords)
  expect_s4_class(roi3, "ROIVec")
  expect_equal(nrow(roi3@.Data), 12L)
  expect_equal(unclass(roi3@.Data),
               rbind(series(v1, coords), series(v2, coords), series(v3, coords)),
               ignore_attr = TRUE)
  expect_equal(unclass(roi1@.Data), series(v1, coords), ignore_attr = TRUE)

  expect_error(series_roi(three, matrix(1:4, ncol = 2)), "3 columns")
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
