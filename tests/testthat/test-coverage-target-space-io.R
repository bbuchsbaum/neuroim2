## High-signal coverage for geometry / IO / searchlight APIs.
## Targets uncovered exported paths; avoids duplicating happy-path-only
## coverage already present in test-searchlight*.R / test-file-format-coverage.R /
## test-affine-utils.R / test-common.R / test-enhance-stat-map.R.

library(neuroim2)

# ---------------------------------------------------------------------------
# 1. IndexLookupVol
# ---------------------------------------------------------------------------

test_that("IndexLookupVol constructor, lookup, and coords work", {
  sp <- make_space(c(4L, 5L, 6L))
  idx <- c(1L, 3L, 10L, 20L)
  ilv <- IndexLookupVol(sp, idx)

  expect_s4_class(ilv, "IndexLookupVol")
  expect_equal(indices(ilv), sort(unique(idx)))
  expect_equal(space(ilv), sp)

  # Mapped indices return sparse positions 1..length(idx)
  mapped <- lookup(ilv, c(1L, 10L, 3L))
  expect_equal(mapped, c(1L, 3L, 2L))

  # Unmapped-in-range indices return 0
  expect_equal(lookup(ilv, 2L), 0L)

  # coords of a mapped linear index returns that voxel's grid coordinates
  # (not the sparse-position ordinal — see IndexLookupVol examples)
  g20 <- coords(ilv, 20L)
  expect_equal(as.vector(g20), as.vector(index_to_grid(sp, 20L)))
  g_multi <- coords(ilv, c(3L, 10L))
  expect_equal(g_multi, index_to_grid(sp, c(3L, 10L)))
})

test_that("IndexLookupVol errors on bad space, non-finite, and OOB indices", {
  sp <- make_space(c(3L, 3L, 3L))
  nels <- prod(dim(sp)[1:3])

  expect_error(IndexLookupVol(list(dim = c(3, 3, 3)), 1:3), "NeuroSpace")
  expect_error(IndexLookupVol(sp, c(1, NA_real_)), "finite")
  expect_error(IndexLookupVol(sp, c(1, Inf)), "finite")
  expect_error(IndexLookupVol(sp, c(0L, 1L)), "range")
  expect_error(IndexLookupVol(sp, c(1L, nels + 1L)), "range")

  ilv <- IndexLookupVol(sp, 1:5)
  expect_error(lookup(ilv, NA_real_), "finite")
  expect_error(lookup(ilv, 0L), "range")
  expect_error(lookup(ilv, nels + 1L), "range")
  expect_error(coords(ilv, 0L), "range|within")
  expect_error(coords(ilv, nels + 1L), "range|within")
})

test_that("IndexLookupVol lookup rejects Inf after as.integer maps it to NA", {
  sp <- make_space(c(3L, 3L, 3L))
  ilv <- IndexLookupVol(sp, 1:4)
  # as.integer(Inf) -> NA (with warning); lookup must then refuse non-finite i
  expect_error(
    suppressWarnings(lookup(ilv, Inf)),
    "finite"
  )
  expect_error(
    suppressWarnings(lookup(ilv, c(1, -Inf))),
    "finite"
  )
})

test_that("IndexLookupVol coords returns NA when no looked-up index is mapped", {
  sp <- make_space(c(3L, 3L, 3L))
  ilv <- IndexLookupVol(sp, c(1L, 2L))
  # index 5 is in-range but unmapped -> lookup 0 -> coords NA
  expect_true(is.na(coords(ilv, 5L)))
})

# ---------------------------------------------------------------------------
# 2. grid_to_grid(matrix, matrix), which_dim, dim_of
# ---------------------------------------------------------------------------

test_that("grid_to_grid(matrix, matrix) identity transform leaves coords unchanged", {
  tx <- diag(4)
  attr(tx, "imagedim") <- c(10L, 20L, 30L)
  vox <- matrix(c(1, 2, 3, 8, 9, 10), ncol = 3, byrow = TRUE)
  out <- grid_to_grid(tx, vox)
  expect_equal(out, vox)
})

test_that("grid_to_grid(matrix, matrix) flip uses volume dims not transform dims", {
  # Regression: previously used dim(transform)[i] + 1 (always 5 for a 4x4),
  # producing wrong flipped coordinates for any volume with dim != 4.
  vol_dim <- c(10L, 20L, 30L)
  tx <- diag(4)
  tx[1, 1] <- -1
  attr(tx, "imagedim") <- vol_dim

  vox <- matrix(c(1, 1, 1,
                  5, 5, 5,
                  10, 10, 10), ncol = 3, byrow = TRUE)
  out <- grid_to_grid(tx, vox)

  expected <- vox
  expected[, 1] <- vol_dim[1] + 1 - vox[, 1]
  expect_equal(out, expected)
})

test_that("grid_to_grid(matrix, matrix) errors when flip lacks imagedim", {
  tx <- diag(4)
  tx[2, 2] <- -1
  vox <- matrix(c(2, 3, 4), ncol = 3)
  expect_error(grid_to_grid(tx, vox), "imagedim")
})

test_that("which_dim and dim_of resolve NamedAxis against NeuroSpace", {
  sp <- make_space(c(11L, 22L, 33L))
  expect_equal(which_dim(sp, LEFT_RIGHT), 1L)
  expect_equal(which_dim(sp, POST_ANT), 2L)
  expect_equal(which_dim(sp, INF_SUP), 3L)
  expect_equal(dim_of(sp, LEFT_RIGHT), 11L)
  expect_equal(dim_of(sp, POST_ANT), 22L)
  expect_equal(dim_of(sp, INF_SUP), 33L)

  # Axis direction that matches none of the space axes
  bad_axis <- new("NamedAxis", axis = "oblique", direction = c(1, 1, 0))
  expect_error(which_dim(sp, bad_axis))
})

# ---------------------------------------------------------------------------
# 3. matrixToQuatern / quaternToMatrix alternate branches
# ---------------------------------------------------------------------------

test_that("matrixToQuatern hits a<=0.5 branch for 180-degree rotation", {
  # R = diag(1, -1, -1): trace = -1 => a = trace + 1 = 0 <= 0.5
  mat <- diag(4)
  mat[1:3, 1:3] <- diag(c(1, -1, -1))
  mat[1:3, 4] <- c(1, 2, 3)

  res <- matrixToQuatern(mat)
  expect_length(res$quaternion, 3)
  expect_true(res$qfac %in% c(-1, 1))

  mat2 <- quaternToMatrix(res$quaternion, mat[1:3, 4], c(1, 1, 1), res$qfac)
  expect_equal(mat2[1:3, 1:3], mat[1:3, 1:3], tolerance = 1e-8)
  expect_equal(mat2[1:3, 4], mat[1:3, 4])
})

test_that("matrixToQuatern hits yd>1 and zd branches via known rotations", {
  # 180 deg about Y: diag(-1, 1, -1) -> xd and zd compete; yd path when yd largest
  mat_y <- diag(4)
  mat_y[1:3, 1:3] <- diag(c(-1, 1, -1))
  res_y <- matrixToQuatern(mat_y)
  round_y <- quaternToMatrix(res_y$quaternion, c(0, 0, 0), c(1, 1, 1), res_y$qfac)
  expect_equal(round_y[1:3, 1:3], mat_y[1:3, 1:3], tolerance = 1e-8)

  # 180 deg about Z: diag(-1, -1, 1)
  mat_z <- diag(4)
  mat_z[1:3, 1:3] <- diag(c(-1, -1, 1))
  res_z <- matrixToQuatern(mat_z)
  round_z <- quaternToMatrix(res_z$quaternion, c(0, 0, 0), c(1, 1, 1), res_z$qfac)
  expect_equal(round_z[1:3, 1:3], mat_z[1:3, 1:3], tolerance = 1e-8)
})

test_that("matrixToQuatern handles degenerate zero-length columns", {
  mat <- diag(4)
  mat[1:3, 1] <- 0
  res <- matrixToQuatern(mat)
  expect_length(res$quaternion, 3)
  expect_true(res$qfac %in% c(-1, 1))
})

test_that("quaternToMatrix renormalizes when quaternion norm >= 1", {
  # sum(quat^2) >= 1 => a < 1e-07 branch
  quat <- c(0.8, 0.8, 0.8)  # norm^2 = 1.92
  mat <- quaternToMatrix(quat, origin = c(0, 0, 0), stepSize = c(2, 2, 2), qfac = 1)
  expect_equal(dim(mat), c(4L, 4L))
  expect_equal(mat[4, ], c(0, 0, 0, 1))
  # Linear block should be finite after renormalization
  expect_true(all(is.finite(mat[1:3, 1:3])))
})

test_that("quaternToMatrix applies negative qfac to z scale", {
  quat <- c(0, 0, 0)
  pos <- quaternToMatrix(quat, c(0, 0, 0), c(1, 1, 3), qfac = 1)
  neg <- quaternToMatrix(quat, c(0, 0, 0), c(1, 1, 3), qfac = -1)
  expect_equal(pos[3, 3], 3)
  expect_equal(neg[3, 3], -3)
})

# ---------------------------------------------------------------------------
# 4. BinaryReader / BinaryWriter with connection objects
# ---------------------------------------------------------------------------

test_that("BinaryReader/BinaryWriter connection roundtrip for numeric vector", {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  vals <- c(-2.5, 0, 1.25, 42, pi)

  wcon <- file(tmp, "wb")
  writer <- BinaryWriter(wcon, byte_offset = 0L,
                         data_type = "DOUBLE", bytes_per_element = 8L)
  write_elements(writer, vals)
  close(writer)

  rcon <- file(tmp, "rb")
  reader <- BinaryReader(rcon, byte_offset = 0L,
                         data_type = "DOUBLE", bytes_per_element = 8L)
  got <- read_elements(reader, length(vals))
  close(reader)

  expect_equal(got, vals)
})

test_that("BinaryReader from connection respects byte_offset", {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  prefix <- as.raw(1:16)
  payload <- c(1.5, 2.5, 3.5)

  con_w <- file(tmp, "wb")
  writeBin(prefix, con_w)
  writeBin(payload, con_w, size = 8L)
  close(con_w)

  rcon <- file(tmp, "rb")
  reader <- BinaryReader(rcon, byte_offset = length(prefix),
                         data_type = "DOUBLE", bytes_per_element = 8L)
  got <- read_elements(reader, 3L)
  close(reader)
  expect_equal(got, payload)
})

# ---------------------------------------------------------------------------
# 5. file_format helpers — boundary cases
# ---------------------------------------------------------------------------

test_that("file_matches validates arguments and paired-file existence", {
  fmt <- neuroim2:::NIFTI_PAIR

  expect_error(file_matches(fmt, c("a.hdr", "b.hdr")), "single")
  expect_error(file_matches(fmt, NA_character_), "NA|empty")
  expect_error(file_matches(fmt, ""), "NA|empty")

  # Matching extension but missing partner -> FALSE
  hdr <- tempfile(fileext = ".hdr")
  file.create(hdr)
  on.exit(unlink(hdr), add = TRUE)
  expect_false(file_matches(fmt, hdr))

  # Both header and data present -> TRUE
  base <- tempfile("pair")
  hdr2 <- paste0(base, ".hdr")
  img2 <- paste0(base, ".img")
  file.create(hdr2)
  file.create(img2)
  on.exit(unlink(c(hdr2, img2)), add = TRUE)
  expect_true(file_matches(fmt, hdr2))
  expect_true(file_matches(fmt, img2))

  # Completely wrong extension -> FALSE
  expect_false(file_matches(fmt, tempfile(fileext = ".xyz")))
})

test_that("header_file_matches and data_file_matches reject bad file_name", {
  fmt <- neuroim2:::NIFTI_PAIR
  expect_error(header_file_matches(fmt, character(0)), "single")
  expect_error(header_file_matches(fmt, ""), "NA|empty")
  expect_error(data_file_matches(fmt, c("a", "b")), "single")
  expect_error(data_file_matches(fmt, NA_character_), "NA|empty")

  expect_true(header_file_matches(fmt, "/path/to/x.hdr"))
  expect_false(header_file_matches(fmt, "/path/to/x.HDR"))  # case-sensitive
  expect_true(data_file_matches(fmt, "/path/to/x.img"))
  expect_false(data_file_matches(fmt, "/path/to/x.img.gz"))
})

test_that("strip_extension boundary cases", {
  fmt <- neuroim2:::NIFTI_PAIR
  expect_equal(strip_extension(fmt, "a.b.c.hdr"), "a.b.c")
  expect_equal(strip_extension(fmt, "plain.img"), "plain")
  expect_error(strip_extension(fmt, ""), "NA|empty")
  expect_error(strip_extension(fmt, "noext"))
})

test_that("extension() filters NiftiExtensionList by ecode", {
  # Exported file-adjacent helper (NIfTI extension list, not FileFormat)
  e1 <- NiftiExtension(ecode = 6L, data = "comment")
  e2 <- NiftiExtension(ecode = 4L, data = "<AFNI></AFNI>")
  el <- new("NiftiExtensionList", list(e1, e2))
  got6 <- extension(el, 6L)
  expect_equal(length(got6), 1L)
  expect_equal(got6[[1]]@ecode, 6L)
  expect_equal(length(extension(el, 999L)), 0L)
})

# ---------------------------------------------------------------------------
# 6. searchlight error / edge paths not already covered
# ---------------------------------------------------------------------------

test_that("random_searchlight with empty mask yields empty result", {
  sp <- make_space(c(4L, 4L, 4L))
  mask <- LogicalNeuroVol(array(FALSE, dim(sp)), sp)
  sl <- random_searchlight(mask, radius = 1)
  expect_true(is.list(sl))
  expect_equal(length(sl), 0L)
})

test_that("bootstrap_searchlight rejects empty nonzero mask via resampled path", {
  sp <- make_space(c(4L, 4L, 4L))
  mask <- LogicalNeuroVol(array(FALSE, dim(sp)), sp)
  expect_warning(
    expect_error(bootstrap_searchlight(mask, radius = 1, iter = 3), "nonzero"),
    regexp = NULL
  )
})

test_that("resampled_searchlight rejects invalid shape_fun and nonzero", {
  mask <- make_mask(c(5L, 5L, 5L), frac = 1)
  expect_error(resampled_searchlight(mask, radius = 1, iter = 2, shape_fun = 1L))
  # NA is length-1 logical, so use a non-logical / wrong-length value
  expect_error(resampled_searchlight(mask, radius = 1, iter = 2, nonzero = "yes"))
  expect_error(resampled_searchlight(mask, radius = 1, iter = 2, nonzero = c(TRUE, FALSE)))
  expect_error(resampled_searchlight(mask, radius = numeric(0), iter = 2))
})

test_that("searchlight_indices empty mask preserves contract", {
  # Already covered in test-searchlight-indices.R for empty domain; assert
  # an additional edge: all-zero numeric NeuroVol (not LogicalNeuroVol)
  sp <- make_space(c(4L, 4L, 4L))
  vol <- DenseNeuroVol(array(0, dim(sp)), sp)
  got <- searchlight_indices(vol, radius = 1)
  expect_s3_class(got, "searchlight_indices")
  expect_equal(length(got), 0L)
  expect_equal(length(attr(got, "center_indices")), 0L)
})

# ---------------------------------------------------------------------------
# 7. ClusteredNeuroVec matrix-x constructor + validation
# ---------------------------------------------------------------------------

test_that("ClusteredNeuroVec matrix constructor builds from T x K series", {
  sp3 <- make_space(c(4L, 4L, 4L))
  mask_arr <- array(FALSE, dim(sp3))
  mask_arr[2:3, 2:3, 2:3] <- TRUE
  mask <- LogicalNeuroVol(mask_arr, sp3)
  n_vox <- sum(mask_arr)
  clusters <- rep(1:2, length.out = n_vox)
  cvol <- ClusteredNeuroVol(mask, clusters)

  T <- 5L
  K <- 2L
  ts <- matrix(seq_len(T * K), nrow = T, ncol = K)
  cv <- ClusteredNeuroVec(ts, cvol, label = "from-matrix")

  expect_s4_class(cv, "ClusteredNeuroVec")
  expect_equal(dim(cv), c(4L, 4L, 4L, T))
  expect_equal(cv@ts, ts)
  expect_equal(unname(as.matrix(cv)), unname(ts))
  expect_equal(cv@label, "from-matrix")
})

test_that("ClusteredNeuroVec validates x and cvol types", {
  sp3 <- make_space(c(3L, 3L, 3L))
  mask <- LogicalNeuroVol(array(TRUE, dim(sp3)), sp3)
  cvol <- ClusteredNeuroVol(mask, rep(1:3, length.out = 27))

  expect_error(ClusteredNeuroVec("nope", cvol), "NeuroVec|matrix")
  expect_error(ClusteredNeuroVec(matrix(1, 2, 2), list()), "ClusteredNeuroVol|stopifnot")
  expect_error(ClusteredNeuroVec(1:10, cvol), "NeuroVec|matrix")
})

# ---------------------------------------------------------------------------
# 8. enhance_stat_map / laplace_enhance on small volumes (C++ paths)
# ---------------------------------------------------------------------------

test_that("enhance_stat_map on tiny volume hits C++ guided path", {
  sp <- make_space(c(8L, 8L, 8L))
  set.seed(1)
  arr <- array(rnorm(512), dim(sp))
  arr[4:5, 4:5, 4:5] <- 5
  vol <- DenseNeuroVol(arr, sp)
  mask <- make_mask(c(8L, 8L, 8L), frac = 0.8)

  out <- enhance_stat_map(vol, mask, method = "guided", radius = 1,
                          detail_gain = 1.2, despike = TRUE)
  expect_s4_class(out, "NeuroVol")
  expect_equal(dim(out), dim(vol))
  expect_true(all(is.finite(as.array(out))))
})

test_that("laplace_enhance on tiny volume hits C++ multilayer path", {
  vol <- make_vol(c(6L, 6L, 6L))
  mask <- LogicalNeuroVol(array(TRUE, dim(vol)), space(vol))
  out <- laplace_enhance(vol, mask = mask, k = 1, patch_size = 3,
                         search_radius = 1, h = 0.5)
  expect_s4_class(out, "NeuroVol")
  expect_equal(dim(out), dim(vol))
  expect_true(all(is.finite(as.array(out))))
})

# ---------------------------------------------------------------------------
# 9. affine / space utils — happy + error paths
# ---------------------------------------------------------------------------

test_that("apply_affine / to_matvec / from_matvec happy and error paths", {
  aff <- diag(c(2, 3, 4, 1))
  aff[1:3, 4] <- c(1, 2, 3)

  pts <- c(1, 1, 1)
  expect_equal(apply_affine(aff, pts), c(3, 5, 7))

  expect_error(apply_affine(aff, c(1, 2)), class = "AffineError")
  expect_error(apply_affine("nope", pts), class = "AffineError")

  mv <- to_matvec(aff)
  expect_equal(mv$matrix, aff[1:3, 1:3])
  expect_equal(mv$vector, aff[1:3, 4])
  expect_equal(from_matvec(mv$matrix, mv$vector), aff)

  expect_error(from_matvec(mv$matrix, c(1, 2)), class = "AffineError")
  expect_error(from_matvec("x"), class = "AffineError")
})

test_that("voxel_sizes and rescale_affine error paths", {
  aff <- diag(c(2, 3, 4, 1))
  expect_equal(voxel_sizes(aff), c(2, 3, 4))
  expect_error(voxel_sizes(1:3), class = "AffineError")

  expect_error(rescale_affine(aff, shape = c(5, 5), zooms = c(1, 1, 1)),
               class = "AffineError")
  expect_error(rescale_affine(aff, shape = c(5, 5, 5), zooms = c(1, 1, -1)),
               class = "AffineError")

  # Zero column -> cannot rescale
  bad <- aff
  bad[1:3, 1] <- 0
  expect_error(rescale_affine(bad, shape = c(4, 4, 4), zooms = c(1, 1, 1)),
               class = "AffineError")

  # Happy path: isotropic shrink preserves center
  out <- rescale_affine(aff, shape = c(5, 5, 5), zooms = c(1, 1, 1))
  expect_equal(voxel_sizes(out), c(1, 1, 1))
})

# ---------------------------------------------------------------------------
# 10. AFNIMetaInfo — skip when no AFNI fixtures exist
# ---------------------------------------------------------------------------

test_that("AFNIMetaInfo / AFNI data_reader covered when fixtures exist", {
  heads <- list.files(
    system.file("extdata", package = "neuroim2"),
    pattern = "\\.HEAD$",
    full.names = TRUE
  )
  if (length(heads) == 0) {
    skip("No AFNI HEAD/BRIK fixtures under inst/extdata")
  }
  meta <- read_header(heads[[1]])
  expect_s4_class(meta, "AFNIMetaInfo")
  reader <- data_reader(meta, offset = 0)
  expect_s4_class(reader, "BinaryReader")
  close(reader)
})
