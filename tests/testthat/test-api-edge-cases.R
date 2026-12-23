## Edge cases across exported and internal APIs (salvaged from PR #70):
## enhance_stat_map branches, SparseNeuroVec series(i,j,k), NeuroVec
## split/vectors/as.matrix, SparseNeuroVol/ArrayLike subsetting, partition,
## drop_dim, cube_shape, nifti volume labels / AFNI attrs, space utils edges,
## BinaryWriter path/filename, ensure_reader_seekable gzip, simulate_fmri,
## cgb_make_graph tukey/run_weights, read_image / read_hyper_vec edges.
## NIML parser tests live in test-niml.R.

# ---------------------------------------------------------------------------
# 1. enhance_stat_map remaining branches (incl. C++ bilateral / gaussian)
# ---------------------------------------------------------------------------

test_that("enhance_stat_map bilateral/gaussian/verbose and validation edges", {
  set.seed(11)
  sp <- make_space(c(7L, 7L, 7L))
  arr <- array(rnorm(prod(dim(sp))), dim(sp))
  arr[3:5, 3:5, 3:5] <- arr[3:5, 3:5, 3:5] + 4
  vol <- DenseNeuroVol(arr, sp)
  mask <- LogicalNeuroVol(array(TRUE, dim(sp)), sp)

  out_b <- enhance_stat_map(vol, mask, method = "bilateral", radius = 1,
                            detail_gain = 0.5, despike = FALSE)
  out_g <- enhance_stat_map(vol, mask, method = "gaussian", radius = 1,
                            detail_gain = 0, spatial_sigma = 1.5)
  expect_s4_class(out_b, "NeuroVol")
  expect_s4_class(out_g, "NeuroVol")
  expect_equal(dim(out_b), dim(vol))
  expect_equal(dim(out_g), dim(vol))
  expect_true(all(is.finite(as.array(out_b))))

  # missing mask -> nonzero voxels; epsilon override; verbose messaging
  expect_message(
    out_v <- enhance_stat_map(vol, method = "guided", radius = 1,
                              epsilon = 0.05, detail_gain = 1, verbose = TRUE),
    regexp = "enhance_stat_map|Noise scale|method"
  )
  expect_equal(dim(out_v), dim(vol))

  expect_error(enhance_stat_map(vol, mask, spatial_sigma = -1), "spatial_sigma")
  expect_error(enhance_stat_map(vol, mask, intensity_sigma = 0), "intensity_sigma")
  expect_error(enhance_stat_map(vol, "nope"), "NeuroVol")
  expect_error(
    enhance_stat_map(vol, LogicalNeuroVol(array(TRUE, c(3, 3, 3)), make_space(c(3, 3, 3)))),
    "same spatial dimensions"
  )
  empty <- LogicalNeuroVol(array(FALSE, dim(sp)), sp)
  expect_error(enhance_stat_map(vol, empty), "empty")
})

test_that("enhance_stat_map falls back when MAD noise estimate is zero", {
  # Constant-in-mask volume -> MAD of high-frequency residual is 0
  sp <- make_space(c(5L, 5L, 5L))
  vol <- DenseNeuroVol(array(3, dim(sp)), sp)
  mask <- LogicalNeuroVol(array(TRUE, dim(sp)), sp)
  out <- enhance_stat_map(vol, mask, method = "guided", radius = 1,
                          detail_gain = 0, despike = FALSE)
  expect_s4_class(out, "NeuroVol")
  expect_true(all(is.finite(as.array(out))))
})

# ---------------------------------------------------------------------------
# 2. SparseNeuroVec series(integer) ijk / drop=FALSE branches
# ---------------------------------------------------------------------------

test_that("SparseNeuroVec series(i,j,k) covers multi-voxel and drop=FALSE", {
  set.seed(21)
  svec <- make_sparse_vec(c(4L, 4L, 3L), ntime = 3L, frac = 0.6)
  idx <- indices(svec)
  expect_gte(length(idx), 2L)
  g <- index_to_grid(svec@mask, idx[1:2])

  multi <- series(
    svec,
    as.integer(g[, 1]),
    as.integer(g[, 2]),
    as.integer(g[, 3])
  )
  expect_equal(dim(multi), c(3L, 2L))
  expect_equal(multi[, 1], series(svec, idx[1L]))

  one <- series(
    svec,
    as.integer(g[1, 1]),
    as.integer(g[1, 2]),
    as.integer(g[1, 3]),
    drop = FALSE
  )
  expect_equal(dim(one), c(3L, 1L))
  expect_equal(as.numeric(one), as.numeric(series(svec, idx[1L])))

  # Coordinate outside the sparse support stays zero
  outside <- setdiff(seq_len(prod(dim(svec)[1:3])), idx)
  if (length(outside) > 0L) {
    og <- index_to_grid(space(svec@mask), outside[1L])
    z <- series(svec, as.integer(og[1]), as.integer(og[2]), as.integer(og[3]))
    expect_true(all(z == 0))
  }
})

# ---------------------------------------------------------------------------
# 3. as.matrix(NeuroVec), vectors(NeuroVec) via MappedNeuroVec, split_*
# ---------------------------------------------------------------------------

test_that("as.matrix NeuroVec method and vectors(MappedNeuroVec) work", {
  set.seed(31)
  vec <- make_vec(c(3L, 3L, 2L), ntime = 2L)
  # Force the generic NeuroVec method (DenseNeuroVec has a specialized override)
  mat <- getMethod("as.matrix", signature = "NeuroVec")(vec)
  expect_equal(dim(mat), c(prod(dim(vec)[1:3]), dim(vec)[4]))
  expect_equal(mat[1, ], as.numeric(vec[1, 1, 1, ]))

  skip_if_not_installed("mmap")
  tmp <- tempfile(fileext = ".nii")
  on.exit(unlink(tmp), add = TRUE)
  write_vec(vec, tmp)
  mv <- MappedNeuroVec(tmp)
  vv <- vectors(mv)
  expect_equal(length(vv), prod(dim(mv)[1:3]))
  expect_equal(as.numeric(vv[[1]]), as.numeric(series(mv, 1L)))
})

test_that("split_blocks and split_reduce cover factor / integer / missing FUN", {
  set.seed(32)
  vec <- make_vec(c(3L, 3L, 2L), ntime = 4L)
  fac <- factor(c("early", "early", "late", "late"))

  bl_fac <- split_blocks(vec, fac)
  expect_equal(length(bl_fac), 2L)
  expect_equal(names(bl_fac), c("early", "late"))
  expect_equal(dim(bl_fac[[1]]), c(3L, 3L, 2L, 2L))

  expect_error(split_blocks(vec, 1:3), "4th dimension|indices")

  # Time-length fac groups time points: one row per level, one column per
  # voxel, checked against plain R on the time x voxels matrix.
  tmaj <- t(matrix(as.array(vec), ncol = dim(vec)[4]))
  ref <- rbind(early = colMeans(tmaj[1:2, ]), late = colMeans(tmaj[3:4, ]))
  expect_equal(split_reduce(vec, fac), ref)
  expect_equal(split_reduce(vec, fac, mean), ref)

  # Reduce by voxels
  fac_vox <- factor(rep(c("A", "B", "C"), length.out = prod(dim(vec)[1:3])))
  red_v <- split_reduce(vec, fac_vox, mean)
  expect_equal(nrow(red_v), 3L)
  expect_equal(ncol(red_v), dim(vec)[4])
  red_v2 <- split_reduce(vec, fac_vox)
  expect_equal(dim(red_v2), dim(red_v))

  m <- matrix(seq_len(12), nrow = 4, ncol = 3)
  fac_i <- as.integer(c(1L, 1L, 2L, 2L))
  red_m <- split_reduce(m, fac_i, mean)
  expect_equal(dim(red_m), c(2L, 3L))
  red_m2 <- split_reduce(m, factor(c("a", "a", "b", "b")))
  expect_equal(dim(red_m2), c(2L, 3L))
  expect_equal(red_m2["a", ], colMeans(m[1:2, , drop = FALSE]))
})

# ---------------------------------------------------------------------------
# 4. SparseNeuroVol [i,j] and ArrayLike3D / ArrayLike4D subsetting
# ---------------------------------------------------------------------------

test_that("SparseNeuroVol numeric-numeric subsetting returns a dense array", {
  sp <- make_space(c(4L, 4L, 3L))
  idx <- c(1L, 5L, 10L, 20L)
  sv <- SparseNeuroVol(c(2, 4, 6, 8), sp, indices = idx)

  sub <- sv[1:2, 1:2, 1:2]
  expect_true(is.array(sub))
  expect_equal(dim(sub), c(2L, 2L, 2L))
  expect_equal(sub[1, 1, 1], 2)

  # missing k fills all slices
  sub2 <- sv[1:2, 2:3]
  expect_equal(dim(sub2), c(2L, 2L, 3L))
})

test_that("ArrayLike3D subsetting via SparseNeuroVol covers matrix / missing paths", {
  sp <- make_space(c(4L, 4L, 3L))
  sv <- SparseNeuroVol(c(2, 4, 6, 8), sp, indices = c(1L, 5L, 10L, 20L))

  coords <- matrix(c(1, 1, 1, 1, 2, 1), ncol = 3, byrow = TRUE)
  got <- sv[coords]
  expect_equal(as.numeric(got), c(2, 4))

  slice_k <- sv[, , 2, drop = FALSE]
  expect_equal(dim(slice_k), c(4L, 4L, 1L))

  slice_j <- sv[, 2, , drop = FALSE]
  expect_equal(dim(slice_j), c(4L, 1L, 3L))

  all_vals <- sv[, , ]
  expect_equal(length(as.numeric(all_vals)), prod(dim(sv)))
})

test_that("ArrayLike4D subsetting via SparseNeuroVec covers missing-i and integer paths", {
  set.seed(41)
  svec <- make_sparse_vec(c(3L, 3L, 2L), ntime = 2L, frac = 1)
  # i missing, j numeric
  sub <- svec[, 2L, , , drop = FALSE]
  expect_equal(dim(sub), c(3L, 1L, 2L, 2L))

  # integer i with explicit m (non-linear path)
  sub2 <- svec[1:2L, , , 1L, drop = FALSE]
  expect_equal(dim(sub2), c(2L, 3L, 2L, 1L))
})

# ---------------------------------------------------------------------------
# 5. partition(LogicalNeuroVol, integer), drop_dim, NeuroSpace edges
# ---------------------------------------------------------------------------

test_that("partition(LogicalNeuroVol, integer) clusters mask voxels", {
  set.seed(51)
  mask <- LogicalNeuroVol(array(TRUE, c(5L, 5L, 5L)), make_space(c(5L, 5L, 5L)))
  cl <- partition(mask, 3L)
  expect_s4_class(cl, "ClusteredNeuroVol")
  expect_equal(length(unique(cl@clusters)), 3L)
  expect_error(partition(mask, 1L), "k must be > 1|> 1")
})

test_that("drop_dim(NeuroSpace, missing) drops last spatial axis on 3D space", {
  sp3 <- NeuroSpace(c(6L, 5L, 4L), spacing = c(2, 2, 3), origin = c(1, 2, 3))
  sp2 <- drop_dim(sp3)
  expect_equal(dim(sp2), c(6L, 5L))
  expect_equal(spacing(sp2), c(2, 2))
  expect_s4_class(axes(sp2), "AxisSet2D")
})


# ---------------------------------------------------------------------------
# 6. cube_shape actual evaluation + searchlight shape_fun wiring
# ---------------------------------------------------------------------------

test_that("cube_shape() returns cubic integer coordinates around a center", {
  mask <- LogicalNeuroVol(array(TRUE, c(7L, 7L, 7L)), make_space(c(7L, 7L, 7L)))
  f <- cube_shape()
  coords <- f(mask = mask, center = c(4, 4, 4), radius = 1, iter = 1, nonzero = TRUE)
  expect_true(is.matrix(coords))
  expect_equal(ncol(coords), 3L)
  # spacing=1 => half_width=1 => 3^3 = 27 voxels
  expect_equal(nrow(coords), 27L)
  expect_true(all(coords >= 3 & coords <= 5))
})

test_that("resampled_searchlight accepts cube_shape as shape_fun", {
  set.seed(61)
  mask <- LogicalNeuroVol(array(TRUE, c(6L, 6L, 6L)), make_space(c(6L, 6L, 6L)))
  sl <- resampled_searchlight(mask, radius = 1, iter = 3, shape_fun = cube_shape())
  expect_equal(length(sl), 3L)
  expect_true(all(vapply(sl, inherits, logical(1), "ROIVol")))
})

# ---------------------------------------------------------------------------
# 7. nifti_volume_labels / get_afni_attribute remaining edges
# ---------------------------------------------------------------------------

test_that("nifti_volume_labels handles ExtensionList, indices, and length mismatch", {
  marker <- neuroim2:::.NIFTI_VOLUME_LABELS_MARKER
  payload <- paste(c(marker, utils::URLencode(c("a", "b c", "d/e"), reserved = TRUE)),
                   collapse = "\n")
  ext <- NiftiExtension(ecode = 6L, data = payload)
  other <- NiftiExtension(ecode = 4L, data = "<AFNI/>")
  el <- new("NiftiExtensionList", list(other, ext))

  labs <- neuroim2:::nifti_volume_labels(el)
  expect_equal(labs, c("a", "b c", "d/e"))

  labs_sub <- neuroim2:::nifti_volume_labels(el, indices = c(1L, 3L))
  expect_equal(labs_sub, c("a", "d/e"))

  expect_warning(
    labs_bad <- neuroim2:::nifti_volume_labels(el, expected_length = 2L),
    "Ignoring volume-label"
  )
  expect_equal(labs_bad, character())

  # Marker alone / non-matching comment -> empty
  bare <- NiftiExtension(ecode = 6L, data = marker)
  expect_equal(neuroim2:::nifti_volume_labels(new("NiftiExtensionList", list(bare))),
               character())
  expect_equal(
    neuroim2:::nifti_volume_labels(list(extensions = new("NiftiExtensionList"))),
    character()
  )
})

test_that("get_afni_attribute covers float/int/xml_doc/missing/error paths", {
  skip_if_not_installed("xml2")

  afni_xml <- paste0(
    '<?xml version="1.0" ?>',
    '<AFNI_attributes self_idcode="TEST">',
    '<AFNI_atr atr_name="HISTORY_NOTE" ni_type="String">note</AFNI_atr>',
    '<AFNI_atr atr_name="BRICK_FLOATS" ni_type="float">1.5 2.5</AFNI_atr>',
    '<AFNI_atr atr_name="BRICK_INTS" ni_type="int">3 4 5</AFNI_atr>',
    '</AFNI_attributes>'
  )
  ext <- NiftiExtension(ecode = 4L, data = afni_xml)
  xml_doc <- parse_afni_extension(ext, as_xml = TRUE)

  expect_equal(as.numeric(get_afni_attribute(xml_doc, "BRICK_FLOATS")), c(1.5, 2.5))
  expect_equal(get_afni_attribute(ext, "BRICK_INTS"), as.integer(c(3, 4, 5)))
  expect_null(get_afni_attribute(ext, "DOES_NOT_EXIST"))
  expect_error(get_afni_attribute(list(a = 1), "HISTORY_NOTE"), "NiftiExtension|xml_document")
})

test_that("read_nifti_extensions returns empty list when extender is zero", {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  con <- file(tmp, "wb")
  writeBin(raw(4), con)  # extender all zeros
  close(con)

  con_r <- file(tmp, "rb")
  on.exit(close(con_r), add = TRUE)
  exts <- neuroim2:::read_nifti_extensions(con_r, vox_offset = 352, endian = .Platform$endian)
  expect_s4_class(exts, "NiftiExtensionList")
  expect_equal(length(exts), 0L)
})

# ---------------------------------------------------------------------------
# 8. output_aligned_space / slice_to_volume_affine validation edges
# ---------------------------------------------------------------------------

test_that("output_aligned_space and slice_to_volume_affine reject bad inputs", {
  expect_error(output_aligned_space(list(numeric(0), diag(4))), "at least one")
  expect_error(output_aligned_space(list(c(4, -1, 4), diag(4))), "positive integers")
  expect_error(
    output_aligned_space(list(c(4, 4, 4), diag(4)), voxel_sizes = c(1, 2)),
    "length 1|spatial axes"
  )
  expect_error(
    output_aligned_space(list(c(4, 4, 4), diag(4)), voxel_sizes = c(-1, 1, 1)),
    "strictly positive"
  )

  # 2D mapped voxels pads the third axis with zeros
  out2 <- output_aligned_space(list(c(5L, 6L), diag(4)), voxel_sizes = 2)
  expect_equal(length(out2$shape), 2L)

  expect_error(slice_to_volume_affine(index = 1.5, axis = 1), "integer")
  expect_error(slice_to_volume_affine(index = 1, axis = 1.2), "integer")
  expect_error(slice_to_volume_affine(index = 1, axis = 5), "1..3")
  expect_error(slice_to_volume_affine(index = -1, axis = 1, index_base = "zero"), ">= 0")
  expect_error(
    slice_to_volume_affine(index = 2, axis = 1, shape = c(5, 5), index_base = "R"),
    "at least 3"
  )
  expect_error(
    slice_to_volume_affine(index = 9, axis = 1, shape = c(5, 5, 5), index_base = "R"),
    "exceeds"
  )
})

# ---------------------------------------------------------------------------
# 9. BinaryWriter filename path + ensure_reader_seekable gzip offset
# ---------------------------------------------------------------------------

test_that("BinaryWriter accepts a file path and gzip readers skip to offset", {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  writer <- BinaryWriter(tmp, byte_offset = 0L, data_type = "DOUBLE",
                         bytes_per_element = 8L)
  write_elements(writer, c(1.5, 2.5, 3.5))
  close(writer)
  expect_equal(readBin(tmp, "double", 3), c(1.5, 2.5, 3.5))

  gz_path <- tempfile(fileext = ".gz")
  on.exit(unlink(gz_path), add = TRUE)
  gzw <- gzfile(gz_path, "wb")
  writeBin(as.numeric(1:6), gzw, size = 8L, endian = .Platform$endian)
  close(gzw)

  # gzfile connections are not seekable; ensure_reader_seekable skips by reading
  reader <- BinaryReader(gzfile(gz_path, "rb"), byte_offset = 16L,
                         data_type = "DOUBLE", bytes_per_element = 8L,
                         endian = .Platform$endian)
  got <- read_elements(reader, 2L)
  close(reader)
  expect_equal(got, c(3, 4))

  # Truncated gzipped input: cannot skip the requested offset
  short_gz <- tempfile(fileext = ".gz")
  on.exit(unlink(short_gz), add = TRUE)
  sg <- gzfile(short_gz, "wb")
  writeBin(as.numeric(1), sg, size = 8L)
  close(sg)
  short_con <- gzfile(short_gz, "rb")
  on.exit(try(close(short_con), silent = TRUE), add = TRUE)
  expect_error(
    BinaryReader(short_con, byte_offset = 32L,
                 data_type = "DOUBLE", bytes_per_element = 8L),
    "truncated|offset"
  )
})

# ---------------------------------------------------------------------------
# 10. simulate_fmri remaining option / validation edges
# ---------------------------------------------------------------------------

test_that("simulate_fmri hetero_strength=0 and validation errors", {
  mask <- LogicalNeuroVol(array(TRUE, c(4L, 4L, 3L)), make_space(c(4L, 4L, 3L)))
  sim <- simulate_fmri(
    mask,
    n_time = 6L,
    spatial_fwhm = 0,
    hetero_strength = 0,
    n_factors = 0L,
    global_amp = 0,
    seed = 71,
    return_centered = FALSE
  )
  expect_s4_class(sim, "NeuroVec")
  expect_equal(dim(sim), c(4L, 4L, 3L, 6L))

  expect_error(simulate_fmri("nope", n_time = 2), "NeuroVol")
  expect_error(simulate_fmri(mask, n_time = 0), ">= 1")
  expect_error(simulate_fmri(mask, n_time = 2, ar_mean = 1), "\\[0, 1\\)")
  expect_error(simulate_fmri(mask, n_time = 2, ar_sd = -1), ">= 0")
  expect_error(simulate_fmri(mask, n_time = 2, noise_sd = 0), "> 0")
  expect_error(simulate_fmri(mask, n_time = 2, global_amp = -1), ">= 0")
  expect_error(simulate_fmri(mask, n_time = 2, n_factors = -1), ">= 0")
})

# ---------------------------------------------------------------------------
# 11. cgb_make_graph tukey / run_weights / soft / validation branches
# ---------------------------------------------------------------------------

test_that("cgb_make_graph tukey, soft corr, run_weights, and errors", {
  skip_on_cran()
  set.seed(81)
  dim3 <- c(4L, 4L, 3L)
  v1 <- make_vec(dim3, ntime = 12L, spacing = c(2, 2, 2))
  v2 <- make_vec(dim3, ntime = 10L, spacing = c(2, 2, 2))
  mask <- LogicalNeuroVol(array(TRUE, dim3), make_space(dim3, spacing = c(2, 2, 2)))

  g <- cgb_make_graph(
    list(v1, v2),
    mask = mask,
    window = 1L,
    spatial_sigma = 1.5,
    topk = 4L,
    corr_map = "soft",
    corr_param = 0.2,
    robust = "tukey",
    robust_c = 4,
    run_weights = 1,
    add_self = FALSE
  )
  expect_true(is.list(g))
  expect_true(all(c("row_ptr", "col_ind", "val", "mask_idx") %in% names(g)))
  expect_equal(length(g$row_ptr), length(g$mask_idx) + 1L)

  expect_error(cgb_make_graph(list()), "non-empty")
  expect_error(cgb_make_graph(list(v1, matrix(1))), "NeuroVec")
  expect_error(
    cgb_make_graph(v1, mask = LogicalNeuroVol(array(TRUE, c(2, 2, 2)), make_space(c(2, 2, 2)))),
    "Mask dimensions|spatial"
  )
  expect_error(
    cgb_make_graph(v1, mask = LogicalNeuroVol(array(FALSE, dim3), make_space(dim3, spacing = c(2, 2, 2)))),
    "empty"
  )
  expect_error(
    cgb_make_graph(list(v1, v2), mask = mask, window = 1L, topk = 4L, run_weights = c(1, 2, 3)),
    "run_weights"
  )
})

# ---------------------------------------------------------------------------
# 12. read_image / read_hyper_vec remaining dispatch + mask edges
# ---------------------------------------------------------------------------

test_that("read_image type overrides and multi-file path", {
  arr4 <- array(seq_len(24), dim = c(2, 2, 2, 3))
  f4 <- tempfile(fileext = ".nii")
  on.exit(unlink(f4), add = TRUE)
  RNifti::writeNifti(arr4, f4)

  vec <- read_image(f4, type = "vec")
  expect_s4_class(vec, "NeuroVec")
  expect_equal(dim(vec), dim(arr4))

  seq_vec <- read_image(c(f4, f4))
  expect_s4_class(seq_vec, "NeuroVecSeq")
  expect_equal(dim(seq_vec)[4], 6L)

  expect_error(read_image(c(f4, f4), type = "vol"), "single file")
  expect_error(read_image(c(f4, f4), type = "hyper"), "single file")
})

test_that("read_hyper_vec mask variants and validation errors", {
  arr5 <- array(seq_len(2 * 2 * 2 * 2 * 2), dim = c(2, 2, 2, 2, 2))
  f5 <- tempfile(fileext = ".nii")
  on.exit(unlink(f5), add = TRUE)
  RNifti::writeNifti(arr5, f5)

  mask_arr <- array(TRUE, c(2, 2, 2))
  mask_arr[1, 1, 1] <- FALSE
  h1 <- read_hyper_vec(f5, mask = mask_arr)
  expect_equal(sum(h1@mask), 7L)

  h2 <- read_hyper_vec(f5, mask = LogicalNeuroVol(mask_arr, NeuroSpace(c(2L, 2L, 2L))))
  expect_equal(sum(h2@mask), 7L)

  h3 <- read_hyper_vec(f5, mask = NeuroVol(as.numeric(mask_arr), NeuroSpace(c(2L, 2L, 2L))))
  expect_equal(sum(h3@mask), 7L)

  h4 <- read_hyper_vec(f5, mask = as.vector(mask_arr))
  expect_equal(sum(h4@mask), 7L)

  expect_s4_class(read_image(f5, type = "hyper"), "NeuroHyperVec")

  expect_error(read_hyper_vec(c(f5, f5)), "single character")
  expect_error(read_hyper_vec(tempfile(fileext = ".nii")), "does not exist")
  f3 <- tempfile(fileext = ".nii")
  on.exit(unlink(f3), add = TRUE)
  RNifti::writeNifti(array(1:8, dim = c(2, 2, 2)), f3)
  expect_error(read_hyper_vec(f3), "5D")
  expect_error(read_hyper_vec(f5, mask = 1:3), "mask vector length")
  expect_error(read_hyper_vec(f5, mask = "nope"), "mask")
  bad <- mask_arr
  bad[1, 1, 1] <- NA
  expect_error(read_hyper_vec(f5, mask = bad), "NA")
})

