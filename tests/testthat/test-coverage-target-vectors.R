## High-signal coverage for vector / volume exported APIs:
## NeuroHyperVec matrix constructors, as_mmap, ROIVec concat,
## SparseNeuroVec accessors, automask/clip_level on sparse,
## read_vol_list, read_vec mode edges, patch_set, SparseNeuroVol Arith.

library(neuroim2)

# Helpers are auto-loaded under test_check(); source for standalone test_file().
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

# ---------------------------------------------------------------------------
# 1. NeuroHyperVec matrix constructors
# ---------------------------------------------------------------------------

test_that("NeuroHyperVec accepts features x voxels and replicates across trials", {
  # space dims: XYZ=4x4x3, trials=2, features=5
  dims <- c(4L, 4L, 3L, 2L, 5L)
  space <- make_space(dims)
  mask_arr <- array(FALSE, dims[1:3])
  mask_arr[2:3, 2:3, 2] <- TRUE
  nvox <- sum(mask_arr)
  expect_equal(nvox, 4L)

  m <- matrix(seq_len(5L * nvox), nrow = 5L, ncol = nvox)
  hvec <- NeuroHyperVec(m, space, mask_arr)

  expect_s4_class(hvec, "NeuroHyperVec")
  expect_equal(dim(hvec@data), c(5L, 2L, nvox))
  expect_equal(hvec@data[, 1L, ], m)
  expect_equal(hvec@data[, 2L, ], m)
  expect_true(inherits(hvec@mask, "LogicalNeuroVol"))
  expect_equal(sum(hvec@mask), nvox)
})

test_that("NeuroHyperVec accepts (features*trials) x voxels matrix layout", {
  dims <- c(4L, 4L, 3L, 2L, 5L)
  space <- make_space(dims)
  mask_arr <- array(FALSE, dims[1:3])
  mask_arr[2:3, 2:3, 2] <- TRUE
  nvox <- sum(mask_arr)

  trial1 <- matrix(1:(5 * nvox), nrow = 5L, ncol = nvox)
  trial2 <- trial1 + 100
  m <- rbind(trial1, trial2)
  expect_equal(dim(m), c(10L, nvox))

  hvec <- NeuroHyperVec(m, space, mask_arr)
  expect_equal(hvec@data[, 1L, ], trial1)
  expect_equal(hvec@data[, 2L, ], trial2)
})

test_that("NeuroHyperVec accepts features x (trials*voxels) matrix layout", {
  dims <- c(4L, 4L, 3L, 2L, 5L)
  space <- make_space(dims)
  mask_arr <- array(FALSE, dims[1:3])
  mask_arr[2:3, 2:3, 2] <- TRUE
  nvox <- sum(mask_arr)

  trial1 <- matrix(1:(5 * nvox), nrow = 5L, ncol = nvox)
  trial2 <- trial1 + 50
  m <- cbind(trial1, trial2)
  expect_equal(dim(m), c(5L, 2L * nvox))

  hvec <- NeuroHyperVec(m, space, mask_arr)
  expect_equal(hvec@data[, 1L, ], trial1)
  expect_equal(hvec@data[, 2L, ], trial2)
})

test_that("NeuroHyperVec logical mask and apply_mask shrink active voxels", {
  dims <- c(4L, 4L, 3L, 2L, 5L)
  space <- make_space(dims)
  mask_arr <- array(FALSE, dims[1:3])
  mask_arr[2:3, 2:3, 2] <- TRUE
  nvox <- sum(mask_arr)

  m <- matrix(seq_len(5L * nvox), nrow = 5L, ncol = nvox)
  hvec <- NeuroHyperVec(m, space, mask_arr)

  # Drop one of the four active voxels via apply_mask
  submask <- mask_arr
  submask[2L, 2L, 2L] <- FALSE
  expect_true(exists("apply_mask", mode = "function"))
  h2 <- apply_mask(hvec, submask)

  expect_s4_class(h2, "NeuroHyperVec")
  expect_equal(dim(h2@data), c(5L, 2L, 3L))
  expect_equal(sum(h2@mask), 3L)
  expect_false(as.array(h2@mask)[2L, 2L, 2L])
})

test_that("NeuroHyperVec matrix constructors reject invalid inputs", {
  dims <- c(4L, 4L, 3L, 2L, 5L)
  space <- make_space(dims)
  mask_arr <- array(FALSE, dims[1:3])
  mask_arr[2:3, 2:3, 2] <- TRUE
  nvox <- sum(mask_arr)

  expect_error(
    NeuroHyperVec("not-data", space, mask_arr),
    "matrix or a three-dimensional array"
  )
  expect_error(
    NeuroHyperVec(matrix(1, 5L, nvox), list(dim = dims), mask_arr),
    "NeuroSpace"
  )
  expect_error(
    NeuroHyperVec(matrix(1, nrow = 3L, ncol = nvox), space, mask_arr),
    "num_features|num_features \\* num_trials"
  )
  expect_error(
    NeuroHyperVec(matrix(1, nrow = 5L, ncol = nvox + 1L), space, mask_arr),
    "Invalid matrix dimensions|features x voxels"
  )
  expect_error(
    NeuroHyperVec(matrix(1, nrow = 7L, ncol = nvox * 2L), space, mask_arr),
    "nrow must be num_features"
  )
})

# ---------------------------------------------------------------------------
# 2. as_mmap(NeuroVec)
# ---------------------------------------------------------------------------

test_that("as_mmap writes dense NeuroVec to tempfile .nii MappedNeuroVec", {
  set.seed(11)
  vec <- make_vec(c(4L, 4L, 3L), ntime = 2L)
  tmp <- tempfile(fileext = ".nii")
  on.exit(unlink(tmp), add = TRUE)

  mv <- as_mmap(vec, file = tmp)
  expect_s4_class(mv, "MappedNeuroVec")
  expect_equal(dim(mv), dim(vec))
  expect_true(file.exists(tmp))
  # FLOAT round-trip: compare a few linear samples rather than full as.array
  samp <- c(1L, 10L, 25L, 48L)
  expect_equal(linear_access(mv, samp), linear_access(vec, samp), tolerance = 1e-5)
  expect_equal(mv[2L, 2L, 2L, 1L], vec[2L, 2L, 2L, 1L], tolerance = 1e-5)
})

test_that("as_mmap overwrite and .gz rejection edges", {
  set.seed(12)
  vec <- make_vec(c(3L, 3L, 2L), ntime = 2L)
  tmp <- tempfile(fileext = ".nii")
  on.exit(unlink(tmp), add = TRUE)

  # Create an existing .nii without holding an open mmap (Windows locks mapped
  # files, so overwrite cannot rewrite a still-mapped path).
  write_vec(vec, tmp)
  expect_error(
    as_mmap(vec, file = tmp, overwrite = FALSE),
    "already exists|overwrite"
  )

  mv2 <- as_mmap(vec, file = tmp, overwrite = TRUE)
  expect_s4_class(mv2, "MappedNeuroVec")
  expect_equal(dim(mv2), dim(vec))

  expect_error(
    as_mmap(vec, file = tempfile(fileext = ".nii.gz")),
    "uncompressed|\\.nii"
  )
})

# ---------------------------------------------------------------------------
# 3. concat(ROIVec, ROIVec)
# ---------------------------------------------------------------------------

test_that("concat ROIVec stacks time when coordinates match", {
  sp4 <- make_space(c(4L, 4L, 3L, 2L))
  coords <- matrix(c(1L, 1L, 1L, 2L, 2L, 2L), ncol = 3L, byrow = TRUE)
  r1 <- ROIVec(sp4, coords, matrix(1:4, nrow = 2L))
  r2 <- ROIVec(sp4, coords, matrix(5:8, nrow = 2L))

  out <- concat(r1, r2)
  expect_s4_class(out, "ROIVec")
  expect_equal(dim(out@space), c(4L, 4L, 3L, 4L))
  expect_equal(dim(out@.Data), c(4L, 2L))
  expect_equal(out@.Data, rbind(matrix(1:4, nrow = 2L), matrix(5:8, nrow = 2L)))
  expect_equal(coords(out), coords)
})

test_that("concat ROIVec errors when coordinates differ", {
  sp4 <- make_space(c(4L, 4L, 3L, 2L))
  coords_a <- matrix(c(1L, 1L, 1L, 2L, 2L, 2L), ncol = 3L, byrow = TRUE)
  coords_b <- matrix(c(1L, 1L, 1L, 3L, 3L, 3L), ncol = 3L, byrow = TRUE)
  r1 <- ROIVec(sp4, coords_a, matrix(1:4, nrow = 2L))
  r2 <- ROIVec(sp4, coords_b, matrix(1:4, nrow = 2L))

  expect_error(concat(r1, r2), "coordinates")
})

# ---------------------------------------------------------------------------
# 4. SparseNeuroVec accessors
# ---------------------------------------------------------------------------

test_that("SparseNeuroVec as.dense, series, vectors(nonzero), linear_access bounds", {
  set.seed(21)
  svec <- make_sparse_vec(c(4L, 4L, 3L), ntime = 3L, frac = 0.45)
  idx <- indices(svec)
  expect_gt(length(idx), 0L)

  dense <- as.dense(svec)
  expect_s4_class(dense, "DenseNeuroVec")
  expect_equal(dim(dense), dim(svec))
  # Masked voxels match; outside-mask voxels are zero in dense
  expect_equal(series(dense, idx[1L]), series(svec, idx[1L]))
  outside <- setdiff(seq_len(prod(dim(svec)[1:3])), idx)
  if (length(outside) > 0L) {
    expect_true(all(series(dense, outside[1L]) == 0))
  }

  # integer series: time x voxels
  si <- series(svec, as.integer(idx[seq_len(min(3L, length(idx)))]))
  expect_equal(nrow(si), 3L)
  expect_equal(ncol(si), min(3L, length(idx)))

  # matrix (grid) series via 3-column coords of the mask
  vox <- index_to_grid(svec@mask, idx[1:2])
  sm <- series(svec, vox)
  expect_equal(dim(sm), c(3L, 2L))
  expect_equal(sm[, 1L], series(svec, idx[1L]))

  vv <- vectors(svec, nonzero = TRUE)
  expect_equal(length(vv), length(idx))
  expect_equal(length(vv[[1L]]), 3L)
  expect_equal(as.numeric(vv[[1L]]), as.numeric(series(svec, idx[1L])))

  tot <- prod(dim(svec))
  expect_error(linear_access(svec, c(1, tot + 1)), "exceed")
  expect_error(linear_access(svec, c(0, 1)), "positive")
  la <- linear_access(svec, c(idx[1L], idx[1L] + prod(dim(svec)[1:3])))
  expect_length(la, 2L)
  expect_equal(la[1L], series(svec, idx[1L])[1L])
})

# ---------------------------------------------------------------------------
# 5. automask / clip_level on SparseNeuroVec
# ---------------------------------------------------------------------------

test_that("automask and clip_level work on SparseNeuroVec with peels and 18-connect", {
  set.seed(31)
  dim3 <- c(8L, 8L, 8L)
  ntime <- 3L
  arr <- array(rnorm(prod(c(dim3, ntime))) * 0.1, c(dim3, ntime))
  arr[3:6, 3:6, 3:6, ] <- arr[3:6, 3:6, 3:6, ] + 8
  mask_s <- array(TRUE, dim3)
  sp4 <- make_space(c(dim3, ntime))
  mdat <- matrix(0, nrow = ntime, ncol = sum(mask_s))
  for (t in seq_len(ntime)) {
    mdat[t, ] <- arr[, , , t][mask_s]
  }
  svec <- SparseNeuroVec(mdat, sp4, mask = mask_s)

  cl <- clip_level(svec, gradual = FALSE, representative = "mean_abs")
  expect_type(cl, "double")
  expect_length(cl, 1L)
  expect_gt(cl, 0)
  expect_lt(cl, max(abs(mdat)))

  am <- automask(
    svec,
    gradual = FALSE,
    peels = 1L,
    connect = "18-connect",
    representative = "mean_abs"
  )
  expect_s4_class(am, "LogicalNeuroVol")
  expect_equal(dim(am), dim3)
  expect_true(all(as.array(am)[4:5, 4:5, 4:5]))
  expect_false(as.array(am)[1L, 1L, 1L])
})

# ---------------------------------------------------------------------------
# 6. read_vol_list with mask / mismatched dims
# ---------------------------------------------------------------------------

test_that("read_vol_list with mask returns SparseNeuroVec of masked voxels", {
  set.seed(41)
  v1 <- make_vol(c(4L, 4L, 3L))
  v2 <- make_vol(c(4L, 4L, 3L))
  f1 <- make_temp_nifti(v1, ".nii")
  f2 <- make_temp_nifti(v2, ".nii")
  on.exit(unlink(c(f1, f2)), add = TRUE)

  mask_l <- array(TRUE, c(4L, 4L, 3L))
  mask_l[1L, 1L, 1L] <- FALSE
  out <- read_vol_list(c(f1, f2), mask = mask_l)

  expect_s4_class(out, "SparseNeuroVec")
  expect_equal(dim(out), c(4L, 4L, 3L, 2L))
  expect_equal(length(indices(out)), sum(mask_l))
})

test_that("read_vol_list errors when volume dimensions disagree", {
  f1 <- make_temp_nifti(make_vol(c(4L, 4L, 3L)), ".nii")
  f2 <- make_temp_nifti(make_vol(c(5L, 4L, 3L)), ".nii")
  on.exit(unlink(c(f1, f2)), add = TRUE)

  expect_error(read_vol_list(c(f1, f2)), "same dimensions")
})

# ---------------------------------------------------------------------------
# 7. read_vec mode edges
# ---------------------------------------------------------------------------

test_that("read_vec mmap succeeds; mmap+indices and bigvec-without-mask error", {
  set.seed(51)
  vec <- make_vec(c(4L, 4L, 3L), ntime = 2L)
  vf <- tempfile(fileext = ".nii")
  on.exit(unlink(vf), add = TRUE)
  write_vec(vec, vf)

  mv <- read_vec(vf, mode = "mmap")
  expect_s4_class(mv, "MappedNeuroVec")
  expect_equal(dim(mv), dim(vec))

  expect_error(
    read_vec(vf, mode = "mmap", indices = 1L),
    "indices"
  )
  expect_error(
    read_vec(vf, mode = "bigvec"),
    "mask"
  )
})

# ---------------------------------------------------------------------------
# 8. patch_set with LogicalNeuroVol mask
# ---------------------------------------------------------------------------

test_that("patch_set with LogicalNeuroVol mask returns patches; even dims error", {
  set.seed(61)
  vol <- make_vol(c(6L, 6L, 6L))
  # Sparse centers so length is deterministic and tiny
  m_arr <- array(FALSE, dim(vol))
  m_arr[2L, 2L, 2L] <- TRUE
  m_arr[4L, 4L, 4L] <- TRUE
  mask <- LogicalNeuroVol(m_arr, space(vol))

  ps <- patch_set(vol, dims = c(3L, 3L, 3L), mask = mask)
  expect_equal(length(ps), 2L)
  expect_equal(length(ps[[1L]]), 27L)
  expect_true(!is.null(attr(ps[[1L]], "idx")))

  expect_error(patch_set(vol, dims = c(2L, 3L, 3L), mask = mask), "odd")
})

# ---------------------------------------------------------------------------
# 9. SparseNeuroVol Arith
# ---------------------------------------------------------------------------

test_that("SparseNeuroVol Arith with SparseNeuroVol and DenseNeuroVol", {
  sp <- make_space(c(4L, 4L, 3L))
  idx <- c(1L, 5L, 10L)
  sv1 <- SparseNeuroVol(c(2, 4, 6), sp, indices = idx)
  sv2 <- SparseNeuroVol(c(1, 1, 1), sp, indices = idx)

  diff <- sv1 - sv2
  expect_s4_class(diff, "SparseNeuroVol")
  expect_equal(as.vector(diff@data)[idx], c(1, 3, 5))

  sum_sv <- sv1 + sv2
  expect_s4_class(sum_sv, "SparseNeuroVol")
  expect_equal(as.vector(sum_sv@data)[idx], c(3, 5, 7))

  dv <- DenseNeuroVol(array(1, c(4L, 4L, 3L)), sp)
  prod_sd <- sv1 * dv
  expect_s4_class(prod_sd, "DenseNeuroVol")
  expect_equal(as.array(prod_sd)[idx], c(2, 4, 6))

  sum_ds <- dv + sv1
  expect_s4_class(sum_ds, "DenseNeuroVol")
  expect_equal(as.array(sum_ds)[idx], c(3, 5, 7))
  # Outside sparse support: dense operand remains
  expect_equal(as.array(sum_ds)[2L], 1)
})
