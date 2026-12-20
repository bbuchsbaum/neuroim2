# Regression tests for the 2026-12-20 audit (VEC-5): sub_vector() with one
# volume must return a usable 4-D vector, not one whose payload lost its
# fourth dimension. The reference is the plain 4-D array, indexed along its
# fourth dimension.

audit_sv1_dims <- c(3L, 4L, 2L)
audit_sv1_nt <- 5L

# volume t holds t * 100 + voxel number, so every volume is distinct
audit_sv1_array <- function() {
  d <- audit_sv1_dims
  nvox <- prod(d)
  array(rep(seq_len(audit_sv1_nt) * 100, each = nvox) + seq_len(nvox), c(d, audit_sv1_nt))
}

audit_sv1_vecs <- function(file) {
  d <- audit_sv1_dims
  nt <- audit_sv1_nt
  arr <- audit_sv1_array()
  aff <- diag(c(-2, 2, 3, 1))
  aff[1:3, 4] <- c(10, -20, 5)
  sp <- NeuroSpace(c(d, nt), trans = aff)
  labs <- paste0("t", seq_len(nt))
  dense <- DenseNeuroVec(arr, sp, volume_labels = labs)
  write_vec(dense, file)
  out <- list(
    dense = dense,
    sparse = SparseNeuroVec(
      matrix(arr, prod(d), nt), sp,
      mask = array(TRUE, d), orientation = "voxels_x_time",
      volume_labels = labs
    )
  )
  # The memory-mapped class needs the suggested mmap package.
  if (requireNamespace("mmap", quietly = TRUE)) {
    out$mapped <- suppressWarnings(read_vec(file, mode = "mmap"))
  }
  out
}

# Everything a caller does with a one-volume vector, compared to `want`,
# the 3-D array of the volume it should hold.
audit_sv1_check_usable <- function(sv, want, info) {
  d <- audit_sv1_dims
  expect_equal(dim(sv), c(d, 1L), info = info)
  expect_true(validObject(sv), info = info)
  expect_equal(as.numeric(as.dense(sv[[1]])@.Data), as.numeric(want), info = info)
  expect_equal(as.numeric(sv[, , , 1]), as.numeric(want), info = info)
  expect_equal(as.numeric(sv[2, 3, 1, 1]), want[2, 3, 1], info = info)
  expect_equal(as.numeric(as.dense(vols(sv)[[1]])@.Data), as.numeric(want), info = info)
  expect_equal(as.numeric(series(sv, 2, 3, 1)), want[2, 3, 1], info = info)
  expect_equal(as.numeric(series(sv, 7L)), as.numeric(want)[7], info = info)
  expect_equal(unname(as.matrix(sv)), matrix(as.numeric(want), ncol = 1), info = info)
  cc <- concat(sv, sv)
  expect_equal(dim(cc), c(d, 2L), info = info)
  expect_equal(unname(as.matrix(cc)), matrix(as.numeric(want), length(want), 2), info = info)
  expect_no_error(utils::capture.output(show(sv)))
}

test_that("sub_vector() with one integer index returns a usable 4-D vector", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_sv1_vecs(f)
  arr <- audit_sv1_array()
  for (nm in names(vecs)) {
    for (t in c(1L, 3L, audit_sv1_nt)) {
      info <- paste(nm, "t =", t)
      sv <- sub_vector(vecs[[nm]], t)
      audit_sv1_check_usable(sv, arr[, , , t], info)
      expect_equal(trans(space(sv)), trans(space(vecs[[nm]])), info = info)
      if (nm != "mapped") expect_equal(volume_labels(sv), paste0("t", t), info = info)
    }
    # a double index is the same request
    expect_equal(as.matrix(sub_vector(vecs[[nm]], 2)), as.matrix(sub_vector(vecs[[nm]], 2L)), info = nm)
  }
})

test_that("sub_vector() with one volume label returns a usable 4-D vector", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_sv1_vecs(f)
  arr <- audit_sv1_array()
  for (nm in c("dense", "sparse")) {
    sv <- sub_vector(vecs[[nm]], "t4")
    audit_sv1_check_usable(sv, arr[, , , 4], nm)
    expect_equal(volume_labels(sv), "t4", info = nm)
  }
})

test_that("a one-volume block from split_blocks() is a usable 4-D vector", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_sv1_vecs(f)
  arr <- audit_sv1_array()
  blocks <- factor(c("a", "a", "b", "c", "c"))
  for (nm in names(vecs)) {
    sb <- split_blocks(vecs[[nm]], blocks)
    audit_sv1_check_usable(sb[["b"]], arr[, , , 3], paste(nm, "block b"))
    expect_equal(unname(as.matrix(sb[["c"]])), matrix(arr, ncol = audit_sv1_nt)[, 4:5], info = nm)
  }
})

test_that("sub_vector() of a NeuroVecSeq with one volume is usable", {
  d <- audit_sv1_dims
  arr <- audit_sv1_array()
  sp <- function(n) NeuroSpace(c(d, n))
  sq <- NeuroVecSeq(DenseNeuroVec(arr[, , , 1:2], sp(2)), DenseNeuroVec(arr[, , , 3:5], sp(3)))
  sv <- sub_vector(sq, 4)
  expect_equal(dim(sv), c(d, 1L))
  expect_equal(as.numeric(sv[[1]]@.Data), as.numeric(arr[, , , 4]))
  expect_equal(as.numeric(sv@vecs[[1]][[1]]@.Data), as.numeric(arr[, , , 4]))
  # item 5 pinned through [[: the order asked for, not run order
  sv <- sub_vector(sq, c(5, 1, 3))
  for (k in 1:3) {
    expect_equal(as.numeric(sv[[k]]@.Data), as.numeric(arr[, , , c(5, 1, 3)[k]]), info = k)
  }
})

test_that("sub_vector() rejects indices that are not volumes", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_sv1_vecs(f)
  for (nm in names(vecs)) {
    x <- vecs[[nm]]
    expect_error(sub_vector(x, 0), info = nm)
    expect_error(sub_vector(x, -1), info = nm)
    expect_error(sub_vector(x, c(0, 2)), info = nm)
    expect_error(sub_vector(x, integer(0)), info = nm)
    expect_error(sub_vector(x, NA_real_), info = nm)
    expect_error(sub_vector(x, audit_sv1_nt + 1), info = nm)
  }
})
