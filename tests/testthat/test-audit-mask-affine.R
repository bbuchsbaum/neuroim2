# Regression tests for the 2026-12-20 audit (SPACES-4, VEC-19): the mask of a
# 4-D image must carry the image's affine. The references are the affine the
# image was built with and, for files, the sform RNifti reads from disk.

audit_mask_affines <- function() {
  las <- diag(c(-2, 2, 2, 1))
  las[1:3, 4] <- c(90, -126, -72)

  th <- 20 * pi / 180
  rot <- rbind(c(cos(th), -sin(th), 0), c(sin(th), cos(th), 0), c(0, 0, 1))
  obl <- diag(4)
  obl[1:3, 1:3] <- rot %*% diag(c(-2, 2, 3))
  obl[1:3, 4] <- c(90, -126, -72)
  list(LAS = las, oblique = obl)
}

# the sform as RNifti reads it from the file, as a bare 4x4 matrix
audit_sform <- function(file) {
  img <- RNifti::readNifti(file, internal = TRUE)
  matrix(as.numeric(RNifti::xform(img, useQuaternionFirst = FALSE)), 4, 4)
}

audit_mask_d <- c(5L, 6L, 4L)
audit_mask_nt <- 3L

test_that("mask() of every 4-D vector class keeps the image affine", {
  skip_if_not_installed("mmap")
  skip_if_not_installed("RNifti")
  d <- audit_mask_d
  nt <- audit_mask_nt
  set.seed(19)
  arr <- array(rnorm(prod(d) * nt), c(d, nt))
  marr <- array(FALSE, d)
  marr[2:4, 2:5, 1:3] <- TRUE

  for (nm in names(audit_mask_affines())) {
    aff <- audit_mask_affines()[[nm]]
    sp4 <- NeuroSpace(c(d, nt), trans = aff)
    dense <- DenseNeuroVec(arr, sp4)
    f <- withr::local_tempfile(fileext = ".nii")
    write_vec(dense, f)
    disk_aff <- audit_sform(f)
    # the written file holds the affine we built (else the test proves nothing)
    expect_equal(disk_aff, aff, tolerance = 1e-5, info = nm)

    vecs <- list(
      dense = dense,
      filebacked = read_vec(f, mode = "filebacked"),
      mapped = suppressWarnings(read_vec(f, mode = "mmap")),
      read_dense = read_vec(f),
      read_sparse_array = read_vec(f, mask = marr),
      read_sparse_vector = read_vec(f, mask = as.vector(marr)),
      sparse = SparseNeuroVec(arr, sp4, mask = marr)
    )
    for (cls in names(vecs)) {
      x <- vecs[[cls]]
      info <- paste(nm, cls)
      m <- mask(x)
      expect_equal(trans(space(m)), aff, tolerance = 1e-5, info = info)
      expect_equal(trans(space(m)), trans(drop_dim(space(x))), tolerance = 1e-5, info = info)
      # world position of a voxel, via the mask and via plain affine arithmetic
      g <- c(4, 2, 3)
      expect_equal(as.numeric(grid_to_coord(m, rbind(g))), as.numeric((aff %*% c(g - 1, 1))[1:3]),
                   tolerance = 1e-5, info = info)
      expect_no_error(apply_mask(x, m))

      # a mask written to disk lands where the data are
      mf <- withr::local_tempfile(fileext = ".nii")
      write_vol(m, mf)
      expect_equal(audit_sform(mf), disk_aff, tolerance = 1e-4, info = info)
    }
  }
})
