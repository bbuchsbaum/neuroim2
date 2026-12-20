# Audit 2026-12-20, SPACES-1 / RESAMPLE-3: downsample() must return an affine
# that says where the box-averaged data are.
#
# These tests check placement, not a formula. The references are:
#   * the NIfTI definition of a voxel's world position, affine %*% c(i, j, k, 1)
#     with 0-based i, j, k, applied to the affine the result reports;
#   * the centre of mass of a smooth blob, which box averaging cannot move;
#   * the outer faces of the field of view, which box averaging keeps.

audit_world <- function(sp) {
  d <- dim(sp)[1:3]
  g0 <- as.matrix(expand.grid(0:(d[1] - 1), 0:(d[2] - 1), 0:(d[3] - 1)))
  (cbind(g0, 1) %*% t(trans(sp)))[, 1:3, drop = FALSE]
}

audit_com <- function(arr, sp) {
  w <- audit_world(sp)
  v <- as.vector(arr)
  colSums(w * v) / sum(v)
}

audit_blob <- function(d, centre, sigma) {
  g <- as.matrix(expand.grid(seq_len(d[1]), seq_len(d[2]), seq_len(d[3])))
  r2 <- rowSums(sweep(g, 2, centre)^2)
  array(exp(-r2 / (2 * sigma^2)), d)
}

audit_affines <- function() {
  th <- 0.3
  rot <- rbind(c(cos(th), -sin(th), 0), c(sin(th), cos(th), 0), c(0, 0, 1))
  oblique <- diag(4)
  oblique[1:3, 1:3] <- rot %*% diag(c(2, 2, 3))
  oblique[1:3, 4] <- c(-40, -30, 12)
  list(
    ras_aniso = rbind(c(2, 0, 0, -30), c(0, 3, 0, 20), c(0, 0, 1.5, 5), c(0, 0, 0, 1)),
    las_flip_x = rbind(c(-2, 0, 0, 90), c(0, 2, 0, -126), c(0, 0, 2, -72), c(0, 0, 0, 1)),
    flip_yz = rbind(c(3, 0, 0, 0), c(0, -3, 0, 100), c(0, 0, -2.5, 60), c(0, 0, 0, 1)),
    permuted = rbind(c(0, 0, 1.5, -40), c(0, -1.5, 0, 25), c(1.5, 0, 0, 5), c(0, 0, 0, 1)),
    oblique = oblique
  )
}

# Size of a voxel step in world units, for expressing tolerances in voxels.
audit_voxel_norms <- function(aff) sqrt(colSums(aff[1:3, 1:3]^2))

test_that("downsample() keeps a blob's world centre of mass (DenseNeuroVol)", {
  d <- c(30L, 32L, 26L)
  blob <- audit_blob(d, centre = c(13.3, 17.6, 12.2), sigma = 3)
  cases <- list(
    list(args = list(factor = 0.5), label = "factor 0.5"),
    list(args = list(factor = 1 / 3), label = "factor 1/3 (non-integer blocks)"),
    list(args = list(factor = 0.4), label = "factor 0.4 (non-integer blocks)"),
    list(args = list(outdim = c(15L, 16L, 13L)), label = "outdim")
  )
  for (nm in names(audit_affines())) {
    aff <- audit_affines()[[nm]]
    sp <- NeuroSpace(d, trans = aff)
    vol <- DenseNeuroVol(blob, sp)
    before <- audit_com(blob, sp)
    for (cs in cases) {
      out <- do.call(downsample, c(list(vol), cs$args))
      after <- audit_com(as.array(out), space(out))
      # 0.05 of the smallest source voxel; the defect moved the blob by 0.5 to
      # 1.5 source voxels.
      expect_lt(max(abs(after - before)), 0.05 * min(audit_voxel_norms(aff)),
                label = paste("centre-of-mass shift,", nm, cs$label))
    }
  }
})

test_that("downsample() of a world-coordinate ramp returns each voxel's reported position", {
  # A box mean of a linear function is the function at the box centre, so with
  # whole-voxel blocks the downsampled value IS the true world coordinate of
  # the output voxel and must equal what the returned affine reports.
  dims <- list(c(12L, 18L, 8L), c(20L, 14L, 16L))
  for (nm in names(audit_affines())) {
    aff <- audit_affines()[[nm]]
    for (d in dims) {
      sp <- NeuroSpace(d, trans = aff)
      w <- audit_world(sp)
      for (ax in 1:3) {
        out <- downsample(DenseNeuroVol(array(w[, ax], d), sp), factor = 0.5)
        expect_equal(as.vector(as.array(out)), audit_world(space(out))[, ax],
                     tolerance = 1e-6,
                     label = paste("ramp value,", nm, paste(d, collapse = "x"), "axis", ax))
      }
    }
  }
})

test_that("downsample() places odd and mixed-parity grids correctly", {
  # The old affine was right only when input and output dims were both odd;
  # its error changed sign with the parity of each axis.
  aff <- rbind(c(-2, 0, 0, 90), c(0, 2, 0, -126), c(0, 0, 2, -72), c(0, 0, 0, 1))
  for (d in list(c(21L, 27L, 15L), c(10L, 12L, 14L), c(9L, 15L, 21L))) {
    sp <- NeuroSpace(d, trans = aff)
    w <- audit_world(sp)
    f <- if (all(d %% 3L == 0L)) 1 / 3 else 0.5
    for (ax in 1:3) {
      out <- downsample(DenseNeuroVol(array(w[, ax], d), sp), factor = f)
      fac <- d / dim(out)
      # Whole-voxel blocks are exact. A fractional block weights its two end
      # voxels by overlap; the weighted mean of voxel centres then differs
      # from the block centre by at most 1 / (8 * fac) source voxels per axis.
      bound <- if (all(abs(fac - round(fac)) < 1e-12)) 1e-6 else
        sum(abs(aff[ax, 1:3]) / (8 * fac)) + 1e-6
      expect_lte(max(abs(as.vector(as.array(out)) - audit_world(space(out))[, ax])), bound,
                 label = paste("ramp residual,", paste(d, collapse = "x"), "axis", ax))
    }
  }
})

test_that("downsample() keeps the outer faces of the field of view", {
  # Output voxels tile exactly the volume the input voxels tiled, so the two
  # opposite outer corners (voxel coordinates -0.5 and dim - 0.5) do not move.
  for (nm in names(audit_affines())) {
    aff <- audit_affines()[[nm]]
    for (d in list(c(30L, 32L, 26L), c(21L, 27L, 15L))) {
      sp <- NeuroSpace(d, trans = aff)
      vol <- DenseNeuroVol(array(1, d), sp)
      for (f in c(0.5, 0.4)) {
        out <- downsample(vol, factor = f)
        t_out <- trans(space(out))
        expect_equal((t_out %*% c(-0.5, -0.5, -0.5, 1))[1:3],
                     (aff %*% c(-0.5, -0.5, -0.5, 1))[1:3], tolerance = 1e-6,
                     label = paste("low corner,", nm, f))
        expect_equal((t_out %*% c(dim(out) - 0.5, 1))[1:3],
                     (aff %*% c(d - 0.5, 1))[1:3], tolerance = 1e-6,
                     label = paste("high corner,", nm, f))
      }
    }
  }
})

test_that("downsample() places DenseNeuroVec data where its affine says", {
  d <- c(30L, 32L, 26L)
  blob <- audit_blob(d, centre = c(13.3, 17.6, 12.2), sigma = 3)
  for (nm in c("ras_aniso", "las_flip_x", "oblique")) {
    aff <- audit_affines()[[nm]]
    sp4 <- NeuroSpace(c(d, 2L), trans = aff)
    vec <- DenseNeuroVec(array(c(blob, 2 * blob), c(d, 2L)), sp4)
    before <- audit_com(blob, sp4)
    for (f in c(0.5, 0.4)) {
      out <- downsample(vec, factor = f)
      for (t in 1:2) {
        after <- audit_com(as.array(out)[, , , t], space(out))
        expect_lt(max(abs(after - before)), 0.05 * min(audit_voxel_norms(aff)),
                  label = paste("DenseNeuroVec centre-of-mass shift,", nm, f, "volume", t))
      }
    }
  }
  # exact check on a ramp
  aff <- audit_affines()$las_flip_x
  d <- c(12L, 18L, 8L)
  sp4 <- NeuroSpace(c(d, 2L), trans = aff)
  w <- audit_world(sp4)
  out <- downsample(DenseNeuroVec(array(rep(w[, 1], 2), c(d, 2L)), sp4), factor = 0.5)
  expect_equal(as.vector(as.array(out)[, , , 2]), audit_world(space(out))[, 1], tolerance = 1e-6)
})

test_that("downsample() places SparseNeuroVec data where its affine says", {
  d <- c(30L, 32L, 26L)
  blob <- audit_blob(d, centre = c(13.3, 17.6, 12.2), sigma = 3)
  full <- array(TRUE, d)
  for (nm in c("ras_aniso", "las_flip_x", "oblique")) {
    aff <- audit_affines()[[nm]]
    sp4 <- NeuroSpace(c(d, 2L), trans = aff)
    svec <- SparseNeuroVec(array(c(blob, 2 * blob), c(d, 2L)), sp4, full)
    before <- audit_com(blob, sp4)
    for (f in c(0.5, 0.4)) {
      out <- downsample(svec, factor = f)
      dense_out <- as.array(as.dense(out))
      for (t in 1:2) {
        after <- audit_com(dense_out[, , , t], space(out))
        expect_lt(max(abs(after - before)), 0.05 * min(audit_voxel_norms(aff)),
                  label = paste("SparseNeuroVec centre-of-mass shift,", nm, f, "volume", t))
      }
    }
  }
  # exact check on a ramp
  aff <- audit_affines()$las_flip_x
  d <- c(12L, 18L, 8L)
  sp4 <- NeuroSpace(c(d, 2L), trans = aff)
  w <- audit_world(sp4)
  svec <- SparseNeuroVec(array(rep(w[, 1], 2), c(d, 2L)), sp4, array(TRUE, d))
  out <- downsample(svec, factor = 0.5)
  expect_equal(as.vector(as.array(as.dense(out))[, , , 2]), audit_world(space(out))[, 1],
               tolerance = 1e-6)
})

test_that("a full-mask SparseNeuroVec downsamples to the same values as the dense image", {
  # Brute-force box mean with fractional edge weights: output voxel m covers
  # the input interval [(m - 1) * f, m * f) on each axis, f = old_n / new_n.
  ref_boxmean <- function(a, new_dims) {
    d <- dim(a)
    W <- lapply(1:3, function(ax) {
      f <- d[ax] / new_dims[ax]
      M <- matrix(0, new_dims[ax], d[ax])
      for (m in seq_len(new_dims[ax])) {
        for (v in seq_len(d[ax])) M[m, v] <- max(0, min(m * f, v) - max((m - 1) * f, v - 1))
      }
      M
    })
    out <- array(NA_real_, new_dims)
    for (i in seq_len(new_dims[1])) for (j in seq_len(new_dims[2])) for (k in seq_len(new_dims[3])) {
      w <- outer(outer(W[[1]][i, ], W[[2]][j, ]), W[[3]][k, ])
      out[i, j, k] <- sum(w * a) / sum(w)
    }
    out
  }

  set.seed(20261220)
  d <- c(10L, 13L, 7L)
  a <- array(rnorm(prod(d) * 2), c(d, 2L))
  sp4 <- NeuroSpace(c(d, 2L), spacing = c(2, 2, 2))
  for (f in c(0.5, 0.4)) {
    dense_out <- as.array(downsample(DenseNeuroVec(a, sp4), factor = f))
    sparse <- downsample(SparseNeuroVec(a, sp4, array(TRUE, d)), factor = f)
    sparse_out <- as.array(as.dense(sparse))
    nd <- dim(dense_out)[1:3]
    for (t in 1:2) {
      ref <- ref_boxmean(a[, , , t], nd)
      expect_equal(dense_out[, , , t], ref, tolerance = 1e-10,
                   label = paste("dense vs brute force, factor", f))
      expect_equal(sparse_out[, , , t], ref, tolerance = 1e-10,
                   label = paste("sparse vs brute force, factor", f))
    }
  }
})

test_that("SparseNeuroVec downsampling averages only in-mask voxels with fractional blocks", {
  # 5 -> 2 on every axis: output 1 covers input [0, 2.5), output 2 covers
  # [2.5, 5). Input voxel 3 (interval [2, 3)) is split half and half.
  d <- c(5L, 5L, 5L)
  sp4 <- NeuroSpace(c(d, 1L), spacing = c(1, 1, 1))
  mask <- array(FALSE, d)
  mask[c(1, 3, 5), 1, 1] <- TRUE
  vals <- matrix(c(10, 30, 50), nrow = 1)
  svec <- SparseNeuroVec(vals, sp4, mask)
  out <- downsample(svec, outdim = c(2L, 2L, 2L))
  out_mask <- as.array(mask(out))
  expect_equal(which(out_mask), c(1L, 2L))
  got <- as.array(as.dense(out))[, 1, 1, 1]
  # output 1: voxel 1 (weight 1) and voxel 3 (weight 0.5); voxel 2 is not in the mask
  # output 2: voxel 3 (weight 0.5) and voxel 5 (weight 1); voxel 4 is not in the mask
  expect_equal(got, c((10 * 1 + 30 * 0.5) / 1.5, (30 * 0.5 + 50 * 1) / 1.5), tolerance = 1e-12)
})
