# Audit 2026-12-20, RESAMPLE-2: resample() must honour the whole affine,
# including shear (non-orthogonal axes).
#
# References are plain R: the value at each target voxel is the source image
# interpolated at solve(trans(source)) %*% trans(target) %*% c(i, j, k, 1),
# with 0-based voxel coordinates.

shear_vox0 <- function(d) {
  as.matrix(expand.grid(0:(d[1] - 1), 0:(d[2] - 1), 0:(d[3] - 1)))
}

# Source voxel coordinates (0-based, continuous) of every target voxel centre.
shear_target_in_source <- function(src_trans, targ_trans, targ_dim) {
  world <- cbind(shear_vox0(targ_dim), 1) %*% t(targ_trans)
  (world %*% t(solve(src_trans)))[, 1:3, drop = FALSE]
}

# Trilinear interpolation of `a` at 0-based coordinates `s`. Points whose
# 8-voxel cell is not wholly inside the array, by `margin` voxels, give NA.
shear_ref_trilinear <- function(a, s, margin = 0) {
  d <- dim(a)
  f <- floor(s)
  r <- s - f
  ok <- rep(TRUE, nrow(s))
  for (ax in 1:3) {
    ok <- ok & f[, ax] >= margin & f[, ax] <= d[ax] - 2 - margin
  }
  out <- rep(NA_real_, nrow(s))
  fo <- f[ok, , drop = FALSE]
  ro <- r[ok, , drop = FALSE]
  acc <- numeric(nrow(fo))
  for (dx in 0:1) for (dy in 0:1) for (dz in 0:1) {
    w <- (if (dx) ro[, 1] else 1 - ro[, 1]) *
      (if (dy) ro[, 2] else 1 - ro[, 2]) *
      (if (dz) ro[, 3] else 1 - ro[, 3])
    acc <- acc + w * a[1 + (fo[, 1] + dx) + (fo[, 2] + dy) * d[1] + (fo[, 3] + dz) * d[1] * d[2]]
  }
  out[ok] <- acc
  out
}

# Nearest neighbour. Points outside the array, or within `tie` voxels of the
# midpoint between two voxels (where rounding conventions differ), give NA.
shear_ref_nearest <- function(a, s, tie = 1e-3) {
  d <- dim(a)
  n <- floor(s + 0.5)
  ok <- n[, 1] >= 0 & n[, 1] < d[1] & n[, 2] >= 0 & n[, 2] < d[2] &
    n[, 3] >= 0 & n[, 3] < d[3]
  ok <- ok & apply(abs(abs(s - n) - 0.5), 1, min) > tie
  out <- rep(NA_real_, nrow(s))
  out[ok] <- a[1 + n[ok, 1] + n[ok, 2] * d[1] + n[ok, 3] * d[1] * d[2]]
  out
}

shear_setup <- function() {
  d <- c(11L, 14L, 9L)
  base <- diag(c(2, 3, 1.5, 1))
  base[1:3, 4] <- c(-10, 20, 5)
  g <- shear_vox0(d)
  # smooth and not linear, so a misplaced sample shows up
  a <- array(10 + 0.7 * g[, 1] - 0.4 * g[, 2] + 1.3 * g[, 3] + 0.05 * g[, 1] * g[, 2], d)
  shear <- function(amount) {
    m <- base
    m[3, 2] <- amount  # z advances `amount` mm per voxel step along j
    m
  }
  rot <- function(ax, th) {
    r <- diag(4)
    i <- setdiff(1:3, ax)
    r[i, i] <- c(cos(th), sin(th), -sin(th), cos(th))
    r
  }
  list(d = d, base = base, a = a, shear = shear,
       rotated = rot(1, 0.05) %*% rot(2, -0.04) %*% rot(3, 0.08) %*% base)
}

shear_max_err <- function(src_trans, targ_trans, a, d, targ_dim = d, interpolation = 1L) {
  src <- NeuroVol(a, NeuroSpace(d, trans = src_trans))
  targ <- NeuroSpace(targ_dim, trans = targ_trans)
  out <- suppressWarnings(resample(src, targ, interpolation = interpolation))
  s <- shear_target_in_source(src_trans, targ_trans, targ_dim)
  ref <- if (interpolation == 0L) shear_ref_nearest(a, s) else shear_ref_trilinear(a, s)
  inside <- !is.na(ref)
  list(n = sum(inside), err = max(abs(as.numeric(as.array(out))[inside] - ref[inside])))
}

test_that("resample() matches plain-R trilinear interpolation for orthogonal affines", {
  skip_if_not_installed("RNiftyReg")
  s <- shear_setup()
  # NiftyReg works in single precision; values are of order 10
  res <- shear_max_err(s$base, s$base, s$a, s$d)
  expect_gt(res$n, 500)
  expect_lt(res$err, 1e-3)

  res <- shear_max_err(s$base, s$rotated, s$a, s$d)
  expect_gt(res$n, 500)
  expect_lt(res$err, 1e-3)

  fine <- diag(4)
  fine[1:3, 4] <- s$base[1:3, 4]
  res <- shear_max_err(s$base, fine, s$a, s$d, targ_dim = c(21L, 40L, 13L))
  expect_gt(res$n, 5000)
  expect_lt(res$err, 1e-3)
})

test_that("resample() onto a sheared target matches plain-R trilinear interpolation", {
  skip_if_not_installed("RNiftyReg")
  s <- shear_setup()
  for (amount in c(0.1, 0.3, 0.8)) {
    res <- shear_max_err(s$base, s$shear(amount), s$a, s$d)
    expect_gt(res$n, 500)
    expect_lt(res$err, 1e-3, label = paste("max error, target sheared", amount))
  }
})

test_that("resample() from a sheared source matches plain-R trilinear interpolation", {
  skip_if_not_installed("RNiftyReg")
  s <- shear_setup()
  for (amount in c(0.1, 0.3, 0.8)) {
    res <- shear_max_err(s$shear(amount), s$base, s$a, s$d)
    expect_gt(res$n, 500)
    expect_lt(res$err, 1e-3, label = paste("max error, source sheared", amount))
  }
  # shear on both sides, different amounts
  res <- shear_max_err(s$shear(0.8), s$shear(-0.4), s$a, s$d)
  expect_gt(res$n, 300)
  expect_lt(res$err, 1e-3)
})

test_that("nearest-neighbour resample() picks the right voxel with sheared affines", {
  skip_if_not_installed("RNiftyReg")
  s <- shear_setup()
  # distinct integer labels, so a wrong voxel cannot agree by chance
  labels <- array(as.numeric(seq_len(prod(s$d))), s$d)
  for (pair in list(list(s$shear(0.8), s$base), list(s$base, s$shear(0.8)),
                    list(s$base, s$rotated))) {
    res <- shear_max_err(pair[[1]], pair[[2]], labels, s$d, interpolation = 0L)
    expect_gt(res$n, 500)
    expect_equal(res$err, 0)
  }
})

test_that("resample() with the default cubic interpolation puts a world ramp where the target says", {
  skip_if_not_installed("RNiftyReg")
  # A source whose value is its own world coordinate along one axis. Any
  # interpolator that reproduces linear functions must return, at each target
  # voxel, that voxel's world coordinate.
  s <- shear_setup()
  d <- c(16L, 16L, 16L)
  src_trans <- diag(c(2, 2, 2, 1))
  src_trans[1:3, 4] <- c(-16, -16, -16)
  # the target of tests/testthat/test-oblique-regression.R: x and y axes 84.3
  # degrees apart, not 90
  oblique <- matrix(c(2, 0.1, 0, -16,
                      0.1, 2, 0, -16,
                      0, 0, 2, -16,
                      0, 0, 0, 1), 4, 4, byrow = TRUE)
  world_src <- cbind(shear_vox0(d), 1) %*% t(src_trans)
  world_targ <- cbind(shear_vox0(d), 1) %*% t(oblique)
  in_src <- shear_target_in_source(src_trans, oblique, d)
  # keep target voxels at least 2 source voxels inside the source grid
  interior <- apply(in_src, 1, function(p) all(p >= 2 & p <= d - 3))
  expect_gt(sum(interior), 1000)
  for (ax in 1:3) {
    src <- NeuroVol(array(world_src[, ax], d), NeuroSpace(d, trans = src_trans))
    for (interp in c(1L, 3L)) {
      out <- resample(src, NeuroSpace(d, trans = oblique), interpolation = interp)
      expect_lt(max(abs(as.numeric(as.array(out))[interior] - world_targ[interior, ax])), 1e-3,
                label = paste("ramp error, axis", ax, "interpolation", interp))
    }
  }
})

test_that("resample_to() honours a sheared target", {
  skip_if_not_installed("RNiftyReg")
  s <- shear_setup()
  src <- NeuroVol(s$a, NeuroSpace(s$d, trans = s$base))
  targ_trans <- s$shear(0.8)
  out <- suppressWarnings(resample_to(src, NeuroSpace(s$d, trans = targ_trans), method = "linear"))
  ref <- shear_ref_trilinear(s$a, shear_target_in_source(s$base, targ_trans, s$d))
  inside <- !is.na(ref)
  expect_lt(max(abs(as.numeric(as.array(out))[inside] - ref[inside])), 1e-3)
})
