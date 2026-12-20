# Regression tests for the 2026-12-20 audit, findings VOL-10 and FILTER-10.
#
# Kernel() is documented to evaluate FUN at "the distance from the center of
# the kernel" but evaluated it at |offset * vdim| - 0.5 per axis, so a
# dnorm(sd = 1) kernel on 1 mm voxels had half the Gaussian's centre weight.
# embed_kernel() wrapped taps that overhang the volume onto the opposite face.

# Centre-to-centre distance in real units, computed from the voxel offsets.
ref_weights <- function(k, vdim, FUN, ...) {
  d <- sqrt(rowSums(sweep(k@voxels, 2, vdim, "*")^2))
  w <- FUN(d, ...)
  w / sum(w)
}

test_that("Kernel() weights are FUN of the centre-to-centre distance", {
  cases <- list(
    list(kd = c(3, 3, 3), vd = c(1, 1, 1), sd = 1),
    list(kd = c(3, 3, 3), vd = c(2, 2, 2), sd = 1),
    list(kd = c(5, 3, 7), vd = c(1, 2, 3), sd = 2.5)
  )
  for (cs in cases) {
    k <- Kernel(cs$kd, cs$vd, FUN = dnorm, sd = cs$sd)
    lbl <- paste("kerndim", paste(cs$kd, collapse = "x"), "vdim", paste(cs$vd, collapse = ","))
    expect_equal(k@weights, ref_weights(k, cs$vd, dnorm, sd = cs$sd),
                 tolerance = 1e-12, info = lbl)
    expect_equal(unname(k@coords), unname(sweep(k@voxels, 2, cs$vd, "*")), info = lbl)
  }

  # The audit's ratio check: 2 mm voxels, face neighbour 2 mm from the centre.
  k <- Kernel(c(3, 3, 3), c(2, 2, 2), FUN = dnorm, sd = 1)
  ctr <- which(rowSums(abs(k@voxels)) == 0)
  face <- which(k@voxels[, 1] == 1 & k@voxels[, 2] == 0 & k@voxels[, 3] == 0)
  expect_equal(k@weights[ctr] / k@weights[face], dnorm(0) / dnorm(2), tolerance = 1e-12)

  # FUN = identity exposes the distances themselves.
  k1 <- Kernel(c(5, 5, 5), c(1, 1, 1), FUN = function(d) d)
  used <- k1@weights * sum(sqrt(rowSums(k1@voxels^2)))
  expect_equal(used, sqrt(rowSums(k1@voxels^2)), tolerance = 1e-12)
})

test_that("embed_kernel() keeps a kernel at the volume edge inside the volume", {
  sp <- NeuroSpace(c(8L, 8L, 8L))
  k <- Kernel(c(3, 3, 3), c(1, 1, 1), FUN = dnorm, sd = 1)
  for (cv in list(c(4, 4, 4), c(8, 4, 4), c(1, 4, 4), c(1, 1, 1), c(8, 8, 8))) {
    e <- as.array(embed_kernel(k, sp, cv, weight = 2))
    # plain-R reference: place each tap's weight at centre + offset if inside
    ref <- array(0, c(8, 8, 8))
    for (r in seq_len(nrow(k@voxels))) {
      p <- cv + k@voxels[r, ]
      if (all(p >= 1 & p <= 8)) ref[p[1], p[2], p[3]] <- 2 * k@weights[r]
    }
    expect_equal(e, ref, tolerance = 1e-12, ignore_attr = TRUE,
                 info = paste(cv, collapse = ","))
  }
})
