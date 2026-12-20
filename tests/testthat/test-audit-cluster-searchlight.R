# Regression tests for the 2026-12-20 audit, finding VOL-6.
#
# cluster_searchlight_series() documents `radius` in mm and promises the seed
# cluster as the first column, but measured centroid distances in voxels and
# returned radius neighbours in cluster order.

# One-voxel clusters; voxel i (and so cluster i) carries the value i.
one_voxel_clusters <- function(dims, spc) {
  ids <- seq_len(prod(dims))
  sp3 <- NeuroSpace(dims, spacing = spc)
  sp4 <- NeuroSpace(c(dims, 2L), spacing = spc)
  list(vec = DenseNeuroVec(array(rep(as.numeric(ids), 2), c(dims, 2L)), sp4),
       cv = ClusteredNeuroVol(LogicalNeuroVol(array(TRUE, dims), sp3), ids),
       grid = as.matrix(expand.grid(seq_len(dims[1]), seq_len(dims[2]), seq_len(dims[3]))),
       spc = spc)
}

# Plain-R distances in mm between voxel centres of an axis-aligned grid.
mm_dist <- function(grid, spc) unname(as.matrix(stats::dist(sweep(grid, 2, spc, "*"))))

seeds_of <- function(w) unname(vapply(w, function(r) values(r)[1, 1], numeric(1)))

test_that("radius is in mm on 3 mm voxels, with the seed first", {
  x <- one_voxel_clusters(c(6L, 1L, 1L), c(3, 3, 3))
  w <- cluster_searchlight_series(x$vec, x$cv, radius = 3)
  got <- unname(values(w[[3]])[1, ])
  expect_equal(got[1], 3)
  expect_setequal(got, c(2, 3, 4))
  expect_equal(unname(values(cluster_searchlight_series(x$vec, x$cv, radius = 1)[[3]])[1, ]), 3)
  expect_equal(seeds_of(w), as.numeric(1:6))
})

test_that("k nearest and radius neighbours follow mm distance on anisotropic voxels", {
  dims <- c(4L, 3L, 5L)
  spc <- c(4, 1.5, 1)
  x <- one_voxel_clusters(dims, spc)
  D <- mm_dist(x$grid, spc)
  K <- prod(dims)

  wk <- cluster_searchlight_series(x$vec, x$cv, k = 5L)
  for (s in seq_len(K)) {
    got <- unname(values(wk[[s]])[1, ])
    expect_equal(got[1], s)
    # the k smallest mm distances (ties make the identity of the last one
    # arbitrary, so compare distances, not cluster ids)
    expect_equal(sort(D[s, got]), sort(D[s, ])[1:5], info = paste("seed", s))
  }

  for (r in c(1, 1.6, 4.5)) {
    wr <- cluster_searchlight_series(x$vec, x$cv, radius = r)
    for (s in seq_len(K)) {
      got <- unname(values(wr[[s]])[1, ])
      expect_equal(got[1], s)
      expect_setequal(got, which(D[s, ] <= r + 1e-9))
      expect_false(is.unsorted(D[s, got]), info = paste("radius", r, "seed", s))
    }
  }
})

test_that("the 3x1x3 anisotropic case from the audit picks the 1 mm neighbours", {
  x <- one_voxel_clusters(c(3L, 1L, 3L), c(4, 1, 1))
  got <- unname(values(cluster_searchlight_series(x$vec, x$cv, k = 3)[[5]])[1, ])
  expect_equal(got[1], 5)
  expect_setequal(got, c(2, 5, 8))
})
