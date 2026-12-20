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

test_that("an inclusive radius survives the rounding of a rotated affine", {
  # Review of PR #73: NeuroSpace stores a 45-degree rotation with a step of
  # 1.00000002661 mm, so a 1 mm radius lost the face neighbours.
  for (deg in c(0, 30, 45, 90)) {
    th <- deg * pi / 180
    aff <- diag(4)
    aff[1:2, 1:2] <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
    n <- c(5L, 1L, 1L)
    sp <- NeuroSpace(n, trans = aff)
    cl <- ClusteredNeuroVol(LogicalNeuroVol(array(TRUE, n), sp), 1:5)
    x <- ClusteredNeuroVec(rbind(1:5, 1:5), cl)
    got <- unname(values(cluster_searchlight_series(x, radius = 1)[[3]])[1, ])
    expect_equal(got[1], 3, info = paste(deg, "degrees"))
    expect_setequal(got, 2:4)
    # a neighbour meaningfully beyond the radius stays out
    got2 <- unname(values(cluster_searchlight_series(x, radius = 0.999)[[3]])[1, ])
    expect_equal(got2, 3, info = paste(deg, "degrees, radius 0.999"))
    got3 <- unname(values(cluster_searchlight_series(x, radius = 1.999)[[3]])[1, ])
    expect_setequal(got3, 2:4)
  }
})

test_that("window names follow each cluster's own id, not label_map order", {
  d <- c(3L, 2L, 2L)
  cv <- ClusteredNeuroVol(LogicalNeuroVol(array(TRUE, d), NeuroSpace(d)),
                          rep(c(10L, 20L), 6), label_map = list(B = 20L, A = 10L))
  x <- ClusteredNeuroVec(cbind(101:104, 201:204), cv)
  w <- cluster_searchlight_series(x, k = 1)
  # columns of x@ts are in increasing id order: id 10 holds 101:104
  expect_equal(unname(values(w[["A"]])[, 1]), as.numeric(101:104))
  expect_equal(unname(values(w[["B"]])[, 1]), as.numeric(201:204))
  w2 <- cluster_searchlight_series(x, k = 2)
  expect_equal(colnames(values(w2[["A"]])), c("A", "B"))
})
