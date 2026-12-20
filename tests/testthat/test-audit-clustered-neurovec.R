# Regression tests for the 2026-12-20 audit: ClusteredNeuroVec with cluster ids
# that are not exactly 1..K. The reference is a brute-force mean over each
# cluster's voxels in the plain 4-D array.

audit_cvec_fixture <- function(ids) {
  d <- c(5L, 4L, 3L)
  nt <- 6L
  # LAS image with an offset, so a dropped affine or origin shows up
  aff <- diag(c(-2, 2, 2, 1))
  aff[1:3, 4] <- c(90, -126, -72)
  sp3 <- NeuroSpace(d, trans = aff)
  sp4 <- NeuroSpace(c(d, nt), trans = aff)
  set.seed(11)
  arr <- array(rnorm(prod(d) * nt), c(d, nt))
  mask_arr <- array(FALSE, d)
  mask_arr[2:5, 1:3, 1:3] <- TRUE
  mask_idx <- which(mask_arr)
  lab <- rep_len(ids, length(mask_idx))
  cvol <- ClusteredNeuroVol(LogicalNeuroVol(mask_arr, sp3), lab)
  list(
    vec = NeuroVec(arr, sp4),
    cvol = cvol,
    vox_by_time = matrix(arr, prod(d), nt),
    mask_idx = mask_idx,
    lab = lab,
    d = d,
    nt = nt,
    aff = aff
  )
}

# Mean series of the cluster that mask voxel `v` (a linear index) belongs to.
audit_cluster_mean <- function(fx, v) {
  members <- fx$mask_idx[fx$lab == fx$lab[match(v, fx$mask_idx)]]
  colMeans(fx$vox_by_time[members, , drop = FALSE])
}

# The whole volume at time t: each mask voxel holds its cluster's mean.
audit_cluster_volume <- function(fx, t) {
  out <- rep(NA_real_, prod(fx$d))
  for (v in fx$mask_idx) {
    out[v] <- audit_cluster_mean(fx, v)[t]
  }
  out
}

# ids with a gap, without a 1, atlas-style, and assigned out of order
for (ids in list(c(2L, 3L, 4L), c(1L, 3L, 4L), c(10L, 20L, 30L), c(30L, 10L, 20L))) {
  local({
    ids <- ids
    lbl <- paste(ids, collapse = ",")
    test_that(paste0("ClusteredNeuroVec follows the cluster for ids ", lbl), {
      fx <- audit_cvec_fixture(ids)
      cv <- ClusteredNeuroVec(fx$vec, fx$cvol)
      # one voxel from every cluster
      for (v in fx$mask_idx[match(ids, fx$lab)]) {
        g <- arrayInd(v, fx$d)
        expect_equal(
          as.numeric(series(cv, g[1], g[2], g[3])),
          audit_cluster_mean(fx, v)
        )
        expect_equal(
          as.numeric(cv[g[1], g[2], g[3], 1:fx$nt]),
          audit_cluster_mean(fx, v)
        )
      }
      expect_equal(
        as.vector(as.array(cv[,,, 2])),
        audit_cluster_volume(fx, 2)
      )
    })
  })
}

test_that("ClusteredNeuroVec built from a matrix maps voxels to its columns", {
  fx <- audit_cvec_fixture(c(10L, 20L, 30L))
  ts <- cbind(rep(1, fx$nt), rep(2, fx$nt), rep(3, fx$nt)) * seq_len(fx$nt)
  cv <- ClusteredNeuroVec(ts, fx$cvol)
  # columns are the clusters in increasing id order: 10, 20, 30
  for (k in 1:3) {
    v <- fx$mask_idx[match(c(10L, 20L, 30L)[k], fx$lab)]
    g <- arrayInd(v, fx$d)
    expect_equal(as.numeric(series(cv, g[1], g[2], g[3])), ts[, k])
  }
  # a matrix whose columns do not match the clusters is refused
  expect_error(ClusteredNeuroVec(ts[, 1:2], fx$cvol), "cluster")
})

test_that("sub_clusters() on a ClusteredNeuroVec can be applied twice", {
  fx <- audit_cvec_fixture(1:4)
  cv <- ClusteredNeuroVec(fx$vec, fx$cvol)
  s1 <- sub_clusters(cv, c(2L, 4L))
  s2 <- sub_clusters(s1, 4L)

  in4 <- fx$mask_idx[fx$lab == 4L]
  in2 <- fx$mask_idx[fx$lab == 2L]
  g4 <- arrayInd(in4[1], fx$d)
  g2 <- arrayInd(in2[1], fx$d)

  expect_equal(
    as.numeric(series(s1, g4[1], g4[2], g4[3])),
    audit_cluster_mean(fx, in4[1])
  )
  expect_equal(
    as.numeric(series(s1, g2[1], g2[2], g2[3])),
    audit_cluster_mean(fx, in2[1])
  )
  # second call: cluster 4 keeps its series, cluster 2 is gone
  expect_equal(
    as.numeric(series(s2, g4[1], g4[2], g4[3])),
    audit_cluster_mean(fx, in4[1])
  )
  expect_true(all(is.na(series(s2, g2[1], g2[2], g2[3]))))
  expect_equal(sum(s2@cl_map > 0L), length(in4))
})

test_that("sub_clusters() on a ClusteredNeuroVec handles atlas-style ids", {
  fx <- audit_cvec_fixture(c(10L, 20L, 30L))
  cv <- ClusteredNeuroVec(fx$vec, fx$cvol)
  sub <- sub_clusters(cv, c(30L, 10L))
  for (id in c(10L, 30L)) {
    v <- fx$mask_idx[match(id, fx$lab)]
    g <- arrayInd(v, fx$d)
    expect_equal(
      as.numeric(series(sub, g[1], g[2], g[3])),
      audit_cluster_mean(fx, v)
    )
  }
  v20 <- fx$mask_idx[match(20L, fx$lab)]
  g20 <- arrayInd(v20, fx$d)
  expect_true(all(is.na(series(sub, g20[1], g20[2], g20[3]))))
})

test_that("space(<ClusteredNeuroVec>) keeps the origin and affine of its data", {
  fx <- audit_cvec_fixture(c(10L, 20L, 30L))
  cv <- ClusteredNeuroVec(fx$vec, fx$cvol)
  sp <- space(cv)
  expect_equal(dim(sp), c(fx$d, fx$nt))
  expect_equal(unname(trans(sp)), unname(fx$aff))
  expect_equal(as.numeric(origin(sp)), c(90, -126, -72))
  # world position of voxel (2, 1, 1): x decreases along i in an LAS image
  expect_equal(
    as.numeric(grid_to_coord(sp, matrix(c(2, 1, 1), 1))),
    c(88, -126, -72)
  )
  # and after sub_clusters()
  expect_equal(unname(trans(space(sub_clusters(cv, 20L)))), unname(fx$aff))
})

# Review of PR #72: column names of as.matrix() followed label_map order
# while the columns are in ascending id order.
test_that("as.matrix(<ClusteredNeuroVec>) names each column after its own id", {
  d <- c(2L, 2L, 3L)
  cv <- ClusteredNeuroVol(LogicalNeuroVol(array(TRUE, d), NeuroSpace(d)),
                          rep(c(10L, 20L), 6), label_map = list(B = 20L, A = 10L))
  x <- ClusteredNeuroVec(cbind(101:104, 201:204), cv)
  m <- as.matrix(x)
  expect_setequal(colnames(m), c("A", "B"))
  expect_equal(unname(m[, "A"]), 101:104) # id 10, the lower id: first column
  expect_equal(unname(m[, "B"]), 201:204)
  expect_equal(unname(m[, "A"]), unname(as.matrix(sub_clusters(x, "A"))[, 1]))
  # label_map already in id order is unchanged
  cv2 <- ClusteredNeuroVol(LogicalNeuroVol(array(TRUE, d), NeuroSpace(d)),
                           rep(c(10L, 20L), 6), label_map = list(A = 10L, B = 20L))
  expect_identical(colnames(as.matrix(ClusteredNeuroVec(cbind(101:104, 201:204), cv2))), c("A", "B"))
})
