# Regression tests for the 2026-12-20 audit: selectors that name a voxel
# outside the image must raise an error, never return another voxel's data.
# In-range references are plain array indexing and index arithmetic.

audit_oob_dims <- c(5L, 6L, 4L)
audit_oob_nt <- 3L

# One distinct value per element, so a wrapped read is recognisable.
audit_oob_array <- function() {
  d <- audit_oob_dims
  array(as.numeric(seq_len(prod(d) * audit_oob_nt)), c(d, audit_oob_nt))
}

audit_oob_vecs <- function(file) {
  d <- audit_oob_dims
  nt <- audit_oob_nt
  arr <- audit_oob_array()
  sp <- NeuroSpace(c(d, nt))
  dense <- DenseNeuroVec(arr, sp)
  write_vec(dense, file)
  vox_by_time <- matrix(arr, prod(d), nt)
  out <- list(
    dense = dense,
    sparse = SparseNeuroVec(vox_by_time, sp, mask = array(TRUE, d), orientation = "voxels_x_time"),
    filebacked = read_vec(file, mode = "filebacked"),
    seq = NeuroVecSeq(dense, dense)
  )
  if (requireNamespace("mmap", quietly = TRUE)) {
    out$mapped <- read_vec(file, mode = "mmap")
  }
  if (requireNamespace("bigstatsr", quietly = TRUE)) {
    out$big <- BigNeuroVec(t(vox_by_time), sp, mask = array(TRUE, d))
  }
  out
}

test_that("series() by linear index: in-range values, and an error past the end", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_oob_vecs(f)
  nvox <- prod(audit_oob_dims)
  vox_by_time <- matrix(audit_oob_array(), nvox, audit_oob_nt)

  for (nm in names(vecs)) {
    x <- vecs[[nm]]
    reps <- if (nm == "seq") 2L else 1L
    for (v in c(1L, 7L, nvox)) {
      expect_equal(as.numeric(series(x, v)), rep(vox_by_time[v, ], reps), info = nm)
    }
    expect_error(series(x, nvox + 1L), info = nm)
    expect_error(series(x, nvox + 1), info = nm) # as a double
    expect_error(series(x, nvox + 7L), info = nm)
    expect_error(series(x, 1000L), info = nm)
    # indices that are valid on a larger grid
    expect_error(series(x, c(10L, nvox + 10L, 2L * nvox + 10L)), info = nm)
    expect_error(series(x, 0L), info = nm)
    expect_error(series(x, NA_integer_), info = nm)
  }
})

test_that("series(<DenseNeuroVec>, NA) reports the index, not a grid dimension", {
  d <- audit_oob_dims
  x <- DenseNeuroVec(audit_oob_array(), NeuroSpace(c(d, audit_oob_nt)))
  err <- expect_error(series(x, NA_integer_))
  expect_match(conditionMessage(err), "voxel ind")
  expect_no_match(conditionMessage(err), "dimension 'j'")
  err <- expect_error(series(x, prod(d) + 1L))
  expect_match(conditionMessage(err), "voxel ind")
})

test_that("series() by grid coordinate errors outside the grid", {
  f <- withr::local_tempfile(fileext = ".nii")
  vecs <- audit_oob_vecs(f)
  d <- audit_oob_dims
  arr <- audit_oob_array()

  for (nm in names(vecs)) {
    x <- vecs[[nm]]
    reps <- if (nm == "seq") 2L else 1L
    # in range: the last voxel and an interior one
    expect_equal(
      as.numeric(series(x, rbind(c(d[1], d[2], d[3])))),
      rep(arr[d[1], d[2], d[3], ], reps),
      info = nm
    )
    expect_equal(as.numeric(series(x, 2, 3, 4)), rep(arr[2, 3, 4, ], reps), info = nm)

    # one voxel past each face, and before the first voxel
    expect_error(series(x, rbind(c(d[1] + 1, 1, 1))), info = nm)
    expect_error(series(x, rbind(c(1, d[2] + 1, 1))), info = nm)
    expect_error(series(x, rbind(c(1, 1, d[3] + 1))), info = nm)
    expect_error(series(x, rbind(c(0, 1, 1))), info = nm)
    # a valid row does not hide an invalid one
    expect_error(series(x, rbind(c(1, 1, 1), c(d[1] + 1, 1, 1))), info = nm)

    expect_error(series(x, d[1] + 1, 1, 1), info = nm)
    expect_error(series(x, 1, d[2] + 1, 1), info = nm)
    expect_error(series(x, 1, 1, d[3] + 1), info = nm)
  }
})

test_that("series(<ClusteredNeuroVec>, i, j, k) errors outside the grid", {
  d <- audit_oob_dims
  sp3 <- NeuroSpace(d)
  vec <- DenseNeuroVec(audit_oob_array(), NeuroSpace(c(d, audit_oob_nt)))
  cvol <- ClusteredNeuroVol(
    LogicalNeuroVol(array(TRUE, d), sp3),
    rep_len(1:4, prod(d))
  )
  cv <- ClusteredNeuroVec(vec, cvol)
  expect_length(series(cv, d[1], d[2], d[3]), audit_oob_nt)
  expect_error(series(cv, d[1] + 1, 1, 1))
  expect_error(series(cv, 1, d[2] + 1, 1))
  expect_error(series(cv, 1, 1, d[3] + 1))
  expect_error(series(cv, 0, 1, 1))
  expect_error(series(cv, NA, 1, 1))
})

test_that("indexToGridCpp() refuses indices that are not in the array", {
  d <- c(4L, 5L, 3L)
  n <- prod(d)
  expect_equal(
    unname(neuroim2:::indexToGridCpp(c(1L, 17L, n), d)),
    unname(arrayInd(c(1L, 17L, n), d)),
    ignore_attr = TRUE
  )
  expect_error(neuroim2:::indexToGridCpp(n + 1L, d), "out of bounds")
  expect_error(neuroim2:::indexToGridCpp(c(1L, 1000L), d), "out of bounds")
  expect_error(neuroim2:::indexToGridCpp(0L, d), "out of bounds")
  expect_error(neuroim2:::indexToGridCpp(-1L, d), "out of bounds")
  expect_error(neuroim2:::indexToGridCpp(.Machine$integer.max, d), "out of bounds")
  # NA is INT_MIN in C++: it must be caught before any arithmetic on it
  expect_error(neuroim2:::indexToGridCpp(NA_integer_, d), "NA")
  expect_error(neuroim2:::indexToGridCpp(c(2L, NA_integer_), d), "NA")
})

test_that("sparse volumes reject [i, j, k] subscripts outside the volume", {
  d <- c(6L, 5L, 4L)
  set.seed(8)
  a <- array(round(runif(prod(d)), 2), d)
  a[sample.int(prod(d), 40)] <- 0
  sp <- NeuroSpace(d)
  dv <- DenseNeuroVol(a, sp)
  sv <- as.sparse(dv, which(a != 0))
  cv <- ClusteredNeuroVol(LogicalNeuroVol(a != 0, sp), rep_len(1:3, sum(a != 0)))
  lab <- array(0, d)
  lab[a != 0] <- rep_len(1:3, sum(a != 0))

  # in range: same values as the plain array
  expect_equal(as.numeric(sv[2, 3, 4]), a[2, 3, 4])
  expect_equal(as.numeric(sv[6, 5, 4]), a[6, 5, 4])
  expect_equal(unname(as.matrix(sv[2, , ])), a[2, , ])
  expect_equal(as.numeric(sv[cbind(2, 3, 4)]), a[2, 3, 4])
  expect_equal(as.numeric(cv[2, 3, 4]), lab[2, 3, 4])

  for (x in list(sv, cv)) {
    expect_error(x[7, 3, 1]) # i > dim: used to read (1, 4, 1)
    expect_error(x[1, 6, 1]) # j > dim
    expect_error(x[1, 1, 5]) # k > dim
    expect_error(x[7, , ]) # slice past the end
    expect_error(x[1, , 5])
    expect_error(x[, 6, ])
    expect_error(x[, , 5])
    expect_error(x[cbind(7, 3, 1)])
    expect_error(x[1:7, 1, 1])
  }
  # the dense volume errors on the same subscripts
  expect_error(dv[7, 3, 1])
  expect_error(dv[7, , ])
})

# Column-major linear index of 1-based grid coordinates.
audit_lin <- function(g, d) {
  unname(g[, 1] + (g[, 2] - 1) * d[1] + (g[, 3] - 1) * d[1] * d[2])
}

test_that("grid_to_index() returns the arithmetic index for points in the grid", {
  d <- c(7L, 9L, 5L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  set.seed(4)
  g <- cbind(sample.int(d[1], 50, TRUE), sample.int(d[2], 50, TRUE), sample.int(d[3], 50, TRUE))
  g <- rbind(g, c(1, 1, 1), d)
  expect_equal(as.numeric(grid_to_index(sp, g)), audit_lin(g, d))
  expect_equal(as.numeric(grid_to_index(sp, c(7, 9, 5))), prod(d))
  vol <- NeuroVol(array(0, d), sp)
  expect_equal(as.numeric(grid_to_index(vol, g)), audit_lin(g, d))
  # a 4-D space with 3-column coordinates
  sp4 <- NeuroSpace(c(d, 3L), c(2, 2, 2))
  expect_equal(as.numeric(grid_to_index(sp4, g)), audit_lin(g, d))
})

test_that("grid_to_index() errors for points outside the grid", {
  d <- c(7L, 9L, 5L)
  sp <- NeuroSpace(d, c(2, 2, 2))
  vol <- NeuroVol(array(0, d), sp)
  outside <- rbind(
    c(d[1] + 1, 1, 1), # used to wrap to (1, 2, 1)
    c(0, 1, 1), # used to return index 0
    c(1, d[2] + 1, 1),
    c(1, 0, 1),
    c(1, 1, d[3] + 1), # used to return an index past the end
    c(1, 1, 0),
    c(-3, -3, -3),
    c(500, 500, 500)
  )
  for (r in seq_len(nrow(outside))) {
    pt <- outside[r, , drop = FALSE]
    lbl <- paste(pt, collapse = ",")
    expect_error(grid_to_index(sp, pt), "outside", info = lbl)
    expect_error(grid_to_index(sp, as.numeric(pt)), "outside", info = lbl)
    expect_error(grid_to_index(vol, pt), "outside", info = lbl)
    expect_error(grid_to_index(vol, as.numeric(pt)), "outside", info = lbl)
    # one bad point among good ones
    expect_error(grid_to_index(sp, rbind(c(1, 1, 1), pt, d)), "outside", info = lbl)
  }
  expect_error(grid_to_index(sp, matrix(c(NA, 1, 1), 1)), "outside")
  expect_error(grid_to_index(sp, as.data.frame(outside)), "outside")
})

test_that("grid_to_index() truncates each coordinate on its own", {
  d <- c(7L, 9L, 5L)
  sp <- NeuroSpace(d)
  # a fractional y or z must not leak into x
  expect_equal(as.numeric(grid_to_index(sp, c(1, 2.6, 1))), audit_lin(rbind(c(1, 2, 1)), d))
  expect_equal(as.numeric(grid_to_index(sp, c(1, 1, 1.5))), 1)
  expect_equal(as.numeric(grid_to_index(sp, c(3.9, 4.2, 2.7))), audit_lin(rbind(c(3, 4, 2)), d))
  # the last voxel still holds a fractional coordinate inside it
  expect_equal(as.numeric(grid_to_index(sp, c(7.5, 9.5, 5.5))), prod(d))
  # and below the first voxel there is nothing
  expect_error(grid_to_index(sp, c(0.5, 1, 1)), "outside")
})

test_that("grid_to_index() checks 2-D and 4-D coordinates as well", {
  sp2 <- NeuroSpace(c(10L, 10L), c(1, 1))
  expect_equal(as.numeric(grid_to_index(sp2, rbind(c(1, 1), c(2, 2), c(10, 10)))), c(1, 12, 100))
  expect_error(grid_to_index(sp2, rbind(c(11, 1))), "outside")
  expect_error(grid_to_index(sp2, rbind(c(1, 1), c(1, 0))), "outside")

  d4 <- c(3L, 4L, 2L, 5L)
  sp4 <- NeuroSpace(d4)
  g4 <- rbind(c(1, 1, 1, 1), c(3, 4, 2, 5), c(2, 3, 1, 4))
  want <- g4[, 1] + (g4[, 2] - 1) * 3 + (g4[, 3] - 1) * 12 + (g4[, 4] - 1) * 24
  expect_equal(as.numeric(grid_to_index(sp4, g4)), want)
  expect_error(grid_to_index(sp4, rbind(c(4, 1, 1, 1))), "outside")
  expect_error(grid_to_index(sp4, rbind(c(1, 1, 1, 6))), "outside")
})

test_that("coord_to_index() gives NA for world points outside the image", {
  # 2 mm grid whose first voxel centre is at (-90, -126, -72)
  d <- c(91L, 109L, 91L)
  aff <- diag(c(2, 2, 2, 1))
  aff[1:3, 4] <- c(-90, -126, -72)
  sp <- NeuroSpace(d, trans = aff)
  vol <- NeuroVol(array(0, d), sp)

  # voxel centres map to themselves
  g <- rbind(c(1, 1, 1), d, c(46, 64, 37))
  world <- sweep((g - 1) * 2, 2, c(-90, -126, -72), "+")
  expect_equal(as.numeric(coord_to_index(sp, world)), audit_lin(g, d))
  # a point inside the edge voxel, 0.9 mm from its centre, is that voxel
  expect_equal(as.numeric(coord_to_index(sp, c(-90.9, -126, -72))), 1)

  outside <- rbind(
    c(92, -126, -72), # one voxel past +x: used to give voxel (1, 2, 1)
    c(-92, -126, -72), # one voxel before -x: used to give index 0
    c(0, 92, 0),
    c(0, -128, 0),
    c(0, 0, 110),
    c(0, 0, -74),
    c(500, 500, 500),
    c(-500, -500, -500) # used to give a negative index
  )
  # A world coordinate outside the field of view is NA for that row (it used
  # to wrap to another voxel, give 0 or a negative index); the other rows are
  # unaffected. Explicit voxel indices (grid_to_index) still error.
  for (r in seq_len(nrow(outside))) {
    lbl <- paste(outside[r, ], collapse = ",")
    expect_identical(coord_to_index(sp, outside[r, , drop = FALSE]), NA_integer_, info = lbl)
    expect_identical(coord_to_index(sp, outside[r, ]), NA_integer_, info = lbl)
    expect_identical(coord_to_index(vol, outside[r, , drop = FALSE]), NA_integer_, info = lbl)
  }
  expect_identical(coord_to_index(sp, outside), rep(NA_integer_, nrow(outside)))
  # a table of peaks with one point outside the field of view
  peaks <- rbind(world, outside[1, ], c(NA, 0, 0))
  want <- c(audit_lin(g, d), NA, NA)
  expect_equal(as.numeric(coord_to_index(vol, peaks)), want)
  expect_equal(as.numeric(coord_to_index(vol, as.data.frame(peaks))), want)
  expect_type(coord_to_index(vol, peaks), "integer")
  # explicit grid positions are still an error
  expect_error(grid_to_index(sp, rbind(c(92, 1, 1))), "outside")
})

# Review of PR #72: series_roi() by linear index decoded past the end with
# arrayInd(), which wraps.
test_that("series_roi() by linear index errors past the last voxel", {
  d <- c(2L, 2L, 3L)
  arr <- array(as.numeric(seq_len(prod(d) * 2L)), c(d, 2L))
  x <- DenseNeuroVec(arr, NeuroSpace(c(d, 2L)))
  roi <- series_roi(x, 12L)
  expect_equal(as.numeric(values(roi)), arr[2, 2, 3, ])
  expect_error(series_roi(x, 13L), "voxel ind")
  expect_error(series_roi(x, 0L), "voxel ind")
  expect_error(series_roi(x, c(1L, NA)), "voxel ind")
})
