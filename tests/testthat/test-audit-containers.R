# Container parity (audit 2026-12-20): every NeuroVec class must give the
# answer the plain R array gives. Findings VEC-7, VEC-8, VEC-11, HEALTH-6,
# HEALTH-7, IO-6, FILTER-8, RESAMPLE-7, RESAMPLE-11.

.audit_fixture <- function() {
  set.seed(20261220)
  D <- c(4L, 3L, 3L, 5L)
  aff <- diag(c(2, 3, 4, 1))
  aff[1:3, 4] <- c(-10, 20, 5)
  sp4 <- NeuroSpace(D, spacing = c(2, 3, 4), origin = c(-10, 20, 5), trans = aff)
  sp3 <- drop_dim(sp4)
  mask_arr <- array(runif(prod(D[1:3])) > 0.4, D[1:3])
  mask <- LogicalNeuroVol(mask_arr, sp3)
  ref <- array(round(rnorm(prod(D)), 3) + 2, D) * as.vector(mask_arr)
  fn <- tempfile(fileext = ".nii")
  dense <- DenseNeuroVec(ref, sp4, label = "lab",
                         volume_labels = paste0("v", seq_len(D[4])))
  write_vec(dense, fn, data_type = "DOUBLE")
  M <- matrix(ref, prod(D[1:3]), D[4])[which(mask_arr), , drop = FALSE]
  # MappedNeuroVec and BigNeuroVec need the suggested mmap and bigstatsr
  # packages; they are part of every check where those are installed.
  reps <- list(
    dense = dense,
    sparse = SparseNeuroVec(M, sp4, mask, orientation = "voxels_x_time"),
    mapped = if (requireNamespace("mmap", quietly = TRUE)) MappedNeuroVec(fn),
    fbacked = FileBackedNeuroVec(fn),
    big = if (requireNamespace("bigstatsr", quietly = TRUE)) BigNeuroVec(t(M), sp4, mask),
    seq = NeuroVecSeq(sub_vector(dense, 1:2), sub_vector(dense, 3:5))
  )
  reps <- Filter(Negate(is.null), reps)
  list(ref = ref, reps = reps, sp4 = sp4, sp3 = sp3, mask = mask,
       mask_arr = mask_arr, file = fn)
}

# plain array of any NeuroVec result, without S4 attributes
.plain <- function(x) {
  a <- as.array(x)
  attributes(a) <- list(dim = dim(a))
  a
}

test_that("as.array, as.vector and as.dense agree with the array for every NeuroVec class", {
  fx <- .audit_fixture()
  for (nm in names(fx$reps)) {
    x <- fx$reps[[nm]]
    expect_equal(.plain(x), fx$ref, info = nm)
    expect_equal(as.vector(x), as.vector(fx$ref), info = nm)
    d <- as.dense(x)
    expect_s4_class(d, "DenseNeuroVec")
    expect_equal(d@.Data, fx$ref, check.attributes = FALSE, info = nm)
    expect_equal(trans(space(d)), trans(fx$sp4), info = nm)
    expect_equal(as(x, "DenseNeuroVec")@.Data, fx$ref, check.attributes = FALSE, info = nm)
  }
  # labels survive densification of a sparse vector (VEC-18 f)
  sv <- fx$reps$sparse
  sv@volume_labels <- paste0("t", 1:5)
  expect_equal(volume_labels(as.dense(sv)), paste0("t", 1:5))
  expect_equal(volume_labels(as(sv, "DenseNeuroVec")), paste0("t", 1:5))
})

test_that("NeuroVec op scalar gives the array result for every class", {
  fx <- .audit_fixture()
  ops <- list(
    times = list(function(x) x * 2, function(a) a * 2),
    plus = list(function(x) x + 1, function(a) a + 1),
    rtimes = list(function(x) 2 * x, function(a) 2 * a),
    rminus = list(function(x) 1 - x, function(a) 1 - a),
    div = list(function(x) x / 4, function(a) a / 4),
    pow = list(function(x) x^2, function(a) a^2),
    neg = list(function(x) -x, function(a) -a),
    pos = list(function(x) +x, function(a) +a)
  )
  for (nm in names(fx$reps)) {
    for (op in names(ops)) {
      res <- ops[[op]][[1]](fx$reps[[nm]])
      info <- paste(nm, op)
      expect_equal(dim(res), dim(fx$ref), info = info)
      expect_equal(.plain(res), ops[[op]][[2]](fx$ref), info = info)
      if (op %in% c("neg", "pos")) {
        # unary minus and plus give a DenseNeuroVec, as for the dense class
        expect_s4_class(res, "DenseNeuroVec")
        expect_equal(trans(space(res)), trans(fx$sp4), info = info)
      } else {
        # vec op number gives the bare array, as it always did for dense
        expect_false(isS4(res), info = info)
        expect_true(is.array(res), info = info)
      }
    }
  }
  # labels kept by unary minus
  expect_equal(volume_labels(-fx$reps$dense), paste0("v", 1:5))
  if (!is.null(fx$reps$mapped)) {
    expect_equal(volume_labels(-fx$reps$mapped), paste0("v", 1:5))
  }
})

test_that("NeuroVec comparisons and ! return the logical array for every class", {
  fx <- .audit_fixture()
  for (nm in names(fx$reps)) {
    x <- fx$reps[[nm]]
    for (res_ref in list(list(x > 2, fx$ref > 2), list(2 >= x, 2 >= fx$ref),
                         list(x == 0, fx$ref == 0), list(!x, !fx$ref))) {
      expect_false(isS4(res_ref[[1]]), info = nm)
      expect_true(is.logical(res_ref[[1]]), info = nm)
      expect_equal(.plain(res_ref[[1]]), res_ref[[2]], info = nm)
    }
  }
  # vec op vec gives the logical array, as on the dense class
  other <- if (!is.null(fx$reps$mapped)) fx$reps$mapped else fx$reps$fbacked
  r <- fx$reps$sparse > other
  expect_false(isS4(r))
  expect_equal(.plain(r), fx$ref > fx$ref)
})

test_that("Math, Math2, Summary and is.na on every NeuroVec class match the array", {
  fx <- .audit_fixture()
  ref <- fx$ref
  for (nm in names(fx$reps)) {
    x <- fx$reps[[nm]]
    expect_equal(.plain(sqrt(abs(x))), sqrt(abs(ref)), info = nm)
    expect_equal(.plain(exp(x)), exp(ref), info = nm)
    expect_equal(.plain(round(x / 3, 1)), round(ref / 3, 1), info = nm)
    expect_equal(.plain(signif(x, 2)), signif(ref, 2), info = nm)
    expect_equal(cumsum(x), cumsum(as.vector(ref)), info = nm)
    expect_equal(sum(x), sum(ref), info = nm)
    expect_equal(max(x), max(ref), info = nm)
    expect_equal(min(x), min(ref), info = nm)
    expect_equal(range(x), range(ref), info = nm)
    expect_equal(prod(x), prod(ref), info = nm)
    expect_equal(.plain(is.na(x)), is.na(ref), info = nm)
    expect_equal(trans(space(exp(x))), trans(fx$sp4), info = nm)
  }
  # Math gives a DenseNeuroVec for every class, as for the dense class
  for (nm in names(fx$reps)) {
    expect_s4_class(abs(fx$reps[[nm]]), "DenseNeuroVec")
    expect_s4_class(round(fx$reps[[nm]], 1), "DenseNeuroVec")
  }
})

test_that("base idioms on op results agree with the plain array for every class", {
  # A DenseNeuroVec result has length() = number of volumes, which silently
  # breaks ifelse() and changes mean(); so op results must keep the types
  # they had on the dense class (review of the audit fixes, 2026-12-20).
  fx <- .audit_fixture()
  ref <- fx$ref
  for (nm in names(fx$reps)) {
    v <- fx$reps[[nm]]
    expect_equal(unclass(ifelse(v > 0, 1, 0)), ifelse(ref > 0, 1, 0), info = nm)
    expect_equal(unclass(ifelse(!v, 1, 0)), ifelse(!ref, 1, 0), info = nm)
    expect_equal(unclass(ifelse(v == v, 1, 0)), ifelse(ref == ref, 1, 0), info = nm)
    expect_equal(mean(v * 2), mean(ref * 2), info = nm)
    expect_equal(length(v * 2), length(ref * 2), info = nm)
    expect_equal(median(v * 2), median(ref * 2), info = nm)
    expect_equal(as.numeric(quantile(2 * v)), as.numeric(quantile(2 * ref)), info = nm)
    expect_equal(length(v > 0), length(ref > 0), info = nm)
    expect_equal(sum(v > 2), sum(ref > 2), info = nm)
    expect_equal(which(v > 2), which(ref > 2), info = nm)
  }
})

test_that("prod() of a sparse vector with a structural zero is 0, as for the array (VEC-18 l)", {
  sp4 <- NeuroSpace(c(4L, 4L, 4L, 2L), c(1, 1, 1))
  # Every other voxel is in the mask, so the array's own product reaches a
  # zero long before 80 factors of 1e10 could overflow.
  mask <- array(c(TRUE, FALSE), c(4, 4, 4))
  dat <- matrix(1e10, nrow = 2, ncol = 32)
  sv <- SparseNeuroVec(dat, sp4, mask = mask)
  expect_identical(prod(as.array(sv)), 0)
  expect_identical(prod(sv), 0)
  dat[1, 1] <- NA
  sv2 <- SparseNeuroVec(dat, sp4, mask = mask)
  expect_equal(prod(sv2, na.rm = TRUE), 0)
})

test_that("write_vec and as_nifti work for every NeuroVec class (VEC-8, HEALTH-7, IO-6)", {
  fx <- .audit_fixture()
  for (nm in names(fx$reps)) {
    f <- tempfile(fileext = ".nii")
    write_vec(fx$reps[[nm]], f, data_type = "DOUBLE")
    back <- read_vec(f)
    expect_equal(back@.Data, fx$ref, check.attributes = FALSE, info = nm)
    expect_equal(trans(space(back)), trans(fx$sp4), tolerance = 1e-6, info = nm)
    rn <- RNifti::readNifti(f)
    expect_equal(as.vector(rn), as.vector(fx$ref), info = nm)
    ni <- as_nifti(fx$reps[[nm]])
    expect_equal(as.vector(ni), as.vector(fx$ref), info = nm)
    expect_equal(dim(ni), dim(fx$ref), info = nm)
  }
})

test_that("downsample() works on every NeuroVec class (VEC-11, RESAMPLE-7)", {
  fx <- .audit_fixture()
  want <- downsample(fx$reps$dense, factor = 0.5)
  # SparseNeuroVec has its own method that averages over in-mask voxels only
  for (nm in setdiff(names(fx$reps), c("dense", "sparse"))) {
    got <- downsample(fx$reps[[nm]], factor = 0.5)
    expect_equal(dim(got), dim(want), info = nm)
    expect_equal(.plain(got), .plain(want), info = nm)
    expect_equal(trans(space(got)), trans(space(want)), info = nm)
  }
  # a clustered volume goes through its dense form instead of recursing
  cv <- ClusteredNeuroVol(fx$mask, rep(1:2, length.out = sum(fx$mask_arr)))
  expect_equal(.plain(downsample(cv, factor = 0.5)),
               .plain(downsample(as.dense(cv), factor = 0.5)))
})

test_that("gaussian_blur, bilateral_filter_4d and cgb accept every NeuroVec class (FILTER-8, RESAMPLE-11)", {
  fx <- .audit_fixture()
  want_g <- gaussian_blur(fx$reps$dense, fx$mask, sigma = 2, window = 1)
  want_b <- bilateral_filter_4d(fx$reps$dense, fx$mask, spatial_window = 1,
                                temporal_window = 1)
  g <- cgb_make_graph(fx$reps$dense, mask = fx$mask, window = 1L)
  want_c <- cgb_smooth(fx$reps$dense, g)
  for (nm in intersect(c("mapped", "fbacked", "big", "seq"), names(fx$reps))) {
    x <- fx$reps[[nm]]
    expect_equal(.plain(gaussian_blur(x, fx$mask, sigma = 2, window = 1)),
                 .plain(want_g), info = nm)
    expect_equal(.plain(bilateral_filter_4d(x, fx$mask, spatial_window = 1,
                                            temporal_window = 1)),
                 .plain(want_b), info = nm)
    expect_equal(.plain(cgb_smooth(x, cgb_make_graph(x, mask = fx$mask, window = 1L))),
                 .plain(want_c), info = nm)
  }
})

test_that("SparseNeuroVol arithmetic, comparison, Math and summaries match the dense array (U12, VOL-11, HEALTH-8)", {
  sp <- NeuroSpace(c(3L, 4L, 2L), c(2, 2, 2))
  a <- array(0, c(3, 4, 2)); b <- array(0, c(3, 4, 2))
  a[c(1, 5, 9, 13, 20)] <- c(2, -3, 4.5, NA, 7)
  b[c(1, 6, 9, 13, 24)] <- c(4, 2, -1.5, 3, NaN)
  sa <- SparseNeuroVol(a[a != 0 | is.na(a)], sp, indices = which(a != 0 | is.na(a)))
  sb <- SparseNeuroVol(b[b != 0 | is.na(b)], sp, indices = which(b != 0 | is.na(b)))
  da <- DenseNeuroVol(a, sp)
  db <- DenseNeuroVol(b, sp)
  plain <- function(v) { r <- as.array(v); attributes(r) <- list(dim = dim(r)); r }

  arith <- list(`+` = `+`, `-` = `-`, `*` = `*`, `/` = `/`, `^` = `^`,
                `%%` = `%%`, `%/%` = `%/%`)
  for (op in names(arith)) {
    f <- arith[[op]]
    res <- f(sa, sb)
    expect_true(is(res, "NeuroVol"), info = op)
    expect_equal(plain(res), f(a, b), info = op)
    expect_equal(plain(f(sa, db)), f(a, b), info = op)
    expect_equal(plain(f(da, sb)), f(a, b), info = op)
  }
  comp <- list(`>` = `>`, `<` = `<`, `==` = `==`, `!=` = `!=`, `>=` = `>=`, `<=` = `<=`)
  for (op in names(comp)) {
    f <- comp[[op]]
    for (res in list(f(sa, sb), f(sa, db), f(da, sb))) {
      expect_s4_class(res, "LogicalNeuroVol")
      expect_equal(plain(res), f(a, b), info = op)
    }
  }
  expect_equal(plain(-sa), -a)
  expect_s4_class(-sa, "DenseNeuroVol")  # as for a DenseNeuroVol
  expect_equal(plain(abs(sa)), abs(a))
  expect_s4_class(abs(sa), "DenseNeuroVol")
  expect_equal(plain(sqrt(abs(sa))), sqrt(abs(a)))
  expect_equal(plain(exp(sa)), exp(a))
  expect_equal(plain(round(sa / 7, 2)), round(a / 7, 2))
  expect_equal(mean(sa), mean(a))
  expect_equal(mean(sa, na.rm = TRUE), mean(a, na.rm = TRUE))
  expect_equal(length(sa), length(a))
  expect_equal(length(sa), length(da))
  expect_equal(plain(is.na(sa)), is.na(a))
})

test_that("one-voxel selections give time x 1 for every NeuroVec class (U9, VEC-10, PERF-6)", {
  fx <- .audit_fixture()
  M <- matrix(fx$ref, prod(dim(fx$ref)[1:3]), dim(fx$ref)[4])
  v <- which(fx$mask_arr)[2]
  g <- arrayInd(v, dim(fx$mask_arr))
  one <- array(FALSE, dim(fx$mask_arr)); one[v] <- TRUE
  one <- LogicalNeuroVol(one, fx$sp3)
  want <- t(M[v, , drop = FALSE])        # time x 1
  # a factor with a one-voxel level and an unused level
  fac <- factor(rep("rest", length(fx$mask_arr)), levels = c("solo", "rest", "none"))
  fac[v] <- "solo"
  want_mean <- rbind(solo = M[v, ], rest = colMeans(M[-v, , drop = FALSE]),
                     none = rep(NaN, ncol(M)))
  want_max <- rbind(solo = M[v, ], rest = apply(M[-v, , drop = FALSE], 2, max),
                    none = rep(-Inf, ncol(M)))
  ids <- rep(1:2, length.out = sum(fx$mask_arr))
  ids[2] <- 3L                           # voxel v alone in cluster 3
  cv <- ClusteredNeuroVol(fx$mask, ids)
  for (nm in names(fx$reps)) {
    x <- fx$reps[[nm]]
    expect_equal(series(x, g), want, info = nm)
    expect_equal(series(x, ROICoords(g)), want, info = nm)
    expect_equal(series(x, one), want, info = nm)
    expect_equal(series(x, g[1], g[2], g[3], drop = FALSE), want, check.attributes = FALSE, info = nm)
    expect_equal(series(x, as.numeric(v), drop = FALSE), want, info = nm)
    expect_equal(series(x, v), as.vector(want), info = nm)
    for (r in list(series_roi(x, g), series_roi(x, v), series_roi(x, ROICoords(g)))) {
      expect_s4_class(r, "ROIVec")
      expect_equal(unclass(as.matrix(r)), want, check.attributes = FALSE, info = nm)
    }
    sc <- split_clusters(x, cv)
    expect_equal(unclass(as.matrix(sc[[3]])), want, check.attributes = FALSE, info = nm)
    expect_equal(split_reduce(x, fac), want_mean, info = nm)
    expect_equal(suppressWarnings(split_reduce(x, fac, max)), want_max, info = nm)
  }
})

test_that("a single time point does not break series() on a coordinate matrix (VEC-10)", {
  sp4 <- NeuroSpace(c(3L, 3L, 3L, 1L), c(1, 1, 1))
  arr <- array(seq_len(27), c(3, 3, 3, 1))
  f <- tempfile(fileext = ".nii")
  write_vec(DenseNeuroVec(arr, sp4), f, data_type = "DOUBLE")
  mapped <- if (requireNamespace("mmap", quietly = TRUE)) MappedNeuroVec(f)
  for (x in Filter(Negate(is.null), list(DenseNeuroVec(arr, sp4), mapped, FileBackedNeuroVec(f)))) {
    expect_equal(series(x, matrix(c(2, 3, 1), 1)), matrix(arr[2, 3, 1, 1], 1, 1))
  }
})

test_that("concat() refuses arguments on another grid or with another mask (VEC-15)", {
  sp4 <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
  m_ab <- array(c(TRUE, FALSE, rep(FALSE, 6)), c(2, 2, 2))
  m_c <- array(c(FALSE, TRUE, rep(FALSE, 6)), c(2, 2, 2))
  a <- SparseNeuroVec(matrix(1, 3, 1), sp4, mask = m_ab)
  b <- SparseNeuroVec(matrix(2, 3, 1), sp4, mask = m_ab)
  cc <- SparseNeuroVec(matrix(3, 3, 1), sp4, mask = m_c)
  expect_error(concat(a, cc), "index maps")
  expect_error(concat(a, b, cc), "index maps")
  ok <- concat(a, b, a)
  expect_equal(dim(ok), c(2, 2, 2, 9))
  expect_equal(as.vector(series(ok, 1L)), rep(c(1, 2, 1), each = 3))

  d1 <- DenseNeuroVec(array(1, c(2, 2, 2, 2)), NeuroSpace(c(2L, 2L, 2L, 2L), c(1, 1, 1)))
  d3 <- DenseNeuroVec(array(1, c(2, 2, 2, 2)),
                      NeuroSpace(c(2L, 2L, 2L, 2L), c(3, 3, 3), origin = c(10, 10, 10)))
  d_other <- DenseNeuroVec(array(1, c(4, 1, 2, 2)), NeuroSpace(c(4L, 1L, 2L, 2L), c(1, 1, 1)))
  expect_error(concat(d1, d3), "different voxel grids")
  expect_error(concat(d1, d1, d3), "different voxel grids")
  expect_error(concat(d1, d_other), "spatial dimensions")
  flipped <- diag(4); flipped[1, 1] <- -1
  d_flip <- DenseNeuroVec(array(1, c(2, 2, 2, 2)),
                          NeuroSpace(c(2L, 2L, 2L, 2L), trans = flipped))
  expect_error(concat(d1, d_flip), "different voxel grids")
  expect_equal(dim(concat(d1, d1, d1)), c(2, 2, 2, 6))
})

test_that("volume and vector validity rejects data that disagree with the space (HEALTH-14)", {
  sp5 <- NeuroSpace(c(5L, 5L, 5L), c(1, 1, 1))
  expect_error(new("DenseNeuroVol", .Data = array(0, c(2, 2, 2)), space = sp5),
               "do not match the space")
  expect_error(new("LogicalNeuroVol", .Data = array(0.5, c(5, 5, 5)), space = sp5),
               "logical")
  expect_error(new("SparseNeuroVol", space = sp5,
                   data = Matrix::sparseVector(x = 1, i = 1, length = 1000)),
               "125 voxels")
  sp4 <- NeuroSpace(c(5L, 5L, 5L, 2L), c(1, 1, 1))
  expect_error(new("DenseNeuroVec", .Data = array(0, c(2, 2, 2, 2)), space = sp4),
               "do not match the space")
  # constructors
  expect_error(DenseNeuroVec(array(0, c(2, 2, 2, 2)), sp4), "do not match the space")
  expect_error(DenseNeuroVec(1:10, sp4), "10 values")
  expect_error(DenseNeuroVol(1:10, sp5), "10 values but the space has 125")
  expect_error(DenseNeuroVol(array(0, c(2, 2, 2)), sp5), "equal dimensions")
  # valid objects still build
  expect_true(validObject(DenseNeuroVol(array(0, c(5, 5, 5)), sp5)))
  expect_true(validObject(DenseNeuroVol(c(1, 2), sp5, indices = c(3, 9))))
  expect_true(validObject(LogicalNeuroVol(array(1, c(5, 5, 5)), sp5)))
  expect_true(validObject(DenseNeuroVec(array(0, c(5, 5, 5, 2)), sp4)))
  expect_true(validObject(SparseNeuroVol(c(1, 2), sp5, indices = c(3, 9))))
})

test_that("small container defects: vectors(<matrix>), split_blocks, drop_dim, BinaryReader on gzip, mask(<NeuroVecSeq>)", {
  # vectors(<matrix>, <double>) recursed until the stack ran out
  m <- matrix(1:6, 2)
  v <- vectors(m, c(2, 3))
  expect_equal(length(v), 2L)
  expect_equal(v[[1]], m[, 2])
  expect_equal(v[[2]], m[, 3])

  # split_blocks with an unused factor level failed on names()
  sp4 <- NeuroSpace(c(2L, 2L, 2L, 5L), c(1, 1, 1))
  arr <- array(seq_len(40), c(2, 2, 2, 5))
  dv <- DenseNeuroVec(arr, sp4)
  f <- factor(c("a", "b", "a", "b", "a"), levels = c("a", "b", "z"))
  bl <- split_blocks(dv, f)
  expect_equal(names(bl), c("a", "b"))
  expect_equal(as.array(bl[["a"]]), arr[, , , c(1, 3, 5)], check.attributes = FALSE)
  expect_equal(as.array(bl[["b"]]), arr[, , , c(2, 4)], check.attributes = FALSE)

  # drop_dim of spatial axes from a 4-D space: a clear error, not "missing value"
  expect_error(drop_dim(sp4, 1:3), "spatial dimension")
  expect_error(drop_dim(sp4, 1), "spatial dimension")
  expect_error(drop_dim(sp4, 7), "between 1 and 4")
  expect_equal(dim(drop_dim(sp4, 4)), c(2L, 2L, 2L))

  # BinaryReader on a gzip stream with a byte offset read the wrong bytes
  fz <- tempfile(fileext = ".gz")
  con <- gzfile(fz, "wb"); writeBin(as.double(1:20), con); close(con)
  br <- BinaryReader(fz, 16L, "DOUBLE", 8L)
  expect_equal(read_elements(br, 3), c(3, 4, 5))
  close(br)
  fi <- tempfile(fileext = ".gz")
  con <- gzfile(fi, "wb"); writeBin(c(as.raw(1:6), writeBin(7:9, raw(), size = 4)), con); close(con)
  br2 <- BinaryReader(fi, 6L, "INT", 4L)
  expect_equal(read_elements(br2, 3), 7:9)
  close(br2)

  # mask() of a NeuroVecSeq is the union of its components' masks
  m1 <- array(c(TRUE, FALSE), c(2, 2, 2))
  m2 <- array(c(FALSE, FALSE, TRUE, FALSE), c(2, 2, 2))
  sp2 <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
  s1 <- SparseNeuroVec(matrix(1, 3, sum(m1)), sp2, mask = m1)
  s2 <- SparseNeuroVec(matrix(1, 3, sum(m2)), sp2, mask = m2)
  mm <- mask(NeuroVecSeq(s1, s2))
  expect_s4_class(mm, "LogicalNeuroVol")
  expect_equal(as.array(mm), m1 | m2, check.attributes = FALSE)
  expect_true(all(as.array(mask(NeuroVecSeq(dv, dv)))))
})

test_that("[[ refuses 0, negative, NA and past-the-end volume numbers on every class (VEC-18 a)", {
  fx <- .audit_fixture()
  for (nm in names(fx$reps)) {
    x <- fx$reps[[nm]]
    for (bad in list(0, -1, NA_real_, 6)) {
      expect_error(x[[bad]], "volume ind", info = paste(nm, bad))
    }
    expect_equal(as.array(x[[2]]), fx$ref[, , , 2], check.attributes = FALSE, info = nm)
    expect_equal(as.array(x[[2.5]]), fx$ref[, , , 2], check.attributes = FALSE, info = nm)
  }
})

test_that("NeuroVecSeq() checks the grid and needs an argument (VEC-18 h)", {
  sp_a <- NeuroSpace(c(2L, 2L, 2L, 2L), c(1, 1, 1))
  sp_b <- NeuroSpace(c(2L, 2L, 2L, 2L), c(1, 1, 1), origin = c(5, 5, 5))
  a <- DenseNeuroVec(array(1, c(2, 2, 2, 2)), sp_a)
  b <- DenseNeuroVec(array(2, c(2, 2, 2, 2)), sp_b)
  expect_error(NeuroVecSeq(a, b), "different voxel grids")
  expect_error(NeuroVecSeq(), "at least one")
  expect_equal(dim(NeuroVecSeq(a, a)), c(2, 2, 2, 4))

})

test_that("NeuroSlice(indices =) builds the full slice; ROIVol() refuses coordinates outside the space (VOL-14 1, 3)", {
  sp <- NeuroSpace(c(4L, 3L), c(1, 1))
  sl <- NeuroSlice(c(5, 9), sp, indices = c(2, 7))
  want <- matrix(0, 4, 3); want[c(2, 7)] <- c(5, 9)
  expect_equal(as.array(sl), want, check.attributes = FALSE)
  expect_equal(sl[3, 2], 9)
  expect_equal(sum(sl), 14)
  expect_error(NeuroSlice(1, sp, indices = 13), "between 1 and 12")

  sp3 <- NeuroSpace(c(5L, 5L, 5L), c(1, 1, 1))
  expect_error(ROIVol(sp3, matrix(c(6, 1, 1), 1), 1), "inside the space")
  expect_error(ROIVol(sp3, matrix(c(0, 2, 1), 1), 1), "inside the space")
  ok <- ROIVol(sp3, matrix(c(5, 5, 5), 1), 3)
  expect_equal(indices(ok), 125)
})
