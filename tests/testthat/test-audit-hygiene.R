# Package hygiene (audit 2026-12-20): HEALTH-11 duplicate definitions.

test_that("no S4 method signature, class or top-level function is defined twice in R/ (HEALTH-11)", {
  rdir <- test_path("..", "..", "R")
  # covr runs the tests from inside the installed package, whose R/ directory
  # exists but holds the lazy-load database rather than source files.
  files <- list.files(rdir, pattern = "[.]R$", full.names = TRUE)
  skip_if(length(files) == 0L, "package sources not available")
  norm <- function(x) gsub("[[:space:]]+", "", paste(deparse(x), collapse = ""))
  seen <- list()
  for (f in files) {
    for (e in as.list(parse(f, keep.source = FALSE))) {
      key <- NULL
      if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
          is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
        key <- paste("function", as.character(e[[2]]))
      } else if (is.call(e) && is.name(e[[1]]) &&
                 as.character(e[[1]]) %in% c("setMethod", "setClass")) {
        a <- as.list(e)[-1]
        nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
        if (identical(as.character(e[[1]]), "setClass")) {
          key <- paste("class", norm(a[[1]]))
        } else {
          g <- if ("f" %in% nm) a[["f"]] else a[[which(nm == "")[1]]]
          s <- if ("signature" %in% nm) a[["signature"]] else a[[which(nm == "")[2]]]
          key <- paste("method", norm(g), norm(eval(s)))
        }
      }
      if (!is.null(key)) seen[[key]] <- c(seen[[key]], basename(f))
    }
  }
  expect_gt(length(seen), 0L)
  dups <- seen[lengths(seen) > 1]
  expect_equal(names(dups), character(0),
               info = paste(names(dups), vapply(dups, paste, "", collapse = ", "), sep = ": "))
})

test_that("ClusteredNeuroVec x[,,,t] takes one or several time points and x[] gives the array", {
  sp3 <- NeuroSpace(c(2L, 2L, 2L), c(1, 1, 1))
  mask <- LogicalNeuroVol(array(c(TRUE, TRUE, TRUE, FALSE), c(2, 2, 2)), sp3)
  ids <- c(1L, 2L, 1L, 2L, 1L, 2L)
  cvol <- ClusteredNeuroVol(mask, ids)
  sp4 <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
  arr <- array(0, c(2, 2, 2, 3))
  for (t in 1:3) arr[, , , t] <- t
  cv <- ClusteredNeuroVec(DenseNeuroVec(arr, sp4), cvol)
  ts <- as.matrix(values(cv))           # T x K cluster means
  want <- array(NA_real_, c(2, 2, 2, 3))
  idx <- which(as.array(mask))
  for (t in 1:3) want[cbind(arrayInd(idx, c(2, 2, 2)), t)] <- ts[t, ids]
  one <- cv[, , , 2]
  expect_s4_class(one, "NeuroVol")
  expect_equal(as.array(one), want[, , , 2], check.attributes = FALSE)
  expect_equal(cv[, , , 2:3], want[, , , 2:3])
  expect_equal(cv[, , , 2, drop = FALSE], want[, , , 2, drop = FALSE])
  expect_equal(cv[], want)
  expect_error(cv[, , , 4], "time points")
})

test_that("extensions(), extension() and has_extensions() work on images and headers (HEALTH-12)", {
  vol <- DenseNeuroVol(array(as.numeric(1:8), c(2L, 2L, 2L)), NeuroSpace(c(2L, 2L, 2L)))
  path <- tempfile(fileext = ".nii")
  ext <- list(NiftiExtension(6L, "first"), NiftiExtension(4L, "<AFNI_attributes/>"))
  hdr <- as_nifti_header(vol, path, extensions = ext, data_type = "DOUBLE")
  con <- file(path, "wb")
  write_nifti_header(hdr, con, close = FALSE)
  writeBin(as.numeric(1:8), con, size = 8)
  close(con)

  v <- read_vol(path)
  e <- extensions(v)
  expect_s4_class(e, "NiftiExtensionList")
  expect_equal(vapply(as.list(e), function(z) z@ecode, integer(1)), c(6L, 4L))
  expect_equal(parse_extension(e[[1]]), "first")
  expect_true(has_extensions(v))
  expect_equal(length(extension(v, 4)), 1L)
  expect_equal(extension(v, 4)[[1]]@ecode, 4L)
  h <- read_header(path)
  expect_equal(length(extensions(h)), 2L)
  expect_true(has_extensions(h))
  expect_equal(length(extension(h, 6)), 1L)

  plain <- tempfile(fileext = ".nii")
  write_vol(vol, plain)
  expect_equal(length(extensions(read_vol(plain))), 0L)
  expect_false(has_extensions(read_vol(plain)))
})

test_that("neuroim2 does not break RNifti's accessors for RNifti images (HEALTH-13)", {
  img <- RNifti::asNifti(array(as.numeric(1:24), c(2L, 3L, 4L)))
  expect_equal(ndim(img), RNifti::ndim(img))
  expect_equal(origin(img), RNifti::origin(img))
  expect_equal(extensions(img), RNifti::extensions(img))
})

test_that("the package namespace does not import all of RNifti (HEALTH-13)", {
  imports_env <- parent.env(asNamespace("neuroim2"))
  # readNifti is never used unqualified; with import(RNifti) it was imported
  expect_false(exists("readNifti", envir = imports_env, inherits = FALSE))
  expect_true(exists("asNifti", envir = imports_env, inherits = FALSE))
})

test_that("show() raises no condition on all-NA or empty data (HEALTH-17)", {
  sp <- NeuroSpace(c(2L, 2L, 2L))
  objs <- list(
    DenseNeuroVol(array(NA_real_, c(2, 2, 2)), sp),
    NeuroSlice(matrix(NA_real_, 2, 2), NeuroSpace(c(2L, 2L))),
    ROIVol(sp, matrix(1L, 1, 3), NA_real_),
    ROIVol(sp, matrix(integer(0), 0, 3), numeric(0))
  )
  for (o in objs) {
    out <- expect_silent(capture.output(show(o)))
    rng <- grep("Range", out, value = TRUE)
    expect_length(rng, 1L)
    expect_false(grepl("Inf", rng))
    expect_true(grepl("all NA|none", rng))
  }
  vol <- DenseNeuroVol(array(c(NA, 1:7), c(2, 2, 2)), sp)
  expect_true(any(grepl("[1.000, 7.000]", capture.output(show(vol)), fixed = TRUE)))
})

test_that("summary(<ROIVol>) summarises the values, NA and empty ROIs included (HEALTH-17)", {
  sp <- NeuroSpace(c(4L, 4L, 4L))
  roi <- ROIVol(sp, cbind(1:3, 1L, 1L), c(1, NA, 3))
  expect_equal(summary(roi), summary(c(1, NA, 3)))
  empty <- ROIVol(sp, matrix(integer(0), 0, 3), numeric(0))
  expect_equal(summary(empty), summary(numeric(0)))
})

test_that("mean(<ClusteredNeuroVec>) is the mean volume, NA outside clusters (HEALTH-17)", {
  sp4 <- NeuroSpace(c(3L, 3L, 2L, 4L))
  arr <- array(rnorm(3 * 3 * 2 * 4), c(3, 3, 2, 4))
  vec <- DenseNeuroVec(arr, sp4)
  mask <- array(TRUE, c(3, 3, 2)); mask[1, 1, 1] <- FALSE
  mvol <- LogicalNeuroVol(mask, drop_dim(sp4))
  cvol <- ClusteredNeuroVol(mvol, clusters = rep(c(2L, 5L, 9L), length.out = 17))
  cv <- ClusteredNeuroVec(vec, cvol)
  m <- mean(cv)
  expect_s4_class(m, "DenseNeuroVol")
  # the same as averaging the 4-D array x[] over time
  expect_equal(as.vector(m@.Data), as.vector(apply(cv[], 1:3, mean)))
  expect_true(is.na(m[1, 1, 1]))
  expect_equal(space(m), drop_dim(sp4))
})

test_that("unary minus and plus keep integer storage, as base R does", {
  sp <- NeuroSpace(c(2L, 2L, 2L, 3L))
  arr <- array(1:24, c(2, 2, 2, 3))
  v <- DenseNeuroVec(arr, sp)
  expect_true(is.integer(v@.Data))
  expect_identical(as.array(-v), -arr)
  expect_identical(as.array(+v), +arr)
  expect_identical(typeof((-v)@.Data), typeof(-arr))
  dbl <- DenseNeuroVec(arr + 0.5, sp)
  expect_identical(as.array(-dbl), -(arr + 0.5))
})

test_that("RNifti deferral is limited to RNifti images; other objects keep the dispatch error", {
  arr <- array(1, c(2, 2, 2))
  for (f in list(ndim, origin, extensions)) {
    expect_error(f(arr), "unable to find an inherited method")
  }
  expect_error(extension(arr, 4), "unable to find an inherited method")
  expect_error(ndim(list(1)), "unable to find an inherited method")
  img <- RNifti::asNifti(arr)
  expect_equal(ndim(img), RNifti::ndim(img))
  internal <- RNifti::asNifti(arr, internal = TRUE)
  expect_equal(ndim(internal), RNifti::ndim(internal))
  expect_equal(origin(internal), RNifti::origin(internal))
  expect_null(extension(img, 4))
})

test_that("extension(<image or header>, code) is NULL when no extension has the code", {
  vol <- DenseNeuroVol(array(as.numeric(1:8), c(2L, 2L, 2L)), NeuroSpace(c(2L, 2L, 2L)))
  path <- tempfile(fileext = ".nii")
  write_vol(vol, path)
  expect_null(extension(read_vol(path), 4))
  expect_null(extension(read_header(path), 4))
})
