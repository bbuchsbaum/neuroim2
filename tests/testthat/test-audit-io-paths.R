# Regression tests for file-name handling (audit 2026-12-20: IO-5, IO-11,
# IO-12).

library(neuroim2)

test_that("IO-5: paths beginning with ~ can be written and read", {
  skip_if_not_installed("mmap")
  skip_if_not_installed("withr")
  home <- tempfile("home")
  dir.create(home)
  withr::local_envvar(HOME = home)
  # R caches the expansion of ~ on some platforms; use the expansion R itself
  # reports so the test checks neuroim2, not the platform cache
  skip_if(path.expand("~") != home, "R does not re-read HOME on this platform")
  vol <- NeuroVol(array(as.numeric(1:24), c(2, 3, 4)), NeuroSpace(c(2, 3, 4)))
  vec <- NeuroVec(array(as.numeric(1:48), c(2, 3, 4, 2)), NeuroSpace(c(2, 3, 4, 2)))
  for (ext in c(".nii", ".nii.gz")) {
    fv <- paste0("~/vol", ext)
    fw <- paste0("~/vec", ext)
    expect_no_error(write_vol(vol, fv))
    expect_true(file.exists(file.path(home, paste0("vol", ext))))
    expect_equal(as.numeric(read_vol(fv)), as.numeric(1:24))
    expect_no_error(write_vec(vec, fw))
    expect_equal(as.numeric(as.matrix(read_vec(fw))), as.numeric(1:48))
    expect_equal(as.numeric(as.matrix(read_vec(fw, mask = array(TRUE, c(2, 3, 4))))),
                 as.numeric(1:48))
    expect_equal(as.numeric(as.matrix(read_vec(fw, mode = "filebacked"))),
                 as.numeric(1:48))
  }
  mv <- suppressMessages(read_vec("~/vec.nii", mode = "mmap"))
  expect_equal(as.numeric(as.matrix(mv)), as.numeric(1:48))
})

test_that("IO-12: read_vol() does not read a different file whose name merely starts with the input", {
  d <- tempfile("glob")
  dir.create(d)
  sp <- NeuroSpace(c(2, 2, 2))
  write_vol(NeuroVol(array(222, c(2, 2, 2)), sp), file.path(d, "sub-1_T1w.nii"))
  write_vol(NeuroVol(array(111, c(2, 2, 2)), sp), file.path(d, "sub-10_T1w.nii"))
  expect_error(read_vol(file.path(d, "sub-1")))
  expect_error(read_vol(file.path(d, "sub-1_T1w.ni")))
  # the exact name still reads
  expect_equal(unique(as.numeric(read_vol(file.path(d, "sub-1_T1w.nii")))), 222)
})

test_that("IO-11: write_vol() refuses .img/.hdr names and compresses .NII.GZ", {
  vol <- NeuroVol(array(as.numeric(1:8), c(2, 2, 2)), NeuroSpace(c(2, 2, 2)))
  d <- tempfile("wext")
  dir.create(d)
  expect_error(write_vol(vol, file.path(d, "pair.img")), "img|hdr|pair")
  expect_error(write_vol(vol, file.path(d, "pair.hdr")), "img|hdr|pair")
  expect_false(file.exists(file.path(d, "pair.img")))
  expect_false(file.exists(file.path(d, "pair.hdr")))

  f <- file.path(d, "upper.NII.GZ")
  write_vol(vol, f)
  magic <- readBin(f, "raw", 2)
  expect_identical(magic, as.raw(c(0x1f, 0x8b)))
  expect_equal(as.numeric(RNifti::readNifti(f)), as.numeric(1:8))

  vec <- NeuroVec(array(as.numeric(1:16), c(2, 2, 2, 2)), NeuroSpace(c(2, 2, 2, 2)))
  expect_error(write_vec(vec, file.path(d, "pairvec.img")), "img|hdr|pair")
})
