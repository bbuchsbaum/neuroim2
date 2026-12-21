context("mmap cache")

library(neuroim2)

# This test used to assert that memory-mapped reads kept one cached handle per
# file for the rest of the session (cache size 1 after reading, still 1 after
# a second read). That cache was the defect in audit finding IO-1: it was never
# invalidated, so a file rewritten or replaced on disk was read through the
# stale mapping, and every file read kept a descriptor open. Mapping costs
# about 0.2 ms, so the cache was removed; the test now asserts what replaced
# it: the helpers return the file's values and keep no mapping open.
test_that("memory-mapped reads return the file's values and hold no handle", {
  skip_if_not_installed("mmap")
  ns <- asNamespace("neuroim2")
  read_data <- get("read_mapped_data", envir = ns)
  read_series <- get("read_mapped_series", envir = ns)
  read_vols <- get("read_mapped_vols", envir = ns)

  fname <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  meta1 <- FileBackedNeuroVec(fname)@meta
  meta2 <- FileBackedNeuroVec(fname)@meta
  ref <- as.matrix(read_vec(fname))

  expect_false(exists(".mmap_cache", envir = ns, inherits = FALSE))
  # Close handles that earlier test files left for the garbage collector, so a
  # collection during this test cannot lower the count.
  gc()
  fds_before <- aw_open_fds()

  expect_equal(read_data(meta1, c(1L, 2L, 3L)), as.numeric(ref)[1:3])

  expect_equal(dim(read_series(meta1, c(1L, 2L))), c(meta1@dims[4], 2L))
  expect_equal(read_series(meta1, c(1L, 2L)), t(ref[1:2, ]))

  # read_mapped_vols returns [voxels x volumes] -- the layout DenseNeuroVec
  # stores, so neither side transposes.
  expect_equal(dim(read_vols(meta2, 1:2)), c(prod(meta2@dims[1:3]), 2L))

  if (!is.na(fds_before)) {
    expect_equal(aw_open_fds(), fds_before)
  }
})
