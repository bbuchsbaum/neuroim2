# Regression tests for the 2026-12-20 audit: sub_vector() on a NeuroVecSeq must
# return the volumes in the order asked for. The reference is the plain 4-D
# array of all runs, indexed along its fourth dimension.

audit_seq_fixture <- function() {
  d <- c(2L, 3L, 2L)
  nvox <- prod(d)
  # volume `id` holds id * 100 + voxel number, so every volume is distinct
  run_array <- function(ids) {
    array(rep(ids * 100, each = nvox) + seq_len(nvox), c(d, length(ids)))
  }
  runs <- list(a = c(1, 2, 3), b = c(11, 12, 13, 14), c = c(21, 22))
  vecs <- lapply(names(runs), function(nm) {
    ids <- runs[[nm]]
    DenseNeuroVec(
      run_array(ids),
      NeuroSpace(c(d, length(ids))),
      volume_labels = paste0(nm, seq_along(ids))
    )
  })
  all_ids <- unlist(runs, use.names = FALSE)
  list(
    seq = do.call(NeuroVecSeq, vecs),
    vox_by_time = matrix(run_array(all_ids), nvox, length(all_ids)),
    labels = unlist(lapply(names(runs), function(nm) paste0(nm, seq_along(runs[[nm]])))),
    nt = length(all_ids)
  )
}

test_that("sub_vector(<NeuroVecSeq>, i) returns volumes in the order of i", {
  fx <- audit_seq_fixture()
  requests <- list(
    c(6, 1), # second run, then first
    c(5, 2, 7, 1), # alternating runs
    c(1, 5, 1), # a repeat that leaves and re-enters a run
    c(9, 8, 7, 6, 5, 4, 3, 2, 1), # fully reversed
    c(5, 5, 1), # a repeat inside a run
    c(8, 2, 9, 4), # three runs
    c(2, 5), # already increasing
    3:6
  )
  for (i in requests) {
    lbl <- paste("i =", paste(i, collapse = ","))
    sv <- sub_vector(fx$seq, i)
    expect_equal(dim(sv)[4], length(i), info = lbl)
    expect_equal(unname(as.matrix(sv)), fx$vox_by_time[, i, drop = FALSE], info = lbl)
    expect_equal(volume_labels(sv), fx$labels[i], info = lbl)
  }
})

test_that("sub_vector(<NeuroVecSeq>, <character>) keeps the requested order", {
  fx <- audit_seq_fixture()
  sv <- sub_vector(fx$seq, c("b2", "a1", "c2"))
  expect_equal(volume_labels(sv), c("b2", "a1", "c2"))
  expect_equal(unname(as.matrix(sv)), fx$vox_by_time[, c(5, 1, 9)])
})

test_that("sub_vector(<NeuroVecSeq>) agrees with the dense vector of the same data", {
  fx <- audit_seq_fixture()
  dense <- DenseNeuroVec(
    array(fx$vox_by_time, c(2L, 3L, 2L, fx$nt)),
    NeuroSpace(c(2L, 3L, 2L, fx$nt)),
    volume_labels = fx$labels
  )
  i <- c(8, 2, 9, 4, 4)
  expect_equal(
    unname(as.matrix(sub_vector(fx$seq, i))),
    unname(as.matrix(sub_vector(dense, i)))
  )
  expect_equal(volume_labels(sub_vector(fx$seq, i)), volume_labels(sub_vector(dense, i)))
})

test_that("sub_vector(<NeuroVecSeq>) rejects indices that are not volumes", {
  fx <- audit_seq_fixture()
  expect_error(sub_vector(fx$seq, 0), "must")
  expect_error(sub_vector(fx$seq, -1), "must")
  expect_error(sub_vector(fx$seq, fx$nt + 1), "must|exceeds")
  expect_error(sub_vector(fx$seq, c(1, NA)), "must")
  expect_error(sub_vector(fx$seq, integer(0)), "must")
})
