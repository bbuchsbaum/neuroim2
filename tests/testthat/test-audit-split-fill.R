# Regression tests for the 2026-12-20 audit: split_fill().
# The reference is a per-level loop in base R.

# Per-level reference for split_fill(): each voxel gets FUN of its own group.
audit_fill_ref <- function(vals, fac, FUN) {
  out <- rep(NA_real_, length(vals))
  for (l in unique(as.character(fac))) {
    sel <- which(fac == l)
    out[sel] <- FUN(vals[sel])
  }
  out
}

test_that("split_fill() ignores unused factor levels", {
  d <- c(2L, 2L, 2L)
  vals <- as.numeric(1:8)
  vol <- NeuroVol(array(vals, d), NeuroSpace(d))
  fac <- factor(c("a", "a", "c", "c", "c", "c", "d", "d"), levels = c("a", "b", "c", "d"))

  got <- expect_no_warning(split_fill(vol, fac, mean))
  expect_equal(as.vector(as.array(got)), audit_fill_ref(vals, fac, mean))
  expect_equal(as.vector(as.array(got)), c(1.5, 1.5, 4.5, 4.5, 4.5, 4.5, 7.5, 7.5))
  # same answer as with the unused level dropped
  expect_equal(
    as.vector(as.array(got)),
    as.vector(as.array(split_fill(vol, droplevels(fac), mean)))
  )
})

test_that("split_fill() with equal-sized groups and an unused level", {
  d <- c(10L, 10L, 10L)
  set.seed(3)
  vals <- rnorm(prod(d))
  vol <- NeuroVol(array(vals, d), NeuroSpace(d))
  # labels 1, 2, 4, 5 each used 250 times; level 3 declared but absent
  lab <- sample(rep(c(1L, 2L, 4L, 5L), each = 250))
  fac <- factor(lab, levels = 1:6)

  got <- expect_no_warning(split_fill(vol, fac, mean))
  expect_equal(as.vector(as.array(got)), audit_fill_ref(vals, fac, mean))

  # a function that returns one value per voxel
  centre <- function(v) v - mean(v)
  got2 <- split_fill(vol, fac, centre)
  expect_equal(as.vector(as.array(got2)), audit_fill_ref(vals, fac, centre))
})
