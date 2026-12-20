# Audit 2026-12-20 FILTER-7 (also review of PR #73): the 3-D filters gave the
# result the mask's NeuroSpace. A mask with the image's dimensions but another
# affine (x reversed, other voxel size or origin) silently re-georeferenced
# the smoothed image. The mask's linear indices are used as indices into the
# image, so a mask on another grid is an error; with an aligned mask the
# result keeps the image's space.

make_pair <- function() {
  d <- c(4L, 3L, 3L)
  aff <- diag(c(-2, 2, 2.5, 1))
  aff[1:3, 4] <- c(8, -30, 5)
  img <- NeuroVol(array(as.numeric(seq_len(prod(d))), d), NeuroSpace(d, trans = aff))
  flipped <- diag(c(1, 2, 2.5, 1))
  flipped[1:3, 4] <- c(2, -30, 5)
  list(img = img, d = d,
       aligned = LogicalNeuroVol(array(TRUE, d), space(img)),
       reversed = LogicalNeuroVol(array(TRUE, d), NeuroSpace(d, trans = flipped)),
       plain = LogicalNeuroVol(array(TRUE, d), NeuroSpace(d)))
}

filters <- list(
  gaussian_blur = function(v, m) gaussian_blur(v, m, sigma = 2, window = 1),
  bilateral_filter = function(v, m) bilateral_filter(v, m, window = 1),
  guided_filter = function(v, m) guided_filter(v, radius = 1, mask = m),
  enhance_stat_map = function(v, m) enhance_stat_map(v, m, radius = 1)
)

test_that("a mask on another grid is refused by every 3-D filter", {
  p <- make_pair()
  for (nm in names(filters)) {
    for (bad in list(p$reversed, p$plain)) {
      expect_error(filters[[nm]](p$img, bad), "same space", info = nm)
    }
  }
  vec <- NeuroVec(array(rnorm(prod(p$d) * 2), c(p$d, 2L)), add_dim(space(p$img), 2))
  expect_error(neuroim2:::bilateral_filter_vec(vec, p$reversed), "same space")
  expect_error(gaussian_blur(vec, p$reversed, sigma = 2, window = 1), "same space")
  expect_error(bilateral_filter_4d(vec, p$reversed), "same space")
  expect_equal(space(bilateral_filter_4d(vec, p$aligned)), space(vec))
})

test_that("with an aligned mask the result keeps the image's space", {
  p <- make_pair()
  for (nm in names(filters)) {
    out <- filters[[nm]](p$img, p$aligned)
    expect_equal(trans(out), trans(p$img), info = nm)
    expect_equal(space(out), space(p$img), info = nm)
  }
  # the same holds without a mask
  expect_equal(trans(bilateral_filter(p$img, window = 1)), trans(p$img))
})

test_that("the mask-space error names the usual cause and its fix", {
  p <- make_pair()
  # the common way to get here: a mask built on NeuroSpace(dim(img))
  expect_error(bilateral_filter(p$img, p$plain), "NeuroSpace\\(dim\\(")
  expect_error(gaussian_blur(p$img, p$plain, sigma = 2, window = 1), "space\\(img\\)")
})
