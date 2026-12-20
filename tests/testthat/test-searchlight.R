context("searchlight")

gmask <- system.file("extdata", "global_mask2.nii.gz", package="neuroim2")
gmask_gz <- system.file("extdata", "global_mask2.nii.gz", package="neuroim2")


test_that("can extract searchlight object from a 3d volume", {
  vol <- read_vol(gmask)
  s1 <- searchlight(vol, 8, eager=FALSE, nonzero=FALSE)
  s2 <- searchlight(vol, 8, eager=TRUE,  nonzero=FALSE)

  s3 <- searchlight(vol, 8, eager=FALSE,  nonzero=TRUE)
  s4 <- searchlight(vol, 8, eager=TRUE,  nonzero=TRUE)

  expect_equal(nrow(coords(s1[[1]])), nrow(coords(s2[[1]])))
  expect_equal(nrow(coords(s3[[1]])), nrow(coords(s4[[1]])))
})

test_that("can extract clustered searchlight object from a 3d volume", {
  skip_on_cran()
  vol <- read_vol(gmask)
  s1 <- clustered_searchlight(vol, csize=100)
  expect_equal(length(s1), 100)

  grid <- index_to_grid(vol, which(vol>0))
  kres <- kmeans(grid, centers=200, iter.max=500)
  cvol <- ClusteredNeuroVol(vol, clusters=kres$cluster)
  s2 <- clustered_searchlight(vol, cvol=cvol)
  expect_equal(length(s2), 200)
})


test_that("random_searchlight works as expected", {
  mask <- read_vol(gmask)
  random_sl <- random_searchlight(mask, radius = 5)
  # HEALTH-15: this used to check only !is.null(). The random searchlights
  # partition the mask: every mask voxel falls in exactly one of them.
  idx <- unlist(lapply(random_sl, function(r) grid_to_index(mask, coords(r))))
  expect_equal(length(idx), sum(mask > 0))
  expect_setequal(idx, which(mask > 0))
})

test_that("resampled_searchlight works as expected", {
  skip_on_cran()
  mask <- read_vol(gmask)
  resampled_sl <- resampled_searchlight(mask, radius = 8, iter = 100)
  # HEALTH-15: this used to check only !is.null().
  expect_equal(length(resampled_sl), 100L)
  r <- resampled_sl[[1]]
  expect_s4_class(r, "ROIVolWindow")
  expect_true(all(mask[coords(r)] > 0))
})

test_that("searchlight_coords works as expected", {
  mask <- read_vol(gmask)
  coords_list <- searchlight_coords(mask, radius = 4, nonzero = FALSE, cores = 0)
  # HEALTH-15: this used to check only !is.null(). One neighbourhood per mask
  # voxel, each within 4 mm of its centre.
  centres <- index_to_grid(mask, which(mask > 0))
  expect_equal(length(coords_list), nrow(centres))
  for (k in c(1L, 1000L)) {
    g <- coords_list[[k]]
    d <- sqrt(colSums(((t(g) - centres[k, ]) * spacing(mask))^2))
    expect_true(all(d <= 4))
  }
})

test_that("searchlight works as expected", {
  mask <- read_vol(gmask)
  searchlight_list <- searchlight(mask, radius = 4, eager = FALSE, nonzero = FALSE, cores = 0)
  # HEALTH-15: this used to check only !is.null(). The lazy searchlight and
  # searchlight_coords() give the same neighbourhoods.
  expect_equal(length(searchlight_list), sum(mask > 0))
  sc <- searchlight_coords(mask, radius = 4, nonzero = FALSE)
  expect_equal(unname(coords(searchlight_list[[1]])), unname(sc[[1]]))
})

test_that("clustered_searchlight works as expected", {
  mask <- read_vol(gmask)
  clustered_sl <- clustered_searchlight(mask, csize = 5)
  # HEALTH-15: this used to check only !is.null(). Five clusters that
  # partition the mask.
  expect_equal(length(clustered_sl), 5L)
  idx <- unlist(lapply(clustered_sl, function(r) grid_to_index(mask, coords(r))))
  expect_equal(sort(idx), which(mask > 0))
})


