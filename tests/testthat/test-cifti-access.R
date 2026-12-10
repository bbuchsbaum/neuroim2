cifti_access_fixture <- function(name) test_path("fixtures", "cifti", name)

test_that("CIFTI uses the same public row and column axes in both layouts", {
  skip_if_not_installed("xml2")
  ref <- matrix(0:41, 6, 7, byrow = TRUE)
  for (name in c("series.dtseries.nii", "reversed.dtseries.nii")) {
    x <- read_cifti(cifti_access_fixture(name))
    expect_equal(x[2:4, ], ref[2:4, ])
    expect_equal(x[, c(7, 2, 2)], ref[, c(7, 2, 2)])
    expect_equal(x[TRUE, -1], ref[, -1])
    expect_equal(x[1, 7], matrix(6, 1))
    expect_equal(x[1, 7, drop = TRUE], 6)
    expect_equal(x[NULL, ], ref[NULL, ])
    expect_equal(x[], ref)
    expect_error(x[2], "two CIFTI axes")
    expect_error(x[1, 2, 3], "two CIFTI axes")
    expect_error(x[NA, ], "without missing")
    expect_error(x[, 8], "out-of-range")
  }
})

test_that("cortical values scatter to full native vertex positions", {
  skip_if_not_installed("xml2")
  x <- read_cifti(cifti_access_fixture("two-map.dscalar.nii"))
  expect_equal(surface_values(x, "left", maps = c(2, 1)),
               rbind(c(NA, 42, NA, NA, 41, NA), c(NA, 22, NA, NA, 21, NA)))
  expect_equal(surface_values(x, "right", maps = 1L, fill = -1),
               matrix(c(12, -1, -1, 11, -1, 13), 1))
  expect_equal(dim(surface_values(x, "right", maps = integer())), c(0L, 6L))
  expect_error(surface_values(x, maps = 1L), "hemisphere")
  expect_error(surface_values(x, "left", fill = "missing"), "numeric")
  lab <- read_cifti(cifti_access_fixture("labels.dlabel.nii"))
  expect_equal(surface_values(lab, "left", maps = 1L),
               matrix(c(NA, -3, NA, NA, 0, NA), 1))
})

test_that("volume conversion preserves the selected samples, map labels and series timing", {
  skip_if_not_installed("xml2")
  x <- read_cifti(cifti_access_fixture("two-map.dscalar.nii"))
  y <- as_neurovec(x, "thalamus_left")
  expect_s4_class(y, "SparseNeuroVec")
  expect_equal(dim(y), c(2L, 1L, 2L, 2L))
  expect_equal(which(as.array(mask(y))), c(1L, 4L))
  expect_equal(series(y, c(1L, 4L)), rbind(c(-100, 200), c(400, -500)))
  expect_equal(volume_labels(y), c("first & map", "second map"))
  expect_error(as_neurovec(x, "CORTEX_LEFT"), "No voxel model")
  expect_error(as_neurovec(x, NA_character_), "structure")
  labels <- as_neurovec(read_cifti(cifti_access_fixture("labels.dlabel.nii")))
  expect_equal(header(labels)$raw$cifti_measurements$label_tables[[2L]]$key, c(0, 7))
  for (name in c("series.dtseries.nii", "reversed.dtseries.nii")) {
    y <- as_neurovec(read_cifti(cifti_access_fixture(name)))
    expect_equal(series(y, c(1L, 4L)), cbind(0:5 * 7 + 3, 0:5 * 7 + 4))
    expect_equal(header(y)$TR, 0.72)
    expect_equal(header(y)$raw$toffset, 1.25)
    expect_equal(header(y)$raw$xyzt_units, 10L)
    expect_equal(header(y)$raw$cifti_measurements$unit, "SECOND")
  }
})

test_that("an oblique CIFTI maps unordered voxels and physical units into NeuroSpace", {
  skip_if_not_installed("xml2")
  ref <- cifti_access_fixture("two-map.dscalar.nii")
  xml <- xml2::read_xml(RNifti::extension(RNifti::readNifti(ref), 32, mode = "character"))
  ijk <- xml2::xml_find_first(xml, ".//VoxelIndicesIJK")
  xml2::xml_set_text(ijk, "1 0 1\n0 0 0")
  transform <- xml2::xml_find_first(xml, ".//TransformationMatrixVoxelIndicesIJKtoXYZ")
  xml2::xml_set_attr(transform, "MeterExponent", "-2")
  xml2::xml_set_text(transform, "0.2 -0.1 0 1\n0.1 0.2 0 2\n0 0 0.3 -3\n0 0 0 1")
  data <- array(0:13, c(1,1,1,1,2,7))
  data[1,1,1,1,1,4] <- 0L
  image <- RNifti::updateNifti(data, template = list(intent_code = 3006L))
  RNifti::extension(image, 32L) <- charToRaw(as.character(xml))
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  RNifti::writeNifti(image, path, version = 2L)
  y <- as_neurovec(read_cifti(path))
  expect_equal(trans(y), rbind(c(2,-1,0,10), c(1,2,0,20), c(0,0,3,-30), c(0,0,0,1)))
  expect_equal(header(y)$spacing, spacing(y))
  expect_equal(header(y)$origin, c(10, 20, -30))
  expect_equal(series(y, c(1L, 4L)), cbind(c(8, 9), c(0, 7)))
  expect_equal(as.logical(as.array(mask(y))), c(TRUE, FALSE, FALSE, TRUE))
  expect_equal(as.numeric(grid_to_coord(space(y), c(2, 1, 2))), c(12, 21, -27))
})
