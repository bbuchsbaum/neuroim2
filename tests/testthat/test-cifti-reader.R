dense_fixture <- function(file) test_path("fixtures", "cifti", file)

test_that("NiBabel scalar maps stay attached to their grayordinates", {
  skip_if_not_installed("xml2")
  path <- dense_fixture("two-map.dscalar.nii")
  expected <- rbind(c(11, 12, 13, -100, 200, 21, 22),
                    c(31, 32, 33, 400, -500, 41, 42))
  expect_silent(x <- read_cifti(path))
  expect_s4_class(x, "CiftiImage")
  expect_identical(dim(x), c(2L, 7L))
  expect_equal(unname(cifti_values(x)), expected)
  expect_equal(cifti_axes(x)$measurements$names, c("first & map", "second map"))
  expect_equal(cifti_structures(x)$offset, c(0, 3, 5))
  expect_equal(unname(cifti_values(x, maps = 2, structure = "CORTEX_LEFT")),
               matrix(c(41, 42), 1))
  expect_output(show(x), "2 measurements x 7 grayordinates")
})

test_that("series layout and label tables agree with NiBabel", {
  skip_if_not_installed("xml2")
  expected <- matrix(0:41, 6, 7, byrow = TRUE)
  for (name in c("series.dtseries.nii", "reversed.dtseries.nii")) {
    x <- read_cifti(dense_fixture(name))
    expect_identical(dim(x), c(6L, 7L))
    expect_equal(unname(cifti_values(x)), expected)
    expect_equal(unname(cifti_values(x, maps = 2:4, structure = "CORTEX_LEFT")),
                 expected[2:4, 6:7])
  }
  x <- read_cifti(dense_fixture("labels.dlabel.nii"))
  expect_equal(unname(cifti_values(x)), rbind(c(0,-3,-3,0,-3,0,-3), c(7,0,7,0,7,7,0)))
  tbl <- cifti_axes(x)$measurements$label_tables
  expect_setequal(tbl[[1]]$key, c(0, -3))
  expect_equal(tbl[[2]]$alpha[tbl[[2]]$key == 7], 0.5)
})

test_that("CIFTI auto-dispatch works with a plain NIfTI filename", {
  skip_if_not_installed("xml2")
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  file.copy(dense_fixture("two-map.dscalar.nii"), path)
  expect_s4_class(read_header(path), "NIFTIMetaInfo")
  expect_s4_class(read_image(path), "CiftiImage")
  expect_error(read_image(path, index = 2L), "cifti_values")
  for (fun in list(read_vol, read_vec, read_hyper_vec)) expect_error(fun(path), "read_cifti")
})

test_that("zero-payload files support inspection and diagnose truncation on access", {
  skip_if_not_installed("xml2")
  ref <- dense_fixture("two-map.dscalar.nii")
  h <- read_nifti_header(ref)
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  writeBin(readBin(ref, "raw", n = h$vox_offset), path)
  expect_silent(x <- read_image(path))
  expect_equal(cifti_axes(x)$brain_dimension, 1L)
  expect_equal(dim(x), c(2, 7))
  expect_error(cifti_values(x), "truncated")
})

test_that("CIFTI header checks reject inconsistent storage and geometry declarations", {
  skip_if_not_installed("xml2")
  ref <- dense_fixture("two-map.dscalar.nii")
  h <- read_nifti_header(ref)
  expect_error(.open_cifti(utils::modifyList(h, list(bitpix = 16L))), "storage")
  expect_error(.open_cifti(utils::modifyList(h, list(intent_code = 3001L))), "Unsupported CIFTI intent")
  h$declared_dimensions[6] <- 0
  expect_error(.open_cifti(h), "dimensions")
  expect_error(read_cifti(system.file("extdata", "global_mask_v4.nii", package = "neuroim2")),
               "NIfTI-2|CIFTI")
})

test_that("xml2 is optional for volumetric images and diagnosed for CIFTI", {
  # Simulate an installation with optional XML support missing, even on full CI.
  guard <- .require_cifti_xml
  environment(guard) <- list2env(list(requireNamespace = function(...) FALSE),
                                 parent = environment(guard))
  local_mocked_bindings(.require_cifti_xml = guard)
  expect_error(read_cifti(dense_fixture("two-map.dscalar.nii")), "optional package 'xml2'")
  path <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
  expect_s4_class(read_image(path, type = "vol"), "DenseNeuroVol")
})

test_that("CIFTI version and layout failures have format-specific diagnostics", {
  skip_if_not_installed("xml2")
  ref <- dense_fixture("two-map.dscalar.nii")
  path <- tempfile(fileext = ".dscalar.nii.gz")
  on.exit(unlink(path))
  con <- gzfile(path, "wb")
  writeBin(readBin(ref, "raw", file.size(ref)), con)
  close(con)
  expect_error(read_cifti(path), "Compressed CIFTI")
  expect_error(read_image(path), "Compressed CIFTI")
  h <- read_nifti_header(ref)
  h$extensions <- new("NiftiExtensionList", list(NiftiExtension(6, "no XML")))
  expect_error(.open_cifti(h), "exactly one XML")
  twice <- list(NiftiExtension(32, "<CIFTI/>"), NiftiExtension(32, "<CIFTI/>"))
  h$extensions <- new("NiftiExtensionList", twice)
  expect_error(.open_cifti(h), "exactly one XML")
  h$extensions <- new("NiftiExtensionList", list(NiftiExtension(32, '<CIFTI Version="1"/>')))
  h$vox_offset <- 540 + total_extension_size(h$extensions)
  expect_error(.open_cifti(h), "Only CIFTI-2")
})

test_that("a one-map scalar image retains its singleton in either file order", {
  skip_if_not_installed("xml2")
  ref <- dense_fixture("two-map.dscalar.nii")
  xml <- RNifti::extension(RNifti::readNifti(ref), 32, mode = "character")
  expected <- matrix(c(11, 12, 13, -100, 200, 21, 22), nrow = 1L)
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  for (brain_dim in 0:1) {
    doc <- xml2::read_xml(xml)
    maps <- xml2::xml_find_all(doc, ".//NamedMap")
    xml2::xml_remove(maps[[2L]])
    axes <- xml2::xml_find_all(doc, ".//MatrixIndicesMap")
    brain <- xml2::xml_attr(axes, "IndicesMapToDataType") == "CIFTI_INDEX_TYPE_BRAIN_MODELS"
    xml2::xml_set_attr(axes[brain], "AppliesToMatrixDimension", as.character(brain_dim))
    xml2::xml_set_attr(axes[!brain], "AppliesToMatrixDimension", as.character(1L - brain_dim))
    shape <- if (brain_dim == 0L) c(7L, 1L) else c(1L, 7L)
    image <- RNifti::updateNifti(array(expected, c(rep(1L, 4L), shape)),
                                 template = list(intent_code = 3006L), datatype = "float64")
    RNifti::extension(image, 32L) <- charToRaw(as.character(doc))
    RNifti::writeNifti(image, path, version = 2L, datatype = "float64")
    # RNifti can trim a trailing singleton from the rank.
    x <- read_image(path)
    expect_identical(dim(x), c(1L, 7L))
    expect_equal(cifti_values(x), expected)
  }
})

test_that("CIFTI accepts zero padding but rejects malformed extension tails", {
  skip_if_not_installed("xml2")
  ref <- dense_fixture("two-map.dscalar.nii")
  expected <- cifti_values(read_cifti(ref))
  h <- read_nifti_header(ref)
  bytes <- readBin(ref, "raw", file.size(ref))
  header <- bytes[seq_len(h$vox_offset)]
  payload <- bytes[seq.int(h$vox_offset + 1L, length(bytes))]
  # vox_offset is an int64 at byte 168 in this little-endian NiBabel fixture.
  header[169:172] <- writeBin(as.integer(h$vox_offset + 16L), raw(), endian = "little")
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  writeBin(c(header, raw(16L), payload), path)
  for (open in list(read_image, read_cifti)) {
    expect_silent(x <- open(path))
    expect_equal(cifti_values(x), expected)
  }
  writeBin(c(header, raw(15L), as.raw(1), payload), path)
  for (open in list(read_image, read_cifti)) expect_error(open(path), "extension padding")
  writeBin(c(header, raw(4L)), path)
  for (open in list(read_image, read_cifti)) expect_error(open(path), "extension header")
  writeBin(c(header, as.raw(1L), raw(15L), payload), path)
  for (open in list(read_image, read_cifti)) expect_error(open(path), "extension size")
})

test_that("payload access detects changes to the source size or modification time", {
  skip_if_not_installed("xml2")
  path <- tempfile(fileext = ".nii")
  on.exit(unlink(path))
  file.copy(dense_fixture("two-map.dscalar.nii"), path)
  x <- read_cifti(path)
  Sys.setFileTime(path, file.mtime(path) - 60)
  expect_error(cifti_values(x), "source has changed")
  x <- read_image(path)
  expect_equal(cifti_values(x, maps = 1, grayordinates = 1), matrix(11, 1L))
  con <- file(path, "ab")
  writeBin(as.raw(0), con)
  close(con)
  expect_error(cifti_values(x), "source has changed")
})
