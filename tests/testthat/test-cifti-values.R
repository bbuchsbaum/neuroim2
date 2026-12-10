.cifti_value_fixture <- function(name) test_path("fixtures", "cifti", name)

test_that("cifti_values preserves selection order, repeats, and empty shapes", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("two-map.dscalar.nii"))
  expect_equal(cifti_values(x, maps = c(2, 1, 2), grayordinates = c(7, 1, 7)),
               rbind(c(42, 31, 42), c(22, 11, 22), c(42, 31, 42)))
  expect_equal(dim(cifti_values(x, maps = integer(), grayordinates = 1:2)), c(0L, 2L))
  expect_equal(dim(cifti_values(x, maps = 1, grayordinates = integer())), c(1L, 0L))
  expect_error(cifti_values(x, maps = 0), "outside")
  expect_error(cifti_values(x, grayordinates = 7.5), "integer")
})

test_that("cifti_values validates label keys per selected map", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("labels.dlabel.nii"))
  axes <- x@axes
  axes$measurements$label_tables[[1]] <- subset(
    axes$measurements$label_tables[[1]], key != -3)
  x@axes <- axes
  expect_warning(values <- cifti_values(x, maps = c(1L, 1L)),
                 "absent from its label table.*-3")
  expect_equal(values, matrix(rep(c(0, -3, -3, 0, -3, 0, -3), each = 2L), 2L))
  expect_silent(cifti_values(x, maps = 1L, grayordinates = 1L))
  expect_silent(cifti_values(x, maps = 2))
})

.cifti_raw_image <- function(words, datatype, bitpix, slope = 1, intercept = 0,
                             endian = "little") {
  path <- tempfile(fileext = ".nii")
  writeBin(as.raw(rep.int(0L, 32L)), path)
  con <- file(path, "ab")
  on.exit(close(con), add = TRUE)
  writeBin(as.integer(words), con, size = 2L, endian = endian)
  new("CiftiImage", path = normalizePath(path),
      header = list(dimensions = c(6L, 1L, 1L, 1L, 1L, 2L, 2L, 1L),
                    bitpix = bitpix, vox_offset = 32, datatype = datatype,
                    endian = endian, scl_slope = slope, scl_intercept = intercept),
      axes = list(brain_dimension = 1L,
                  measurements = list(type = "scalar", names = c("one", "two")),
                  brain_models = list(structures = data.frame(
                    structure = "CIFTI_STRUCTURE_CORTEX_LEFT", offset = 0,
                    count = 2, stringsAsFactors = FALSE))))
}

test_that("cifti_values decodes signed and unsigned 32-bit values exactly", {
  # Values are file-order map-fast pairs: INT_MIN, UINT32_MAX, -1, 2.
  x_signed <- .cifti_raw_image(c(0L, 32768L, 65535L, 65535L, 65535L, 65535L, 2L, 0L),
                               datatype = 8L, bitpix = 32L)
  x_unsigned <- .cifti_raw_image(c(0L, 32768L, 65535L, 65535L, 65535L, 65535L, 2L, 0L),
                                 datatype = 768L, bitpix = 32L)
  on.exit(unlink(c(x_signed@path, x_unsigned@path)), add = TRUE)
  expect_equal(cifti_values(x_signed), matrix(c(-2147483648, -1, -1, 2), 2))
  expect_equal(cifti_values(x_unsigned), matrix(c(2147483648, 4294967295, 4294967295, 2), 2))
  x_big <- .cifti_raw_image(c(32768L, 0L, 65535L, 65535L, 65535L, 65535L, 0L, 2L),
                            datatype = 8L, bitpix = 32L, endian = "big")
  on.exit(unlink(x_big@path), add = TRUE)
  expect_equal(cifti_values(x_big), matrix(c(-2147483648, -1, -1, 2), 2))
})

test_that("cifti_values applies valid scaling and ignores invalid NIfTI scaling", {
  x <- .cifti_raw_image(c(1L, 2L, 3L, 4L),
                        datatype = 512L, bitpix = 16L, slope = 2, intercept = 5)
  on.exit(unlink(x@path), add = TRUE)
  expect_equal(cifti_values(x), matrix(c(7, 9, 11, 13), 2))
  x@header$scl_slope <- 0
  x@header$scl_intercept <- 99
  expect_equal(cifti_values(x), matrix(1:4, 2))
})

test_that("standard-layout selections make one bounded contiguous payload read", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("series.dtseries.nii"))
  original <- neuroim2:::.cifti_read_elements
  calls <- list()
  local_mocked_bindings(.cifti_payload_block_bytes = 24L,
                        .cifti_read_elements = function(con, header, element_offset, n) {
    calls[[length(calls) + 1L]] <<- c(offset = element_offset, n = n)
    original(con, header, element_offset, n)
  })
  expect_equal(cifti_values(x, maps = 2:4, structure = "CORTEX_LEFT"),
               matrix(c(12, 13, 19, 20, 26, 27), nrow = 3, byrow = TRUE))
  expect_equal(calls, list(c(offset = 30, n = 6), c(offset = 36, n = 6)))
  expect_true(all(vapply(calls, function(call) call[["n"]] * (x@header$bitpix / 8) <= 24,
                              logical(1))))
})

test_that("brain-fast whole-map selections coalesce adjacent maps", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("reversed.dtseries.nii"))
  original <- neuroim2:::.cifti_read_elements
  calls <- list()
  local_mocked_bindings(.cifti_read_elements = function(con, header, element_offset, n) {
    calls[[length(calls) + 1L]] <<- c(offset = element_offset, n = n)
    original(con, header, element_offset, n)
  })
  expect_equal(cifti_values(x, maps = 2:4), matrix(7:27, nrow = 3, byrow = TRUE))
  expect_equal(calls, list(c(offset = 7, n = 21)))
})

test_that("even one long series and whole reversed maps obey the payload cap", {
  skip_if_not_installed("xml2")
  original <- .cifti_read_elements
  calls <- list()
  local_mocked_bindings(.cifti_payload_block_bytes = 8,
    .cifti_read_elements = function(con, header, element_offset, n) {
      calls[[length(calls) + 1L]] <<- c(element_offset, n)
      original(con, header, element_offset, n)
    })
  expected <- matrix(0:41, 6, 7, byrow = TRUE)
  for (name in c("series.dtseries.nii", "reversed.dtseries.nii")) {
    x <- read_cifti(.cifti_value_fixture(name))
    for (grays in list(NULL, c(7L, 1L, 7L))) {
      calls <- list()
      out <- cifti_values(x, maps = c(4, 2, 4), grayordinates = grays)
      sel <- if (is.null(grays)) 1:7 else grays
      expect_equal(out, expected[c(4, 2, 4), sel])
      sizes <- vapply(calls, function(z) z[2L], numeric(1))
      expect_lte(max(sizes) * 4, 8)
      count <- if (x@axes$brain_dimension == 1L) 6L else 2L
      expect_equal(sum(sizes), length(unique(sel)) * count)
    }
  }
})

test_that("large offsets use double precision arithmetic", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("reversed.dtseries.nii"))
  # Simulate a large reversed file without allocating GiB in package checks.
  x@header$dimensions[7L] <- 100000000
  offset <- NULL
  local_mocked_bindings(.cifti_read_elements = function(con, header, element_offset, n) {
    offset <<- header$vox_offset + element_offset * (header$bitpix / 8)
    rep(5, n)
  })
  expect_equal(.cifti_read_selected(x, maps = 100000000, grays = 7L), matrix(5, 1, 1))
  expect_equal(offset - x@header$vox_offset, (100000000 * 7 - 1) * 4)
})

test_that("selection rejects out-of-range double indices without coercion", {
  skip_if_not_installed("xml2")
  x <- read_cifti(.cifti_value_fixture("two-map.dscalar.nii"))
  expect_error(cifti_values(x, maps = 1e12), "outside")
  expect_error(cifti_values(x, grayordinates = matrix(1L)), "integer indices")
})

test_that("explicit grayordinates must all belong to the requested structure", {
  skip_if_not_installed("xml2")
  for (file in c("series.dtseries.nii", "reversed.dtseries.nii")) {
    x <- read_cifti(.cifti_value_fixture(file))
    expect_error(cifti_values(x, grayordinates = c(1, 6), structure = "CORTEX_RIGHT"),
                 "6 is outside structure")
    expect_equal(cifti_values(x, maps = 1L, grayordinates = c(3, 1, 3),
                              structure = "CORTEX_RIGHT"), matrix(c(2, 0, 2), 1L))
    expect_equal(dim(cifti_values(x, grayordinates = integer(), structure = "CORTEX_RIGHT")),
                 c(6L, 0L))
  }
})
