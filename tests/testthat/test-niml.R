# NIML element parsing and data blocks (internal reader in R/niml_io.R).

test_that("parse_niml_element keeps attributes and strips a trailing '>'", {
  el <- neuroim2:::parse_niml_element("SPARSE_DATA ni_type=3*float ni_dimen=2")
  expect_equal(el$label, "SPARSE_DATA")
  expect_equal(el$attr, list(ni_type = "3*float", ni_dimen = "2"))

  el2 <- neuroim2:::parse_niml_element("INDEX_LIST>")
  expect_equal(el2$label, "INDEX_LIST")
  expect_null(el2$attr)

  # A key with no value keeps its name with an NA value
  el3 <- neuroim2:::parse_niml_element("X flag ni_dimen=4")
  expect_equal(names(el3$attr), c("flag", "ni_dimen"))
  expect_true(is.na(el3$attr$flag))
  expect_equal(el3$attr$ni_dimen, "4")
})

test_that("parse_niml_header reads a header element from a connection", {
  hdr_path <- tempfile(fileext = ".niml")
  on.exit(unlink(hdr_path), add = TRUE)
  writeBin(charToRaw('<AFNI_atr atr_name="HISTORY_NOTE" ni_type="String">'), hdr_path)
  hcon <- file(hdr_path, "rb")
  on.exit(close(hcon), add = TRUE, after = FALSE)
  hdr <- neuroim2:::parse_niml_header(hcon)
  expect_equal(hdr$label, "AFNI_atr")
  expect_equal(hdr$attr[["atr_name"]], "HISTORY_NOTE")
  expect_equal(hdr$attr[["ni_type"]], "String")
})

test_that("parse_niml_next reads a text SPARSE_DATA block quietly", {
  text_path <- tempfile(fileext = ".niml")
  on.exit(unlink(text_path), add = TRUE)
  writeLines(c('<SPARSE_DATA ni_type="float" ni_dimen="3" ni_form="text">',
               "1.5", "2.5", "3.5", "</SPARSE_DATA>"), text_path)
  tcon <- file(text_path, "rb")
  on.exit(close(tcon), add = TRUE, after = FALSE)
  expect_silent(parsed <- neuroim2:::parse_niml_next(tcon))
  expect_equal(parsed$label, "SPARSE_DATA")
  expect_equal(parsed$data, matrix(c(1.5, 2.5, 3.5), nrow = 1))
})

test_that("NIML binary INDEX_LIST blocks read back the written integers", {
  bin_path <- tempfile(fileext = ".niml")
  on.exit(unlink(bin_path), add = TRUE)
  bcon <- file(bin_path, "wb")
  writeBin(charToRaw('<INDEX_LIST ni_type="3*int" ni_dimen="2" ni_form="binary.lsbfirst">'),
           bcon)
  writeBin(as.integer(1:6), bcon, size = 4L, endian = "little")
  writeBin(charToRaw("</INDEX_LIST>"), bcon)
  close(bcon)

  # 3 values per node, 2 nodes: column-major 3 x 2
  expected <- matrix(1:6, nrow = 3, ncol = 2)

  els <- neuroim2:::parse_niml_file(bin_path, maxels = 2L)
  expect_equal(els[[1]]$label, "INDEX_LIST")
  expect_equal(els[[1]]$attr$ni_type, "3*int")

  bcon_next <- file(bin_path, "rb")
  expect_silent(parsed_bin <- neuroim2:::parse_niml_next(bcon_next))
  close(bcon_next)
  expect_equal(parsed_bin$label, "INDEX_LIST")
  expect_equal(parsed_bin$data, expected)

  # Direct read_niml_data path after consuming the header
  bcon2 <- file(bin_path, "rb")
  on.exit(close(bcon2), add = TRUE, after = FALSE)
  neuroim2:::parse_niml_header(bcon2)
  mat <- neuroim2:::read_niml_data(bcon2, list(ni_type = "3*int", ni_dimen = "2",
                                               ni_form = "binary.lsbfirst"))
  expect_equal(mat, expected)
})
