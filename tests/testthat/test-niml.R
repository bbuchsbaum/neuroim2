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

# A small AFNI-style NIML dataset: a group header, a text SPARSE_DATA block
# with two values per node, a binary INDEX_LIST and an attribute element.
write_niml_dset <- function(path, filename = "/data/sub-01/lh.niml.dset") {
  con <- file(path, "wb")
  on.exit(close(con))
  w <- function(s) writeBin(charToRaw(s), con)
  w(paste0('<AFNI_dataset\n  dset_type="Node_Bucket"\n  self_idcode="XYZ_abc"\n',
           '  filename="', filename, '"\n  ni_form="ni_group" >\n'))
  w(paste0('<SPARSE_DATA\n  ni_type="2*float"\n  ni_dimen="3"\n',
           '  data_type="Node_Bucket_data" >\n1.5 2.5\n3.5  4.5\n 5.5\t6.5\n</SPARSE_DATA>\n'))
  w(paste0('<INDEX_LIST\n  ni_form="binary.lsbfirst"\n  ni_type="int"\n  ni_dimen="3"\n',
           '  data_type="Node_Bucket_node_indices" >'))
  writeBin(c(10L, 20L, 30L), con, size = 4, endian = "little")
  w("</INDEX_LIST>\n")
  w(paste0('<AFNI_atr\n  ni_type="String"\n  ni_dimen="1"\n  atr_name="HISTORY_NOTE" >\n',
           ' "3dcalc -a x.nii"\n</AFNI_atr>\n</AFNI_dataset>\n'))
}

test_that("a text block with several values per node is read row by row", {
  path <- tempfile(fileext = ".niml.dset")
  on.exit(unlink(path), add = TRUE)
  write_niml_dset(path)
  els <- neuroim2:::parse_niml_file(path)
  labels <- vapply(els, `[[`, character(1), "label")
  expect_equal(labels[1:4], c("AFNI_dataset", "SPARSE_DATA", "INDEX_LIST", "AFNI_atr"))

  # One row per node in the file, nvols values per row: nvols x nodes,
  # the same layout as the binary branch
  expect_equal(els[[2]]$data, matrix(c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5), nrow = 2))
  # The next element is not swallowed by the text reader
  expect_equal(els[[3]]$data, matrix(c(10L, 20L, 30L), nrow = 1))
  expect_equal(els[[4]]$attr$atr_name, "HISTORY_NOTE")
})

test_that("attribute values keep slashes, and quoted values keep spaces", {
  path <- tempfile(fileext = ".niml.dset")
  on.exit(unlink(path), add = TRUE)
  write_niml_dset(path, filename = "/data/sub 01/lh.niml.dset")
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE, after = FALSE)
  hdr <- neuroim2:::parse_niml_header(con)
  expect_equal(hdr$label, "AFNI_dataset")
  expect_equal(hdr$attr$filename, "/data/sub 01/lh.niml.dset")
  expect_equal(hdr$attr$ni_form, "ni_group")

  # A self-closing element keeps its label without the slash
  expect_equal(neuroim2:::parse_niml_element("empty_el a=1 /")$label, "empty_el")
  expect_equal(neuroim2:::parse_niml_element("empty_el/")$label, "empty_el")
})

test_that("binary double blocks are read as 8-byte values", {
  path <- tempfile(fileext = ".niml")
  on.exit(unlink(path), add = TRUE)
  vals <- c(0.1, -2.25, 1e10, pi)
  con <- file(path, "wb")
  writeBin(charToRaw('<SPARSE_DATA ni_type="2*double" ni_dimen="2" ni_form="binary.lsbfirst">'), con)
  writeBin(vals, con, size = 8, endian = "little")
  writeBin(charToRaw("</SPARSE_DATA>"), con)
  close(con)

  rcon <- file(path, "rb")
  on.exit(close(rcon), add = TRUE, after = FALSE)
  parsed <- neuroim2:::parse_niml_next(rcon)
  expect_equal(parsed$data, matrix(vals, nrow = 2))
})
