#' @keywords internal
#' @noRd
parse_niml_element <- function(el) {
  # Tokens are the label, then key=value pairs. A value may be quoted, in
  # which case it keeps any spaces or slashes; a key may lack a value.
  tokens <- regmatches(el, gregexpr('[^[:space:]"=]+(="[^"]*"|=[^[:space:]"]*)?|/', el))[[1]]
  tokens <- tokens[!tokens %in% c("", ">", "/")]
  if (length(tokens) == 0) {
    return(NULL)
  }
  # "</name>" and "<name/>" carry the slash on the label only
  label <- gsub("^/|/?>?$", "", tokens[1])
  if (length(tokens) == 1) {
    return(list(label = label, attr = NULL))
  }
  pairs <- tokens[-1]
  keys <- sub("=.*$", "", pairs)
  vals <- lapply(pairs, function(it) {
    if (!grepl("=", it, fixed = TRUE)) {
      return(NA_character_)
    }
    gsub('^"|"$', "", sub("^[^=]*=", "", it))
  })
  names(vals) <- keys
  list(label = label, attr = vals)
}

#' @keywords internal
#' @noRd
read_niml_data <- function(fconn, meta) {

  dtype <- meta$ni_type

  ## fails when data_type is Node_Bucket_node_indices
  dtype <- strsplit(as.character(dtype), "\\*")[[1]]

  if (length(dtype) == 2) {
    nvols <- as.integer(dtype[1])
    type <- dtype[2]
  } else {
    nvols <- 1
    type <- dtype[1]
  }

  type <- switch (type,
                  int="integer",
                  double="double",
                  float="double")


  nels <- as.integer(meta$ni_dimen)

  if (is.null(type)) {
    stop(paste("unrecognized type: ", dtype[length(dtype)]))
  }
  # NIML "double" is 8 bytes; "float" and "int" are 4
  size <- if (identical(dtype[length(dtype)], "double")) 8L else 4L

  form <- if (is.null(meta$ni_form)) "text" else meta$ni_form
  if (startsWith(form, "binary")) {
    endian <- if (form == "binary.msbfirst") "big" else "little"
    allvals <- readBin(fconn, what=type, size=size, n=nels*nvols, endian=endian)
    matrix(allvals, nvols, nels)
  } else {
    # Text form: one row per node with nvols values. The header's line may end
    # right after ">", or the first row may follow it on the same line.
    rows <- character(0)
    first <- readLines(fconn, n = 1)
    if (length(first) && nzchar(stringr::str_trim(first))) {
      rows <- first
    }
    rows <- c(rows, readLines(fconn, n = nels - length(rows)))
    vals <- unlist(strsplit(stringr::str_trim(rows), "[[:space:]]+"))
    if (length(vals) != nels * nvols) {
      stop(sprintf("NIML text block holds %d values; expected %d (%d nodes x %d)",
                   length(vals), nels * nvols, nels, nvols))
    }
    vals <- if (type == "integer") as.integer(vals) else as.numeric(vals)
    matrix(vals, nvols, nels)
  }
}
#' @keywords internal
#' @noRd
parse_niml_header <- function(fconn) {
  out <- c()
  STATE <- "BEGIN"
  while(TRUE ) {

    ch <- suppressWarnings(readChar(fconn,1))
    if (length(ch) == 0) {
      break
    } else if (ch == "<" && STATE == "BEGIN") {
      ## open header
      STATE <- "HEADER"
    } else if (ch == ">" && STATE == "HEADER") {
      STATE <- "END"
      break
    } else {
      out <- c(out, ch)
    }


  }

  out <- paste(out, collapse="")
  # Newlines separate attributes; quotes and slashes are handled per token
  out <- gsub("[\r\n\t]", " ", out)

  ret <- parse_niml_element(str_trim(out))
  ret
}

#' @keywords internal
#' @noRd
parse_niml_next <- function(fconn) {
  header <- parse_niml_header(fconn)
  if (!is.null(header$attr) && (header$label == "SPARSE_DATA" || header$label == "INDEX_LIST")) {
    header$data <- read_niml_data(fconn, header$attr)
    #while (readChar(fconn,1) != ">") { next }
  }
  out <- c()
  STATE <- "BEGIN"
  lastch <- ""
  while(TRUE ) {
    ch <- suppressWarnings(readChar(fconn,1))

    if (length(ch) == 0) {
      break
    } else if (ch == "<" && STATE == "BEGIN") {
      STATE <- "CLOSE_TAG"
    } else if (ch == ">" && STATE == "CLOSE_TAG") {
      ## open header
      STATE <- "END"
      break
    }
  }

  header

}

#' @keywords internal
#' @noRd
parse_niml_file <- function(fname, maxels=10000) {
  fconn <- file(fname, open="rb")
  #open(fconn, open="rb")
  fsize <- file.info(fname)$size
  out <- list()
  elcount <- 1
  out[[elcount]] <- parse_niml_header(fconn)
  while (seek(fconn, where=NA) < fsize && elcount < maxels) {
    elcount <- elcount + 1
    el <- parse_niml_next(fconn)
    out[[elcount]] <- el
  }

  close(fconn)

  out
}
