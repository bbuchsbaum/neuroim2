#' @include all_class.R
{}
#' @include all_generic.R
{}

## -------------------------------------------------------------------------
## Memory mapping
##
## There used to be a session-wide cache of mmap handles keyed on the file
## name. Nothing ever invalidated it, so a read after the file was rewritten
## or replaced used the old mapping (stale values, or an out-of-bounds error
## when the file had grown), and every file read kept a descriptor open until
## the session ended. Mapping is cheap -- mmap() plus munmap() of a 59 MB file
## measured 0.18 ms, against 66 ms to gather 6 million of its elements -- so
## each read now maps, reads and unmaps.
## -------------------------------------------------------------------------

#' Why an image cannot be memory mapped, or NULL when it can.
#' @keywords internal
#' @noRd
.mmap_unavailable_reason <- function(meta) {
  dt <- toupper(meta@data_type)
  if (.meta_is_gzipped(meta)) {
    "the file is gzip-compressed, and a compressed stream cannot be mapped"
  } else if (.meta_needs_swap(meta)) {
    paste0("its byte order (", meta@endian, "-endian) differs from this ",
           "machine's (", .Platform$endian, "-endian)")
  } else if (!dt %in% .MMAP_TYPES) {
    paste0("memory mapping is not available for ", dt, " data")
  } else {
    NULL
  }
}

#' Data types the mmap package can serve without loss.
#' @keywords internal
#' @noRd
.MMAP_TYPES <- c("BYTE", "UBYTE", "SHORT", "USHORT", "INT", "FLOAT", "DOUBLE")

#' Abort unless `meta` can be memory mapped, naming the reason.
#' @keywords internal
#' @noRd
.assert_mmap_ok <- function(meta, what = "This image") {
  reason <- .mmap_unavailable_reason(meta)
  if (!is.null(reason)) {
    cli::cli_abort(c(
      "{what} cannot be memory mapped: {reason}.",
      "i" = "File: {.path {meta@data_file}}.",
      "i" = "Read it with {.code read_vec(mode = \"normal\")} or
             {.code read_vec(mode = \"filebacked\")}, which decode every
             NIfTI data type, byte order and compression."
    ))
  }
  invisible(meta)
}

#' Map the payload of an image.
#'
#' Returns `list(map, offset)`: element `i` of the image is `map[i + offset]`.
#' When the data offset is a multiple of the element size the file is mapped
#' from byte 0 and `offset` counts the elements before the data. Otherwise no
#' element offset can express it (vox_offset 356 with 8-byte data, say), so
#' the map starts at the data itself and `offset` is 0. mmap() rounds that
#' start down to a page boundary and serves elements from the remainder on,
#' but sizes the mapping as if it had not rounded, which leaves the last
#' partial page of the file unmapped; the length passed here covers it.
#' @keywords internal
#' @noRd
.mmap_open <- function(meta) {
  .require_mmap()
  .assert_mmap_ok(meta)
  path <- normalizePath(path.expand(meta@data_file), mustWork = TRUE)
  mode <- .getMMapMode(meta@data_type)
  prot <- mmap::mmapFlags("PROT_READ")
  width <- .getDataSize(meta@data_type)
  off <- as.numeric(meta@data_offset)
  need <- prod(as.numeric(meta@dims))
  have <- floor((file.size(path) - off) / width)
  if (!is.finite(have) || have < need) {
    cli::cli_abort(c(
      "{.path {meta@data_file}} is truncated.",
      "x" = "The header describes {need} element{?s} from byte {off} on, but
             the file holds {max(have, 0)}."
    ))
  }
  if (off %% width == 0) {
    return(list(map = mmap::mmap(path, mode = mode, prot = prot),
                offset = off / width))
  }
  probe <- mmap::mmap(path, mode = mmap::uint8(), prot = prot)
  page <- get("pagesize", envir = probe, inherits = FALSE)
  mmap::munmap(probe)
  map <- mmap::mmap(path, mode = mode, prot = prot, off = as.integer(off),
                    len = file.size(path) - off + off %% page)
  list(map = map, offset = 0)
}

#' Delete `path` when the mmap handle `handle` is garbage collected or R exits.
#' @keywords internal
#' @noRd
.remove_with_handle <- function(handle, path) {
  force(path)
  reg.finalizer(handle, function(e) {
    try(mmap::munmap(e), silent = TRUE)
    unlink(path)
  }, onexit = TRUE)
  invisible(handle)
}

#' Is this mmap handle still mapped? A handle restored by readRDS() or sent to
#' another process keeps its fields but has a NULL pointer.
#' @keywords internal
#' @noRd
.mmap_is_live <- function(handle) {
  p <- tryCatch(get("data", envir = handle, inherits = FALSE),
                error = function(e) NULL)
  inherits(p, "externalptr") && !identical(p, methods::new("externalptr"))
}

#' Inflate a gzip file to `dest` with base R, in bounded chunks.
#' @keywords internal
#' @noRd
.gunzip_to <- function(src, dest) {
  inp <- gzfile(path.expand(src), "rb")
  on.exit(close(inp), add = TRUE)
  out <- file(dest, "wb")
  on.exit(close(out), add = TRUE)
  repeat {
    chunk <- readBin(inp, what = "raw", n = 16777216L)
    if (length(chunk) == 0L) break
    writeBin(chunk, out)
  }
  invisible(dest)
}

#' Ensure that the input connection for BinaryReader is seekable
#'
#' @param con A connection object used for reading.
#' @param byte_offset Byte offset to move to.
#' @param bytes_per_element Number of bytes per element.
#' @param data_type The R data type.
#' @param endian The endianness of the data.
#'
#' @keywords internal
#' @noRd
ensure_reader_seekable <- function(con, byte_offset, bytes_per_element, data_type, endian) {
  if (!inherits(con, "gzfile")) {
    test <- try(seek(con, where = byte_offset, origin="start"), silent=TRUE)
    if(inherits(test, "try-error"))
      stop("Input connection must be seekable for Binary I/O.")
  } else {
    # A gzip stream cannot seek: read and discard the header bytes. They are
    # skipped as raw bytes -- skipping them as `data_type` passed the
    # NIfTI-style type name ("DOUBLE") to readBin(), which does not know it,
    # and left the stream at the wrong position.
    n <- as.integer(byte_offset)
    skipped <- readBin(con, what = "raw", n = n)
    if (length(skipped) != n) {
      stop("Unable to advance gzipped input to requested offset; file may be truncated")
    }
  }
  invisible(NULL)
}

#' Ensure that the output connection for BinaryWriter is seekable
#'
#' @param con A connection object used for writing.
#' @param byte_offset Byte offset to move to.
#'
#' @keywords internal
#' @noRd
ensure_writer_seekable <- function(con, byte_offset) {
  if (!inherits(con, "gzfile")) {
    test <- try(seek(con, where = byte_offset, origin="start"), silent=TRUE)
    if (inherits(test, "try-error")) {
      stop("Output connection must be seekable for Binary I/O.")
    }
  } else {
    # For gzipped output, do nothing here,
    # because write_nifti_header() applies the necessary offset/padding.
  }
  invisible(NULL)
}

#' Read Data Using Memory Mapping
#'
#' Read data from a memory-mapped file based on metadata and indices.
#'
#' @param meta An object of class \linkS4class{ImageMetadata} containing file metadata
#' @param idx Integer vector of indices specifying elements to read
#' @return A numeric vector of values read from the memory-mapped file
#' @keywords internal
#' @noRd
.read_mmap <- function(meta, idx) {
  m <- .mmap_open(meta)
  on.exit(mmap::munmap(m$map), add = TRUE)
  .mmap_as_double(if (m$offset == 0) m$map[idx] else m$map[idx + m$offset])
}

#' Mapped values as double.
#'
#' The mmap package returns R integers for the integer modes, and R's integer
#' NA is the bit pattern of INT_MIN. Only an int32 map can produce it, and an
#' int32 voxel has no NA, so NA here is a stored -2147483648.
#' @keywords internal
#' @noRd
.mmap_as_double <- function(vals) {
  if (!is.integer(vals)) return(as.numeric(vals))
  out <- as.numeric(vals)
  if (anyNA(vals)) out[is.na(vals)] <- -2147483648
  out
}

## -------------------------------------------------------------------------
## Building a dense image without copying the payload
##
## `new("DenseNeuroVec", .Data = <array>, ...)` duplicates the array, because
## by the time the slot is assigned the value is referenced from more than one
## place. On a 200-volume run that is a 236 MB copy, and it measured as much as
## the compiled read that produced the data. An S4 object extending a basic
## type *is* that vector with the slots as attributes and the S4 bit set, so
## setting the attributes in place and calling asS4() gives an identical()
## object -- the same technique the ROI constructors use, and verified against
## new() in tests/testthat/test-io-conformance.R.
## -------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.dense_proto_cache <- new.env(parent = emptyenv())

#' @keywords internal
#' @noRd
.dense_class_attr <- function(class_name) {
  hit <- .dense_proto_cache[[class_name]]
  if (!is.null(hit)) return(hit)
  proto <- switch(
    class_name,
    DenseNeuroVec = new("DenseNeuroVec", .Data = array(0, c(1L, 1L, 1L, 1L)),
                        space = NeuroSpace(c(1L, 1L, 1L, 1L)), label = "",
                        volume_labels = ""),
    DenseNeuroVol = new("DenseNeuroVol", .Data = array(0, c(1L, 1L, 1L)),
                        space = NeuroSpace(c(1L, 1L, 1L))),
    cli::cli_abort("No prototype for {.cls {class_name}}.")
  )
  cls <- attr(proto, "class")
  .dense_proto_cache[[class_name]] <- cls
  cls
}

#' Build a DenseNeuroVec around `data` without duplicating it.
#'
#' `data` must be a plain double vector or array of the right length, not
#' referenced elsewhere by the caller.
#' @keywords internal
#' @noRd
.dense_neurovec_inplace <- function(data, space, label, volume_labels, header = list()) {
  if (!is.double(data) || is.object(data)) {
    cli::cli_abort("Internal: dense payload must be a plain double vector.")
  }
  d <- dim(space)
  if (length(d) != 4L) {
    cli::cli_abort("Internal: a DenseNeuroVec needs a 4-dimensional space.")
  }
  if (length(data) != prod(d)) {
    cli::cli_abort("Internal: payload length {length(data)} does not match
                    space {paste(d, collapse = ' x ')}.")
  }
  attributes(data) <- list(dim = as.integer(d),
                           label = label,
                           volume_labels = volume_labels,
                           space = space,
                           header = header,
                           class = .dense_class_attr("DenseNeuroVec"))
  asS4(data)
}

#' @keywords internal
#' @noRd
.dense_neurovol_inplace <- function(data, space, header = list()) {
  if (!is.double(data) || is.object(data)) {
    cli::cli_abort("Internal: dense payload must be a plain double vector.")
  }
  d <- dim(space)
  if (length(d) != 3L) {
    cli::cli_abort("Internal: a DenseNeuroVol needs a 3-dimensional space.")
  }
  if (length(data) != prod(d)) {
    cli::cli_abort("Internal: payload length {length(data)} does not match
                    space {paste(d, collapse = ' x ')}.")
  }
  attributes(data) <- list(dim = as.integer(d),
                           space = space,
                           header = header,
                           class = .dense_class_attr("DenseNeuroVol"))
  asS4(data)
}

## -------------------------------------------------------------------------
## Compiled payload access
##
## These are the entry points every bulk read and write goes through.
## `readBin`/`writeBin` walk R's connection layer and convert element by
## element; on 7.2M int16 values that measured ~9x the cost of the equivalent
## fread-and-convert loop, and the gap is the same shape for every datatype.
## Reading always lands in `double`, which is also what keeps an int32 voxel
## holding INT_MIN from becoming NA on the way through an R integer vector.
## -------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.meta_is_gzipped <- function(meta) {
  identical(meta@descriptor@data_encoding, "gzip") || endsWith(meta@data_file, ".gz")
}

#' @keywords internal
#' @noRd
.meta_needs_swap <- function(meta) {
  !identical(meta@endian, .Platform$endian)
}

#' Read `n` elements of image data starting at element `first` (1-based).
#' @keywords internal
#' @noRd
.read_data_block <- function(meta, first = 1, n) {
  code <- .getDataCode(meta@data_type)
  width <- .getDataSize(meta@data_type)
  offset <- as.numeric(meta@data_offset) + (as.numeric(first) - 1) * width
  nifti_read_data_cpp(meta@data_file, offset, as.numeric(n), code,
                      .meta_needs_swap(meta), .meta_is_gzipped(meta))
}

#' Read whole volumes from a 4-D image
#'
#' @param meta a \linkS4class{FileMetaInfo}
#' @param idx 1-based volume indices, in output order
#' @return a \code{prod(dim[1:3])} x \code{length(idx)} matrix of scaled values,
#'   i.e. voxels down the columns -- the layout \code{DenseNeuroVec} stores.
#' @keywords internal
#' @noRd
read_mapped_vols <- function(meta, idx) {
  if (length(meta@dims) != 4) {
    cli::cli_abort("File must refer to a 4-dimensional image, not {length(meta@dims)}D.")
  }
  idx <- as.numeric(idx)
  nels <- prod(meta@dims[1:3])
  nimages <- meta@dims[4]

  if (length(idx) == 0L) {
    return(matrix(numeric(0), nels, 0L))
  }
  if (min(idx) < 1 || max(idx) > nimages) {
    cli::cli_abort("{.arg idx} must be in range [1, {nimages}], got [{min(idx)}, {max(idx)}].")
  }

  mat <- nifti_read_volumes_cpp(meta@data_file, as.numeric(meta@data_offset),
                                as.numeric(nels), idx,
                                .getDataCode(meta@data_type),
                                .meta_needs_swap(meta), .meta_is_gzipped(meta))
  .apply_data_scaling_matrix(mat, meta, idx)
}

#' Read Mapped Series from 4D Image
#'
#' Read a time series of data from a memory-mapped 4D image file.
#'
#' @param meta An object of class \linkS4class{ImageMetadata} containing file metadata
#' @param idx Integer vector of indices specifying elements to read
#' @return A numeric matrix of values with dimensions [time, voxels]
#' @keywords internal
#' @noRd
read_mapped_series <- function(meta, idx) {
  if (endsWith(meta@data_file, ".gz")) {
    stop(paste("Cannot create series_reader with gzipped file", meta@data_file))
  }

  if (length(meta@dims) != 4) {
    cli::cli_abort("File must refer to a 4-dimensional image, not {length(meta@dims)}D.")
  }
  nels <- prod(meta@dims[1:3])

  idx_set <- as.vector(outer(idx, (seq_len(meta@dims[4]) - 1L) * nels, "+"))
  ret <- .read_mmap(meta, idx_set)
  mat <- t(matrix(ret, length(idx), meta@dims[4]))
  # `mat` is [time x voxels]; scaling is per volume, i.e. per row here.
  for (t in seq_len(nrow(mat))) {
    pars <- .data_scale_params(meta, index = t)
    if (pars$slope == 1 && pars$intercept == 0) next
    mat[t, ] <- mat[t, ] * pars$slope + pars$intercept
  }
  mat
}

#' Read Mapped Data from 4D Image
#'
#' Read data from a memory-mapped 4D image file.
#'
#' @param meta An object of class \linkS4class{ImageMetadata} containing file metadata
#' @param idx Integer vector of indices specifying elements to read
#' @return A numeric vector of values
#' @keywords internal
#' @noRd
read_mapped_data <- function(meta, idx) {
  if (endsWith(meta@data_file, ".gz")) {
    stop(paste("Cannot create series_reader with gzipped file", meta@data_file))
  }

  if (length(meta@dims) != 4) {
    cli::cli_abort("File must refer to a 4-dimensional image, not {length(meta@dims)}D.")
  }
  ret <- .read_mmap(meta, idx)
}

#' Create Series Reader for 4D Image
#'
#' Create a closure function that can read time series data from a 4D image file.
#'
#' @param file_name Character string specifying the path to the 4D image file
#' @return A function that accepts parameters:
#'   \itemize{
#'     \item first: Integer index of first element to read
#'     \item last: Integer index of last element to read
#'     \item input: Optional connection object (if NULL, creates new connection)
#'   }
#' @keywords internal
#' @noRd
series_reader <- function(file_name) {
  if (endsWith(file_name, ".gz")) {
    stop(paste("Cannot create series_reader with gzipped file", file_name))
  }

  meta <- read_header(file_name)
  if (length(meta@dims) != 4) {
    cli::cli_abort("{.arg file_name} must refer to a 4-dimensional image, not {length(meta@dims)}D.")
  }
  nels <- prod(meta@dims[1:3])

  dtype <- .getRStorage(meta@data_type)

  f <- function(first, last, input=NULL) {
    if (is.null(input)) {
      input <- file(file_name, open="rb")
      close <- TRUE
    } else {
      close <- FALSE
    }

    res <- lapply(seq(1, meta@dims[4]), function(i) {
      seek(input, where=(i-1)*nels*meta@bytes_per_element + meta@data_offset + (first-1)*meta@bytes_per_element, origin="start")
      readBin(input, what=dtype, size=meta@bytes_per_element, n=(last-first)+1, endian=meta@endian)
    })

    if (close) {
      close(input)
    }

    do.call(rbind, res)
  }

  f
}

#' Create Binary Reader Object
#'
#' Create a new instance of the \linkS4class{BinaryReader} class for reading bulk binary data.
#'
#' @param input Character string (file name) or connection object to read from
#' @param byte_offset Integer specifying bytes to skip at start of input
#' @param data_type Character string specifying R data type ('integer', 'double', etc.)
#' @param bytes_per_element Integer specifying bytes per data element (e.g., 4 or 8)
#' @param endian Character string specifying endianness ('big' or 'little', default: platform-specific)
#' @param signed Logical indicating if data type is signed (default: TRUE)
#' @return An object of class \linkS4class{BinaryReader}
#' @examples
#' \donttest{
#' # Create a temporary binary file
#' tmp <- tempfile()
#' writeBin(rnorm(100), tmp, size = 8)
#'
#'
#' # Read from existing connection with offset
#' con <- file(tmp, "rb")
#' reader <- BinaryReader(con, byte_offset=0,
#'                       data_type = "DOUBLE", bytes_per_element = 8L)
#' close(reader)
#'
#' # Clean up
#' unlink(tmp)
#' }
#' @seealso \code{\link{BinaryWriter}} for writing binary data
#' @export
BinaryReader <- function(input, byte_offset, data_type, bytes_per_element,
                        endian = .Platform$endian, signed = TRUE) {
  if (is.character(input)) {
    # file() decompresses a gzip file transparently but reports class "file",
    # and seek() on it moves through the compressed bytes; open gzip input as
    # a gzfile so the offset is skipped in the decompressed stream.
    con <- if (.is_gzip_file(input)) gzfile(input, open = "rb") else file(input, open = "rb")
    new("BinaryReader", input = con,
        byte_offset = as.integer(byte_offset),
        data_type = data_type,
        bytes_per_element = as.integer(bytes_per_element),
        endian = endian, signed = signed)
  } else {
    stopifnot(inherits(input, "connection"))
    new("BinaryReader", input = input,
        byte_offset = as.integer(byte_offset),
        data_type = data_type,
        bytes_per_element = as.integer(bytes_per_element),
        endian = endian, signed = signed)
  }
}

#' Create Binary Writer Object
#'
#' Create a new instance of the \linkS4class{BinaryWriter} class for writing bulk binary data.
#'
#' @param output Character string (file name) or connection object to write to
#' @param byte_offset Integer specifying bytes to skip at start of output
#' @param data_type Character string specifying R data type ('integer', 'double', etc.)
#' @param bytes_per_element Integer specifying bytes per data element (e.g., 4 or 8)
#' @param endian Character string specifying endianness ('big' or 'little', default: platform-specific)
#' @return An object of class \linkS4class{BinaryWriter}
#' @examples
#' \donttest{
#'
#' tmp <- tempfile()
#' # Write to existing connection with offset
#' con <- file(tmp, "wb")
#' writer <- BinaryWriter(con, byte_offset = 100L,
#'                       data_type = "integer", bytes_per_element = 4L)
#' close(writer)
#' unlink(tmp)
#' }
#' @seealso \code{\link{BinaryReader}} for reading binary data
#' @export
BinaryWriter <- function(output, byte_offset, data_type, bytes_per_element,
                        endian = .Platform$endian) {
  if (is.character(output)) {
    new("BinaryWriter", output = file(output, open = "wb"),
        byte_offset = as.integer(byte_offset),
        data_type = data_type,
        bytes_per_element = as.integer(bytes_per_element),
        endian = endian)
  } else {
    stopifnot(inherits(output, "connection"))
    new("BinaryWriter", output = output,
        byte_offset = as.integer(byte_offset),
        data_type = data_type,
        bytes_per_element = as.integer(bytes_per_element),
        endian = endian)
  }
}

#' TRUE when a file starts with the gzip magic bytes
#' @keywords internal
#' @noRd
.is_gzip_file <- function(path) {
  con <- file(path, open = "rb", raw = TRUE)
  on.exit(close(con))
  b <- readBin(con, what = "raw", n = 2L)
  length(b) == 2L && b[1] == as.raw(0x1f) && b[2] == as.raw(0x8b)
}

## some code duplication here.
setMethod(f="initialize", signature=signature(.Object="BinaryReader"),
		def=function(.Object, input, byte_offset, data_type, bytes_per_element, endian, signed) {
			.Object@input <- input
			.Object@byte_offset <- as.integer(byte_offset)
			.Object@data_type <- data_type
			.Object@bytes_per_element <- as.integer(bytes_per_element)
			.Object@endian <- endian
			.Object@signed <- signed

			# Ensure the reader's connection is seekable (or properly skipped if gzipped)
			ensure_reader_seekable(.Object@input, .Object@byte_offset, .Object@bytes_per_element, .Object@data_type, .Object@endian)

			.Object
		})

## code duplication, fix me
setMethod(f="initialize", signature=signature(.Object="BinaryWriter"),
		def=function(.Object, output, byte_offset, data_type, bytes_per_element, endian) {
			.Object@output <- output
			.Object@byte_offset <- as.integer(byte_offset)
			.Object@data_type <- data_type
			.Object@bytes_per_element <- as.integer(bytes_per_element)
			.Object@endian <- endian

			# Ensure that the writer's connection is seekable
			ensure_writer_seekable(.Object@output, .Object@byte_offset)

			.Object
		})

#' Read Elements from Binary Reader
#'
#' Read a specified number of elements from a \linkS4class{BinaryReader} object.
#'
#' @param x Object of class \linkS4class{BinaryReader}
#' @param num_elements Integer specifying number of elements to read
#' @return Numeric vector of read elements
#' @examples
#' \donttest{
#' # Create a temporary binary file with some test data
#' tmp <- tempfile()
#' con <- file(tmp, "wb")
#' test_data <- rnorm(100)
#' writeBin(test_data, con, size = 8)
#' close(con)
#'
#' # Create reader and read the data
#' reader <- BinaryReader(tmp, byte_offset = 0L,
#'                       data_type = "DOUBLE", bytes_per_element = 8L)
#' data <- read_elements(reader, 100)
#' close(reader)
#'
#' # Clean up
#' unlink(tmp)
#' }
#' @rdname read_elements-methods
#' @export
setMethod(f="read_elements", signature=signature(x= "BinaryReader", num_elements="numeric"),
			def=function(x, num_elements) {
			  n <- as.integer(num_elements)
			  if (length(n) != 1L || is.na(n) || n < 0L) {
			    stop("'num_elements' must be a single non-negative integer")
			  }
			  out <- readBin(x@input, what=.getRStorage(x@data_type), size=x@bytes_per_element, n=n, endian=x@endian, signed=x@signed)
			  if (length(out) != n) {
			    desc <- tryCatch(summary(x@input)$description, error = function(e) "<unknown>")
			    stop(sprintf(
			      "Unexpected EOF while reading binary data from %s (requested %d elements, got %d). File may be truncated.",
			      desc, n, length(out)
			    ))
			  }
			  out
			})


#' @examples
#' \donttest{
#' # Create a temporary binary file for writing
#' tmp <- tempfile()
#' writer <- BinaryWriter(tmp, byte_offset = 0L,
#'                       data_type = "DOUBLE", bytes_per_element = 8L)
#' # Write some data
#' write_elements(writer, rnorm(100))
#' close(writer)
#'
#' # Clean up
#' unlink(tmp)
#' }
#' @export
#' @rdname write_elements-methods
setMethod(f="write_elements", signature=signature(x= "BinaryWriter", els="numeric"),
		def=function(x, els) {
			if (.getRStorage(x@data_type) == "integer") {
				writeBin(as.integer(els), x@output, size=x@bytes_per_element, endian=x@endian)
			} else if (.getRStorage(x@data_type) == "double") {
				writeBin(as.double(els), x@output, size=x@bytes_per_element, endian=x@endian)
			} else {
				stop("failed to handle data type: ", x@data_type)
			}

		})

#' Close a BinaryReader or BinaryWriter
#'
#' Closes the underlying connection associated with a BinaryReader or BinaryWriter object.
#' This should be called when you're done with the reader/writer to free system resources.
#'
#' @param con The BinaryReader or BinaryWriter object to close.
#' @return Invisibly returns \code{NULL}, called for its side effect of closing the connection.
#' @examples
#' \donttest{
#' # Create a temporary file and write some data
#' tmp <- tempfile()
#' writer <- BinaryWriter(tmp, byte_offset = 0L,
#'                       data_type = "DOUBLE", bytes_per_element = 8L)
#' write_elements(writer, rnorm(100))
#' close(writer)
#'
#' # Read the data back
#' reader <- BinaryReader(tmp, byte_offset = 0L,
#'                       data_type = "DOUBLE", bytes_per_element = 8L)
#' data <- read_elements(reader, 100)
#' close(reader)
#'
#' # Clean up
#' unlink(tmp)
#' }
#'
#' @export
#' @rdname close-methods
setMethod(f="close", signature=signature(con= "BinaryReader"),
		def=function(con) {
			base::close(con@input)
		})


#' @rdname close-methods
#' @export
setMethod(f="close", signature=signature(con= "BinaryWriter"),
		def=function(con) {
			base::close(con@output)
		})


#' Create Column Reader Object
#'
#' Create a new instance of the \linkS4class{ColumnReader} class for reading column-oriented data.
#'
#' @param nrow Integer specifying number of rows in data
#' @param ncol Integer specifying number of columns in data
#' @param reader Function that takes column indices and returns matrix
#' @return An object of class \linkS4class{ColumnReader}
#' @examples
#'
#' reader_func <- function(cols) {
#'   matrix(rnorm(100 * length(cols)), 100, length(cols))
#' }
#' col_reader <- ColumnReader(nrow = 100L, ncol = 10L, reader = reader_func)
#'
#' @export
ColumnReader <- function(nrow, ncol, reader) {
  stopifnot(is.function(reader))
  new("ColumnReader", nrow=as.integer(nrow), ncol=as.integer(ncol), reader=reader)
}
