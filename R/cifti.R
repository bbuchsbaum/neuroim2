#' A file-backed dense CIFTI-2 image
#'
#' @description An experimental, geometry-free descriptor for measurements
#' sampled at surface vertices and volume voxels. Opening an image reads its
#' header and axes. The numeric payload stays in the source file.
#' @slot path Absolute source path.
#' @slot header NIfTI-2 header, including the original extension bytes.
#' @slot axes Parsed measurement and brain-model mappings and file axis order.
#' @seealso \code{\link{read_cifti}}, \code{\link{cifti_values}}
#' @param x,object A file-backed CIFTI descriptor.
#' @exportClass CiftiImage
setClass("CiftiImage", slots = c(path = "character", header = "list", axes = "list"))

.cifti_extension_index <- function(header) {
  which(vapply(header$extensions, function(ext) ext@ecode == 32L, logical(1)))
}

.is_cifti_header <- function(header) {
  isTRUE(header$intent_code >= 3000L && header$intent_code < 3100L) ||
    length(.cifti_extension_index(header)) > 0L
}

.require_cifti_xml <- function() {
  if (!requireNamespace("xml2", quietly = TRUE)) {
    cli::cli_abort("Reading CIFTI metadata requires the optional package 'xml2'.")
  }
}

.open_cifti <- function(header) {
  if (!identical(header$encoding, "binary")) cli::cli_abort("Compressed CIFTI input is unsupported.")
  magic <- as.raw(c(110, 43, 50, 0, 13, 10, 26, 10))
  if (!identical(header$magic_bytes, magic)) cli::cli_abort("CIFTI requires a single-file NIfTI-2 header.")
  dims <- header$declared_dimensions
  # Some NIfTI writers omit a trailing singleton map axis from the rank.
  if (!(dims[1L] %in% c(5L, 6L)) || any(dims[2:5] != 1) ||
      dims[6L] < 1 || (dims[1L] == 6L && dims[7L] < 1) ||
      (dims[1L] == 5L && !(dims[7L] %in% 0:1))) {
    cli::cli_abort("Expected two CIFTI matrix dimensions in NIfTI-2.")
  }
  dims <- header$dimensions[6:7]
  if (any(dims > .Machine$integer.max)) cli::cli_abort("CIFTI dimensions exceed the R matrix limit.")
  if (!(header$intent_code %in% c(3002L, 3006L, 3007L))) {
    cli::cli_abort("Unsupported CIFTI intent {header$intent_code}. Supported intents are dense series, scalar and label.")
  }
  if (!(header$datatype %in% c(2L, 4L, 8L, 16L, 64L, 256L, 512L, 768L)) ||
      header$bitpix != 8L * .getDataSize(header$data_storage)) {
    cli::cli_abort("Unsupported or inconsistent CIFTI numeric storage.")
  }
  if (header$vox_offset < 544 || header$vox_offset %% 16 != 0 ||
      header$vox_offset + prod(dims) * (header$bitpix / 8) >= 2^53) {
    cli::cli_abort("Invalid or unrepresentable CIFTI payload extent.")
  }
  selected <- .cifti_extension_index(header)
  if (length(selected) != 1L) cli::cli_abort("CIFTI requires exactly one XML extension with code 32.")
  if (540 + total_extension_size(header$extensions) > header$vox_offset) {
    cli::cli_abort("Invalid CIFTI extension layout before the payload.")
  }
  .require_cifti_xml()
  bytes <- header$extensions[[selected]]@edata
  # CIFTI extensions can contain a terminating NUL and alignment padding.
  end <- match(as.raw(0), bytes, nomatch = length(bytes) + 1)
  if (end <= length(bytes) && any(bytes[end:length(bytes)] != as.raw(0))) {
    cli::cli_abort("Unexpected bytes after the end of the CIFTI XML extension.")
  }
  axes <- .cifti_parse_axes(rawToChar(bytes[seq_len(end - 1)]), dims, header$intent_code)
  header$source_stat <- file.info(header$file_name, extra_cols = FALSE)[c("size", "mtime")]
  new("CiftiImage", path = normalizePath(header$file_name, mustWork = TRUE),
      header = header, axes = axes)
}

#' Read a dense CIFTI-2 image
#'
#' @description Open an uncompressed dense scalar, label or time-series file
#' with the optional xml2 package. Only the header and mappings are read.
#' Keep the source file in place while using the descriptor. Reopen it after
#' its size or modification time changes.
#' @param file Path to a single-file CIFTI-2 image.
#' @param x A \code{CiftiImage} returned by \code{read_cifti()}.
#' @return \code{read_cifti()} returns a file-backed \code{CiftiImage}.
#' \code{dim(x)} gives the number of measurements and grayordinates, in that
#' order, including singleton axes. \code{cifti_values()} returns a numeric
#' matrix in the same order. \code{cifti_axes()} returns the measurement
#' mapping, brain models, metadata, and the zero-based XML dimension carrying
#' the brain models. \code{cifti_structures()} returns one row per brain model
#' with its name, type, zero-based offset and count. File-native vertex IDs
#' and voxel IJKs are zero-based. R selections are one-based.
#' @details In a standard dtseries file, each grayordinate's measurements
#' occupy one contiguous range. Selecting a structure permits sequential
#' reads of that range. Selecting a few measurements across the whole brain
#' may stream the entire payload in bounded blocks.
#'
#' For label maps, integer keys missing from the selected map's table are
#' returned unchanged with a warning. Noninteger or nonfinite keys are errors.
#' On a series axis, the interval in the stated unit is
#' \code{step * 10^exponent}; the first sample is \code{start * 10^exponent}.
#' The volume affine maps zero-based IJKs into units of
#' \code{10^meter_exponent} metres. The surface mapping contains vertex IDs
#' and the total number of vertices. Supply the matching mesh for rendering.
#' @examples
#' \dontrun{
#' x <- neuroim2::read_cifti("run.dtseries.nii")
#' cifti_structures(x)
#' x[2:4, ]
#' surface_values(x, "left", maps = 2:4)
#' as_neurovec(x, structure = "THALAMUS_LEFT")
#' }
#' @export
read_cifti <- function(file) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !file.exists(file) ||
      dir.exists(file)) cli::cli_abort("Expected a path to an existing CIFTI file.")
  if (endsWith(tolower(file), ".gz")) cli::cli_abort("Compressed CIFTI input is unsupported.")
  .open_cifti(read_nifti_header(file, strict_extensions = TRUE))
}

#' @rdname read_cifti
#' @export
cifti_axes <- function(x) x@axes

#' @rdname read_cifti
#' @export
cifti_structures <- function(x) x@axes$brain_models$structures

#' @rdname CiftiImage-class
#' @export
setMethod("dim", "CiftiImage", function(x) {
  dims <- as.integer(x@header$dimensions[6:7])
  if (x@axes$brain_dimension == 0L) rev(dims) else dims
})

#' @rdname CiftiImage-class
#' @export
setMethod("show", "CiftiImage", function(object) {
  dims <- dim(object)
  show_header("CiftiImage", paste("CIFTI-2 dense", object@axes$measurements$type))
  show_field("Dimensions", dims[1L], " measurements x ", dims[2L], " grayordinates")
  show_field("File", object@path)
})
