#' File-Backed Neuroimaging Vector Class
#'
#' @name FileBackedNeuroVec-class
#' @description
#' The \code{FileBackedNeuroVec} class represents a memory-efficient vector of neuroimaging data
#' that is stored on disk rather than in memory. This is particularly useful for large datasets
#' where memory constraints are a concern.
#'
#' @section Memory Management:
#' Data is read from disk on-demand, reducing memory usage compared to in-memory storage.
#' The trade-off is slightly slower access times due to disk I/O operations.
#'
#' @seealso \code{\link{FileBackedNeuroVec}} for creating instances of this class
#'
NULL

#' Create a FileBackedNeuroVec Object
#'
#' @title Create a File-Backed Neuroimaging Vector
#' @description
#' Constructs a \code{\linkS4class{FileBackedNeuroVec}} instance, which represents a file-backed
#' neuroimaging vector object. This constructor provides memory-efficient access to large
#' neuroimaging datasets by keeping the data on disk until needed.
#'
#' @param file_name A character string specifying the path to the neuroimaging file.
#'   Supported formats include NIFTI (.nii) and ANALYZE (.hdr/.img).
#' @param label Optional character string providing a label for the vector
#'
#' @return A new instance of class \code{\linkS4class{FileBackedNeuroVec}}.
#'
#' @details
#' The function performs the following operations:
#' \itemize{
#'   \item Reads the header information from the specified file
#'   \item Validates the dimensionality (must be 4D data)
#'   \item Creates a \code{\linkS4class{NeuroSpace}} object with appropriate metadata
#'   \item Initializes the file-backed vector with minimal memory footprint
#' }
#'
#' @examples
#' 
#' # Create a file-backed vector from a NIFTI file
#' fbvec <- FileBackedNeuroVec(system.file("extdata", "global_mask_v4.nii", package = "neuroim2"))
#'
#' # Access specific volumes without loading entire dataset
#' first_vol <- sub_vector(fbvec, 1)
#' 
#'
#' @seealso 
#' \code{\linkS4class{NeuroSpace}} for spatial metadata management,
#' \code{\link{read_header}} for header information extraction,
#' \code{\link{sub_vector}} for data access methods
#'
#' @importFrom methods new
#'
#' @export
FileBackedNeuroVec <- function(file_name, label = basename(file_name)) {
  if (!is.character(file_name) || length(file_name) != 1) {
    cli::cli_abort("{.arg file_name} must be a single character string.")
  }
  if (!file.exists(file_name)) {
    cli::cli_abort("File {.path {file_name}} does not exist.")
  }

  meta <- .read_volume_header(file_name)
  if (length(meta@dims) != 4) {
    cli::cli_abort("Input data must be 4-dimensional (3D + time), not {length(meta@dims)}D.")
  }
  
  sp <- NeuroSpace(meta@dims, meta@spacing, meta@origin,
                   meta@spatial_axes, trans(meta))

  out <- new("FileBackedNeuroVec",
      space = sp,
      meta = meta,
      label = label,
      volume_labels = nifti_volume_labels(meta@header, expected_length = meta@dims[4]))
  .attach_header(out, meta)
}

#' Extract Sub-vector from FileBackedNeuroVec
#'
#' @description
#' Extracts a subset of volumes from a file-backed neuroimaging vector and returns
#' them as a dense (in-memory) vector.
#'
#' @param x A \code{\linkS4class{FileBackedNeuroVec}} object.
#' @param i A numeric vector specifying the indices of volumes to extract.
#'
#'
#' @details
#' This method efficiently reads only the requested volumes from disk, converting them
#' to an in-memory representation. The spatial metadata is preserved but adjusted to
#' reflect the new number of volumes.
#'
#' Memory usage is proportional to the number of volumes requested, not the size of
#' the full dataset.
#'
#'
#' @export
#' @rdname sub_vector-methods
setMethod(f = "sub_vector", 
          signature = signature(x = "FileBackedNeuroVec", i = "numeric"),
          def = function(x, i) {
            if (!is.numeric(i) || any(is.na(i))) {
              cli::cli_abort("{.arg i} must be a numeric vector without NA values.")
            }
            if (!all(i >= 1) || !all(i <= dim(x)[4])) {
              cli::cli_abort("{.arg i} is out of bounds: must be in [1, {dim(x)[4]}].")
            }

            mat <- read_mapped_vols(x@meta, i)
            sp <- add_dim(drop_dim(space(x)), length(i))
            out <- DenseNeuroVec(
              mat,
              sp,
              label = x@label,
              volume_labels = .subset_volume_labels(volume_labels(x), i)
            )
            out@header <- x@header
            out
          })

#' Convert FileBackedNeuroVec to List
#'
#' @description
#' Converts a FileBackedNeuroVec object to a list of DenseNeuroVol objects.
#'
#' @param x A FileBackedNeuroVec object.
#'
#'
#' @details
#' This method creates a deferred list, where each element is a DenseNeuroVol
#' object representing a single volume from the FileBackedNeuroVec.
#'
#'
#' @export
#' @rdname as.list-methods
#' @return A list of DenseNeuroVol objects
setMethod(f = "as.list", 
          signature = signature(x = "FileBackedNeuroVec"),
          def = function(x) {
            D4 <- dim(x)[4]
            f <- function(i) {
              drop(sub_vector(x, i))
            }
            deflist::deflist(f, D4)
          })

#' @rdname as.matrix-methods
#' @export
setMethod(f = "as.matrix",
          signature = signature(x = "FileBackedNeuroVec"),
          def = function(x, ...) {
            # One decode of every volume, already voxels x time and scaled.
            # t(series(...)) came back 1 x n for a one-volume file, because
            # series() drops a single row to a vector.
            read_mapped_vols(x@meta, seq_len(dim(x)[4]))
          })

setAs(from = "FileBackedNeuroVec", to = "matrix",
      def = function(from) {
        as.matrix(from)
      })

#' Linear Access Method for FileBackedNeuroVec
#'
#' @param x A FileBackedNeuroVec object
#' @param i A numeric vector of indices
#' 
#' @examples
#' \donttest{
#' # Create a small NeuroVec and save it
#' nvec <- NeuroVec(matrix(1:32, 8, 4), NeuroSpace(c(2,2,2,4)))
#' tmp <- tempfile(fileext = ".nii")
#' write_vec(nvec, tmp)
#' 
#' # Load as FileBackedNeuroVec and access values
#' fbvec <- FileBackedNeuroVec(tmp)
#' values <- linear_access(fbvec, 1:10)
#' 
#' # Clean up
#' unlink(tmp)
#' }
#'
#' @export
#' @rdname linear_access-methods
setMethod(
  f = "linear_access",
  signature = signature(x = "FileBackedNeuroVec", i = "numeric"),
  def = function(x, i) {
    if (!is.numeric(i) || any(is.na(i))) {
      cli::cli_abort("{.arg i} must be a numeric vector without NA values.")
    }
    if (!all(i >= 1) || !all(i <= prod(dim(x)))) {
      cli::cli_abort("{.arg i} is out of bounds: must be in [1, {prod(dim(x))}].")
    }
    
    meta <- x@meta
    # Linear index i is element i of the payload, so read just those elements
    # (in file order, neighbours in one run). Reading every volume the
    # request touched meant a single voxel's series read the whole file.
    vals <- nifti_read_elements_cpp(meta@data_file, as.numeric(meta@data_offset),
                                    trunc(as.numeric(i)) - 1,
                                    .getDataCode(meta@data_type),
                                    .meta_needs_swap(meta),
                                    .meta_is_gzipped(meta))
    .scale_linear_values(vals, meta, i, prod(dim(x)[1:3]))
  }
)

#' Apply per-volume source scaling to values at linear indices `i`.
#' @keywords internal
#' @noRd
.scale_linear_values <- function(vals, meta, i, nels) {
  if (length(vals) == 0L) return(vals)
  single <- length(meta@slope) <= 1L && length(meta@intercept) <= 1L
  if (single) {
    p <- .data_scale_params(meta, 1L)
    if (p$slope == 1 && p$intercept == 0) return(vals)
    return(vals * p$slope + p$intercept)
  }
  volumes <- (i - 1) %/% nels + 1
  uv <- unique(volumes)
  pars <- lapply(uv, function(v) .data_scale_params(meta, index = v))
  pos <- match(volumes, uv)
  slopes <- vapply(pars, `[[`, numeric(1), "slope")[pos]
  inters <- vapply(pars, `[[`, numeric(1), "intercept")[pos]
  vals * slopes + inters
}

#' @rdname mask-methods
#' @export
setMethod("mask", "FileBackedNeuroVec",
          function(x) {
            # FileBackedNeuroVec represents complete 4D data
            # Return a filled mask for the 3D spatial dimensions
            # drop_dim() keeps the affine; a space rebuilt from spacing and
            # origin alone is RAS and axis-aligned, which mirrors or rotates
            # the mask of any LAS or oblique image
            LogicalNeuroVol(array(TRUE, dim(x)[1:3]), drop_dim(space(x)))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "FileBackedNeuroVec", mask = "ANY"),
          function(x, mask) {
            dense <- sub_vector(x, seq_len(dim(x)[4]))
            apply_mask(dense, mask)
          })

#' @rdname clip_level-methods
#' @export
setMethod("clip_level", signature(x = "FileBackedNeuroVec"),
          function(x, mfrac = 0.5, gradual = FALSE, representative = "median") {
            dense <- sub_vector(x, seq_len(dim(x)[4]))
            clip_level(dense, mfrac = mfrac, gradual = gradual, representative = representative)
          })

#' @rdname automask-methods
#' @export
setMethod("automask", signature(x = "FileBackedNeuroVec"),
          function(x,
                   mfrac = 0.5,
                   gradual = TRUE,
                   representative = "mean_abs",
                   peels = 1L,
                   peel_threshold = 17L,
                   connect = c("26-connect", "18-connect", "6-connect")) {
            dense <- sub_vector(x, seq_len(dim(x)[4]))
            automask(
              dense,
              mfrac = mfrac,
              gradual = gradual,
              representative = representative,
              peels = peels,
              peel_threshold = peel_threshold,
              connect = connect
            )
          })
