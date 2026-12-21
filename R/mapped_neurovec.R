#' Memory-Mapped Neuroimaging Vector Class
#'
#' @name MappedNeuroVec-class
#' @description
#' The \code{MappedNeuroVec} class provides memory-efficient access to large neuroimaging
#' datasets through memory mapping. This allows processing of datasets larger than available
#' RAM by keeping data on disk and only loading requested portions into memory.
#'
#' @section Implementation Details:
#' The class uses the \code{mmap} package to establish a memory mapping between the file
#' and memory space. Key features include:
#' \itemize{
#'   \item Zero-copy access to file data
#'   \item Automatic memory management
#'   \item Support for large datasets
#'   \item Efficient random access
#' }
#'
#' @seealso \code{\link{MappedNeuroVec}} for creating instances of this class
#'
NULL

#' Create a Memory-Mapped Source for Neuroimaging Data
#'
#' @title Create a Memory-Mapped Data Source
#' @description
#' Creates a \code{\linkS4class{MappedNeuroVecSource}} object that manages the memory
#' mapping between a neuroimaging file and memory space. This is typically used internally
#' by \code{\link{MappedNeuroVec}} but can be created directly for custom access patterns.
#'
#' @param file_name Character string specifying the path to the neuroimaging file.
#'   Supported formats include NIFTI (.nii) and ANALYZE (.hdr/.img).
#'
#' @return A new \code{\linkS4class{MappedNeuroVecSource}} object containing:
#' \itemize{
#'   \item Meta information about the dataset
#'   \item File format details
#'   \item Dimensional information
#' }
#'
#' @details
#' The function performs several important checks:
#' \itemize{
#'   \item Validates file existence and permissions
#'   \item Reads and validates header information
#'   \item Ensures proper dimensionality (>= 3D)
#'   \item Verifies file format compatibility
#' }
#'
#' @examples
#' \donttest{
#' # Create source from NIFTI file
#' source <- MappedNeuroVecSource(system.file("extdata", "global_mask_v4.nii", package = "neuroim2"))
#'
#' # Check dimensions
#' dim(source@meta_info)
#'
#' # View header information
#' str(source@meta_info)
#' }
#'
#' @seealso
#' \code{\link{MappedNeuroVec}} for the main user interface,
#' \code{\link{read_header}} for header reading details
#'
#' @importFrom methods new
#'
#' @export
#' @rdname MappedNeuroVecSource-class
MappedNeuroVecSource <- function(file_name) {
  if (!is.character(file_name) || length(file_name) != 1) {
    cli::cli_abort("{.arg file_name} must be a single character string.")
  }
  if (!file.exists(file_name)) {
    cli::cli_abort("File {.path {file_name}} does not exist.")
  }
  if (file.access(file_name, mode = 4) != 0) {
    cli::cli_abort("File {.path {file_name}} is not readable.")
  }

  # Read and validate header
  meta <- .read_volume_header(file_name)
  if (length(dim(meta)) < 3) {
    cli::cli_abort("Input data must be at least 3-dimensional, not {length(dim(meta))}D.")
  }
  # A mapping serves the stored bytes as they are, so refuse anything whose
  # bytes are not the values: compressed, other-endian, or a type the mmap
  # package cannot represent.
  .assert_mmap_ok(meta)

  # x y z 1 t is a time series with a placeholder axis; a 3-D image is a
  # one-volume series. Either way the vector is 4-D, as from NeuroVecSource().
  meta <- .collapse_degenerate_4th_axis(meta)
  if (length(meta@dims) == 3L) {
    meta@dims <- c(meta@dims, 1L)
  }
  if (length(meta@dims) > 4L) {
    cli::cli_abort(c(
      "{.path {file_name}} is {length(meta@dims)}-dimensional
       ({paste(meta@dims, collapse = ' x ')}) and cannot be mapped as a 4-D vector.",
      "i" = "Read 5-D images with {.fn read_hyper_vec}."
    ))
  }

  new("MappedNeuroVecSource", meta_info = meta)
}

#' Create a Memory-Mapped Neuroimaging Vector
#'
#' @title Create a Memory-Mapped Vector for Neuroimaging Data
#' @description
#' Creates a \code{\linkS4class{MappedNeuroVec}} object that provides efficient,
#' memory-mapped access to large neuroimaging datasets. This allows processing of
#' data larger than available RAM by keeping it on disk and only loading requested
#' portions into memory.
#'
#' @param file_name Character string specifying the path to the neuroimaging file.
#'   Supported formats include NIFTI (.nii) and ANALYZE (.hdr/.img).
#' @param label Optional character string providing a label for the vector
#'
#' @return A new \code{\linkS4class{MappedNeuroVec}} object providing:
#' \itemize{
#'   \item Memory-mapped access to the data
#'   \item Spatial and temporal indexing
#'   \item Efficient data extraction
#'   \item Automatic memory management
#' }
#'
#' @details
#' The function implements several key features:
#' \itemize{
#'   \item Zero-copy access to file data
#'   \item Automatic memory management
#'   \item Support for large datasets
#'   \item Efficient random access
#'   \item Proper cleanup on object deletion
#' }
#'
#' Memory mapping is particularly useful when:
#' \itemize{
#'   \item Working with large datasets
#'   \item Only portions of data are needed at once
#'   \item Random access is required
#'   \item Multiple processes need to share data
#' }
#'
#' @examples
#' # Memory mapping needs the suggested mmap package
#' if (requireNamespace("mmap", quietly = TRUE)) {
#'   # Create mapped vector from NIFTI file
#'   mvec <- MappedNeuroVec(system.file("extdata", "global_mask_v4.nii", package = "neuroim2"))
#'
#'   # Extract first volume
#'   vol1 <- mvec[[1]]
#'
#'   # Get dimensions
#'   dim(mvec)
#'
#'   # Access specific timepoint
#'   timepoint <- mvec[, , , 2]
#' }
#'
#'
#' @seealso
#
#' \code{\link[mmap]{mmap}} for memory mapping details
#'
#' @importFrom methods new
#'
#' @export
#' @rdname MappedNeuroVec-class
MappedNeuroVec <- function(file_name, label = basename(file_name)) {
  .require_mmap()
  if (!is.character(file_name) || length(file_name) != 1) {
    cli::cli_abort("{.arg file_name} must be a single character string.")
  }
  if (!file.exists(file_name)) {
    cli::cli_abort("File {.path {file_name}} does not exist.")
  }

  # Create source and load data
  src <- MappedNeuroVecSource(file_name)
  load_data(src)
}


#' @rdname load_data-methods
#' @export
setMethod(f = "load_data",
          signature = "MappedNeuroVecSource",
          def = function(x) {
            # Extract meta information
            meta <- x@meta_info

            # Preserve normalized decoding parameters before discarding the
            # source metadata. Usually these are scalar; AFNI/source objects
            # can supply different parameters for individual volumes.
            nvol <- meta@dims[4]
            scale_indices <- if (length(meta@slope) <= 1L &&
                                 length(meta@intercept) <= 1L) 1L else seq_len(nvol)
            scales <- lapply(scale_indices, function(i) .data_scale_params(meta, i))
            slopes <- vapply(scales, `[[`, numeric(1), "slope")
            intercepts <- vapply(scales, `[[`, numeric(1), "intercept")

            # Element i of the image is element i + offset of the map; the
            # map refuses data it cannot serve as stored (see .mmap_open).
            m <- .mmap_open(meta)

            # Create space object
            bspace <- NeuroSpace(meta@dims,
                               meta@spacing,
                               meta@origin,
                               meta@spatial_axes,
                               trans = trans(meta))

            # Create mapped vector with basename as label
            out <- new("MappedNeuroVec",
                space = bspace,
                filemap = m$map,
                offset = as.integer(m$offset),
                slope = slopes,
                intercept = intercepts,
                label = basename(meta@data_file),
                volume_labels = nifti_volume_labels(meta@header, expected_length = nvol))
            .attach_header(out, meta)
          })

#' The live mmap handle of a MappedNeuroVec.
#'
#' A mapping is a process resource: saveRDS()/readRDS(), or sending the object
#' to a parallel worker, keeps the fields but not the mapping.
#' @keywords internal
#' @noRd
.mapped_filemap <- function(x) {
  fm <- x@filemap
  if (!.mmap_is_live(fm)) {
    path <- tryCatch(names(get("filedesc", envir = fm, inherits = FALSE)),
                     error = function(e) NULL)
    path <- if (length(path) && nzchar(path[1])) path[1] else x@label
    cli::cli_abort(c(
      "This {.cls MappedNeuroVec} is no longer mapped to {.path {path}}.",
      "i" = "A memory mapping does not survive {.fn saveRDS}/{.fn readRDS} or
             transfer to another R process.",
      "i" = "Recreate it with {.code MappedNeuroVec(\"{path}\")}."
    ))
  }
  fm
}

#' Decode mapped values: double storage, source scaling applied once.
#' @keywords internal
#' @noRd
.mapped_decode <- function(x, vals, volumes) {
  vals <- .mmap_as_double(vals)
  if (all(x@slope == 1) && all(x@intercept == 0)) return(vals)
  if (length(x@slope) == 1L && length(x@intercept) == 1L) {
    return(vals * x@slope + x@intercept)
  }
  vals * x@slope[volumes] + x@intercept[volumes]
}

#' Linear Access to Memory-Mapped Data
#'
#' @description
#' Returns decoded values from memory-mapped data, applying the source
#' slope and intercept exactly once.
#'
#' @param x A MappedNeuroVec object
#' @param i Numeric vector of indices
#'
#'
#' @rdname linear_access-methods
setMethod(f = "linear_access",
          signature = signature(x = "MappedNeuroVec", i = "numeric"),
          def = function(x, i) {
            fm <- .mapped_filemap(x)
            n <- prod(dim(x))
            # Checked with a range and one pass, not a stack of full-length
            # temporaries: for a whole-image request those cost more memory
            # than the gather itself.
            if (!is.numeric(i) || anyNA(i)) {
              cli::cli_abort("{.arg i} must contain finite whole-number indices.")
            }
            if (length(i) == 0L) return(numeric(0))
            r <- range(i)
            if (!all(is.finite(r)) || (is.double(i) && any(i != trunc(i)))) {
              cli::cli_abort("{.arg i} must contain finite whole-number indices.")
            }
            if (r[1] < 1 || r[2] > n) {
              cli::cli_abort("Index out of bounds: indices must be in [1, {n}].")
            }

            vals <- if (x@offset == 0L) fm[i] else fm[i + x@offset]
            volumes <- if (length(x@slope) > 1L || length(x@intercept) > 1L) {
              (i - 1) %/% prod(dim(x)[1:3]) + 1
            }
            .mapped_decode(x, vals, volumes)
          })


#' @export
#' @rdname show-methods
setMethod("show", "MappedNeuroVec", function(object) {
  d <- dim(object)
  show_header("MappedNeuroVec", format_mem(object))
  show_rule("Spatial")
  show_field("Dimensions", paste(d[1:3], collapse = " x "))
  show_field("Time Points", d[4])
  show_field("Spacing", paste(spacing(object)[1:3], collapse = " x "))
  show_field("Origin", paste(round(origin(object)[1:3], 2), collapse = ", "))
  show_rule("Mapping")
  show_field("Offset", object@offset)
  if (nchar(object@label) > 0) show_field("Label", object@label)
  if (length(volume_labels(object)) > 0L) {
    show_field("Volume Labels", sum(nzchar(volume_labels(object))), paste0("/", d[4], " named"))
  }
})

#' @export
#' @rdname as.matrix-methods
setMethod("as.matrix", "MappedNeuroVec",
  function(x) {
    # One volume at a time: the temporaries are one volume long, not the
    # length of the image.
    fm <- .mapped_filemap(x)
    dm <- dim(x)
    nels <- prod(dm[1:3])
    nt <- dm[4]
    out <- matrix(0, nels, nt)
    for (t in seq_len(nt)) {
      idx <- (t - 1) * nels + x@offset + seq_len(nels)
      out[, t] <- .mapped_decode(x, fm[idx], t)
    }
    out
  }
)

#' @rdname mask-methods
#' @export
setMethod("mask", "MappedNeuroVec",
          function(x) {
            # a mapped vector covers the whole grid and has no mask slot
            LogicalNeuroVol(array(TRUE, dim(x)[1:3]), drop_dim(space(x)))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "MappedNeuroVec", mask = "ANY"),
          function(x, mask) {
            dense <- DenseNeuroVec(as.matrix(x),
                                   space(x),
                                   label = x@label,
                                   volume_labels = volume_labels(x))
            apply_mask(dense, mask)
          })

#' @rdname clip_level-methods
#' @export
setMethod("clip_level", signature(x = "MappedNeuroVec"),
          function(x, mfrac = 0.5, gradual = FALSE, representative = "median") {
            dense <- DenseNeuroVec(as.matrix(x),
                                   space(x),
                                   label = x@label,
                                   volume_labels = volume_labels(x))
            clip_level(dense, mfrac = mfrac, gradual = gradual, representative = representative)
          })

#' @rdname automask-methods
#' @export
setMethod("automask", signature(x = "MappedNeuroVec"),
          function(x,
                   mfrac = 0.5,
                   gradual = TRUE,
                   representative = "mean_abs",
                   peels = 1L,
                   peel_threshold = 17L,
                   connect = c("26-connect", "18-connect", "6-connect")) {
            dense <- DenseNeuroVec(as.matrix(x),
                                   space(x),
                                   label = x@label,
                                   volume_labels = volume_labels(x))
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


#' Convert to memory-mapped NeuroVec
#'
#' @description
#' Methods for the \code{\link{as_mmap}} generic, which convert various
#' neuroimaging vector types to a \code{\linkS4class{MappedNeuroVec}} backed
#' by an on-disk NIfTI file.
#'
#' @param x A neuroimaging vector (\code{NeuroVec}, \code{MappedNeuroVec},
#'   or \code{FileBackedNeuroVec}).
#' @param file Optional output file name. If \code{NULL}, a temporary file
#'   with extension \code{.nii} is created.
#' @param ... Additional arguments passed to methods (e.g. \code{data_type},
#'   \code{overwrite}).
#'
#' @return A \code{\linkS4class{MappedNeuroVec}} (or \code{x} itself if it is
#'   already memory-mapped).
#'
#' @name as_mmap-methods
#' @aliases as_mmap,MappedNeuroVec-method
#'          as_mmap,FileBackedNeuroVec-method
#'          as_mmap,NeuroVec-method
#'          as_mmap,SparseNeuroVec-method
#' @export
#' @rdname as_mmap
setMethod("as_mmap", signature(x = "MappedNeuroVec"),
          function(x, file = NULL, ...) {
            x
          })

#' @export
#' @rdname as_mmap
setMethod("as_mmap", signature(x = "FileBackedNeuroVec"),
          function(x, file = NULL, ...) {
            .require_mmap()
            fn <- x@meta@data_file
            if (endsWith(fn, ".gz")) {
              stop("as_mmap: cannot memory-map gzipped file; re-save as uncompressed NIfTI with write_vec().")
            }
            MappedNeuroVec(fn)
          })
