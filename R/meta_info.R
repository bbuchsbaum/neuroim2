#' @include all_class.R
NULL
#' @include all_generic.R
NULL

#' Create a Data Reader for Neuroimaging Data
#'
#' @title Create a Data Reader
#' @description Creates a data reader for accessing neuroimaging data from various file formats.
#'   The reader provides a unified interface for reading data regardless of the underlying format.
#'
#' @param x An object containing metadata required to create the reader (e.g., file path, format info)
#' @param offset Numeric. Byte offset where data reading should begin. Default is 0.
#'
#' @return A BinaryReader object configured for the specific data format
#'
#' @details
#' The data_reader function is a generic that creates appropriate readers for different
#' neuroimaging formats. It handles:
#' \itemize{
#'   \item File format detection and validation
#'   \item Endianness configuration
#'   \item Data type conversion
#'   \item Compression handling (e.g., gzip)
#'   \item Proper byte alignment
#' }
#'
#' @examples
#'
#' # Create reader for NIFTI file
#' meta <- read_header(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#' reader <- data_reader(meta, offset = 0)
#'
#' # Read first 100 voxels
#' data <- read_elements(reader, 100)
#' close(reader)
#'
#'
#' @seealso
#' \code{\link{read_header}} for reading headers,
#' \code{\linkS4class{BinaryReader}} for reading binary data
#'
#' @importFrom methods new setGeneric
#'
#' @export
setGeneric("data_reader", function(x, offset) standardGeneric("data_reader"))

#' Get Dimensions of FileMetaInfo Object
#'
#' @param x A FileMetaInfo object
#' @rdname dim-methods
#' @export
setMethod("dim", "FileMetaInfo", function(x) x@dims)


#' @param offset the offset to read from the file
#' @rdname data_reader-methods
setMethod("data_reader", "NIFTIMetaInfo",
  function(x, offset = 0) {
    if (!is.numeric(offset) || length(offset) != 1) {
      cli::cli_abort("{.arg offset} must be a single numeric value.")
    }

    total_offset <- x@data_offset + offset

    cleanup <- FALSE
    con <- NULL
    if (x@descriptor@data_encoding == "gzip") {
      con <- tryCatch({
        gzfile(x@data_file, "rb")
      }, error = function(e) {
        stop("Failed to open gzipped file: ", x@data_file, "\n", e$message)
      })
      cleanup <- TRUE
      on.exit(if (cleanup) close(con), add = TRUE)
    } else {
      con <- x@data_file
    }

    reader <- BinaryReader(con,
                           total_offset,
                           .getRStorage(x@data_type),
                           x@bytes_per_element,
                           x@endian,
                           .isSigned(x@data_type))
    cleanup <- FALSE
    reader
  })

#' Create Data Reader for AFNI Format
#'
#' @param x AFNIMetaInfo object
#' @param offset Numeric byte offset
#' @return BinaryReader object
#' @rdname data_reader-methods
setMethod("data_reader", "AFNIMetaInfo",
  function(x, offset = 0) {
    if (!is.numeric(offset) || length(offset) != 1) {
      cli::cli_abort("{.arg offset} must be a single numeric value.")
    }

    total_offset <- x@data_offset + offset

    cleanup <- FALSE
    con <- NULL
    if (x@descriptor@data_encoding == "gzip") {
      con <- tryCatch({
        gzfile(x@data_file, "rb")
      }, error = function(e) {
        stop("Failed to open gzipped file: ", x@data_file, "\n", e$message)
      })
      cleanup <- TRUE
      on.exit(if (cleanup) close(con), add = TRUE)
    } else {
      con <- x@data_file
    }

    reader <- BinaryReader(con,
                           total_offset,
                           .getRStorage(x@data_type),
                           x@bytes_per_element,
                           x@endian,
                           .isSigned(x@data_type))
    cleanup <- FALSE
    reader
  })

#' Get transformation matrix
#' @name trans
#' @rdname trans-methods
#' @aliases trans,MetaInfo-method trans,NIFTIMetaInfo-method
#'   trans,AFNIMetaInfo-method
#' @export
setMethod("trans", "MetaInfo",
  function(x) {
    D <- min(length(x@dims), 3)
    trans <- diag(c(x@spacing, 1))
    trans[1:D, D + 1] <- x@origin
    trans
  })

#' Get NIFTI Transformation Matrix
#'
#' Prefers the sform (direct affine) over the qform (quaternion-derived)
#' when \code{sform_code > 0}, matching the convention used by FSL,
#' FreeSurfer, and ANTs. Falls back to qform otherwise.
#'
#' @param x NIFTIMetaInfo object
#' @return 4x4 transformation matrix
#' @keywords internal
#' @noRd
setMethod("trans", "NIFTIMetaInfo",
  function(x) {
    hdr <- x@header
    if (!is.null(hdr$sform_code) && hdr$sform_code > 0 &&
        is.matrix(hdr$sform) && nrow(hdr$sform) == 4 && ncol(hdr$sform) == 4) {
      hdr$sform
    } else {
      hdr$qform
    }
  })

#' Get AFNI Transformation Matrix
#'
#' AFNI stores geometry in DICOM (RAI) coordinates; see \code{.afni_affine}.
#'
#' @param x AFNIMetaInfo object
#' @return 4x4 transformation matrix (RAS)
#' @keywords internal
#' @noRd
setMethod("trans", "AFNIMetaInfo",
  function(x) {
    .afni_affine(x@header)
  })

#' RAS voxel-to-world affine of an AFNI header
#'
#' AFNI records geometry in DICOM coordinates (+x = Left, +y = Posterior,
#' +z = Superior). Negating x and y gives the RAS affine used everywhere
#' else in the package (and by nibabel's AFNI reader). Uses
#' \code{IJK_TO_DICOM_REAL} (which carries obliquity) when present, else
#' \code{IJK_TO_DICOM}, else \code{ORIENT_SPECIFIC}, \code{DELTA} and
#' \code{ORIGIN}.
#'
#' @param afni_header Parsed AFNI header list (see \code{read_afni_header}).
#' @return 4x4 numeric matrix.
#' @keywords internal
#' @noRd
.afni_affine <- function(afni_header) {
  ras_from_dicom <- diag(c(-1, -1, 1))
  usable <- function(m) {
    !is.null(m) && length(m) >= 12 && all(is.finite(m[1:12])) &&
      qr(matrix(m[1:12], 3, 4, byrow = TRUE)[, 1:3])$rank == 3
  }
  tdicom <- NULL
  for (nm in c("IJK_TO_DICOM_REAL", "IJK_TO_DICOM")) {
    m <- afni_header[[nm]]$content
    if (usable(m)) {
      tdicom <- matrix(m[1:12], 3, 4, byrow = TRUE)
      break
    }
  }
  if (is.null(tdicom)) {
    orient <- afni_header$ORIENT_SPECIFIC$content
    delta <- afni_header$DELTA$content
    origin <- afni_header$ORIGIN$content
    if (is.null(orient) || is.null(delta) || is.null(origin)) {
      stop("AFNI header has neither IJK_TO_DICOM(_REAL) nor ",
           "ORIENT_SPECIFIC/DELTA/ORIGIN")
    }
    # Codes 0/1: x (R2L/L2R), 2/3: y (P2A/A2P), 4/5: z (I2S/S2I); DELTA and
    # ORIGIN are already signed in DICOM coordinates.
    tdicom <- matrix(0, 3, 4)
    for (i in 1:3) {
      ax <- orient[i] %/% 2 + 1
      tdicom[ax, i] <- delta[i]
      tdicom[ax, 4] <- origin[i]
    }
  }
  rbind(ras_from_dicom %*% tdicom, c(0, 0, 0, 1))
}

#' Extract NIFTI Dimensions
#'
#' @param nifti_header NIFTI header list
#' @return Vector of image dimensions
#' @keywords internal
#' @noRd
niftiDim <- function(nifti_header) {
  dimarray <- nifti_header$dimensions
  if (!is.numeric(dimarray)) {
    cli::cli_abort("Invalid dimension array in NIFTI header: must be numeric.")
  }
  # dim[0] is the axis count. Deriving it instead -- by stopping at the first
  # entry equal to 1 -- discarded a trailing singleton and, worse, truncated a
  # legitimate single-slice image such as 64 x 64 x 1.
  nd <- as.integer(dimarray[1])
  if (!is.finite(nd) || nd < 1L || nd > 7L || length(dimarray) < nd + 1L) {
    cli::cli_abort("Invalid dimension specification in NIFTI header.")
  }
  dimarray[2:(nd + 1L)]
}

#' Fold a 5-D image whose 4th axis is degenerate down to 4-D
#'
#' Files written as \code{x y z 1 t} carry their series on the fifth axis. That
#' is a 4-D time series in every respect that matters to \code{read_vec}, so
#' collapse it there -- but only there. It used to be done inside
#' \code{read_nifti_header}, which meant \code{read_header} and
#' \code{read_hyper_vec} could not see the shape the file actually declares.
#'
#' @param meta a \linkS4class{FileMetaInfo}
#' @return the same object, with \code{dims} reduced when the fold applies
#' @keywords internal
#' @noRd
.collapse_degenerate_4th_axis <- function(meta) {
  d <- meta@dims
  if (length(d) == 5L && d[4] == 1L) {
    meta@dims <- c(d[1:3], d[5])
    hdr <- meta@header
    if (is.list(hdr) && length(hdr$dimensions) >= 6L) {
      hdr$dimensions <- c(4, d[1:3], d[5], 1, 1, 1)
      hdr$num_dimensions <- 4L
      if (length(hdr$pixdim) == 8L) {
        # pixdim follows dim, so the time step moves with the axis
        hdr$pixdim <- c(hdr$pixdim[1:4], hdr$pixdim[6], 1, 1, 1)
      }
      meta@header <- hdr
    }
  }
  meta
}

#' Create MetaInfo Object
#'
#' @title Create Neuroimaging Metadata Object
#' @description Creates a MetaInfo object containing essential metadata for neuroimaging data,
#'   including dimensions, spacing, orientation, and data type information.
#'
#' @param Dim Integer vector. Image dimensions (e.g., c(64, 64, 32) for 3D).
#' @param spacing Numeric vector. Voxel dimensions in mm.
#' @param origin Numeric vector. Coordinate origin. Default is zero vector.
#' @param data_type Character. Data type (e.g., "FLOAT", "SHORT"). Default is "FLOAT".
#' @param label Character. Image label(s). Default is "".
#' @param spatial_axes Object. Spatial orientation. Default is OrientationList3D$AXIAL_LPI.
#' @param additional_axes Object. Non-spatial axes. Default is NullAxis.
#'
#' @return A MetaInfo object
#'
#' @details
#' The MetaInfo object is fundamental for:
#' \itemize{
#'   \item Spatial interpretation of image data
#'   \item Data type handling and conversion
#'   \item Memory allocation and mapping
#'   \item File I/O operations
#' }
#'
#' Input validation ensures:
#' \itemize{
#'   \item Dimensions are positive integers
#'   \item Spacing values are positive
#'   \item Origin coordinates are finite
#'   \item Data type is supported
#' }
#'
#' @examples
#' # Create metadata for 3D structural MRI
#' meta <- MetaInfo(
#'   Dim = c(256, 256, 180),
#'   spacing = c(1, 1, 1),
#'   data_type = "FLOAT",
#'   label = "T1w"
#' )
#'
#' # Get image dimensions
#' dim(meta)
#'
#' # Get transformation matrix
#' trans(meta)
#'
#' @seealso
#' \code{\linkS4class{NIFTIMetaInfo}}, \code{\linkS4class{AFNIMetaInfo}}
#'
#' @importFrom methods new
#'
#' @export
MetaInfo <- function(Dim, spacing, origin = rep(0, length(spacing)),
                    data_type = "FLOAT", label = "",
                    spatial_axes = OrientationList3D$AXIAL_LPI,
                    additional_axes = NullAxis) {

  if (!is.numeric(Dim) || !all(Dim > 0) || !all(Dim == floor(Dim))) {
    cli::cli_abort("{.arg Dim} must be a vector of positive integers.")
  }

  if (!is.numeric(spacing) || !all(spacing > 0)) {
    cli::cli_abort("{.arg spacing} must be a vector of positive numbers.")
  }

  if (!is.numeric(origin) || !all(is.finite(origin))) {
    cli::cli_abort("{.arg origin} must be a vector of finite numbers.")
  }

  # Validate data type
  valid_types <- c("BYTE", "SHORT", "INT", "FLOAT", "DOUBLE")
  if (!data_type %in% valid_types) {
    cli::cli_abort("{.arg data_type} must be one of {.val {valid_types}}, not {.val {data_type}}.")
  }

  # Create object
  new("MetaInfo",
      dims = as.integer(Dim),
      spacing = as.numeric(spacing),
      origin = as.numeric(origin),
      data_type = data_type,
      label = as.character(label),
      spatial_axes = spatial_axes,
      additional_axes = additional_axes)
}

#' Create NIFTIMetaInfo Object
#'
#' @title Create NIFTI Format Metadata Object
#' @description Creates a NIFTIMetaInfo object containing format-specific metadata
#'   for NIFTI format neuroimaging files.
#'
#' @param descriptor NIFTIFormat object specifying file format details
#' @param nifti_header List containing NIFTI header information
#'
#' @return A NIFTIMetaInfo object
#'
#' @details
#' The NIFTIMetaInfo object extends MetaInfo with NIFTI-specific features:
#' \itemize{
#'   \item NIFTI header fields (qform, sform matrices)
#'   \item Data scaling (slope, intercept)
#'   \item File organization (separate vs. single file)
#'   \item Orientation information
#' }
#'
#' Validation ensures:
#' \itemize{
#'   \item Valid NIFTI format
#'   \item Consistent dimensions
#'   \item Valid transformation matrices
#'   \item Proper data scaling
#' }
#'
#' @examples
#'
#' # Read NIFTI header
#' header <- read_header(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Create format descriptor
#' fmt <- new("NIFTIFormat",
#'            file_format = "NIFTI",
#'            header_encoding = "raw",
#'            header_extension = "nii",
#'            data_encoding = "raw",
#'            data_extension = "nii")
#'
#' # Create metadata
#' meta <- NIFTIMetaInfo(fmt, header@header)
#'
#' # Check dimensions
#' dim(meta)
#'
#'
#' @seealso
#' \code{\link{MetaInfo}}
#'
#' @export
NIFTIMetaInfo <- function(descriptor, nifti_header) {
  # Validate inputs
  if (!inherits(descriptor, "NIFTIFormat")) {
    stop("'descriptor' must be a NIFTIFormat object")
  }
  if (!is.list(nifti_header)) {
    stop("'nifti_header' must be a list")
  }
  if (is.null(nifti_header$file_type) || tolower(nifti_header$file_type) != "nifti") {
    stop("Invalid NIFTI header: missing or incorrect file_type")
  }

  # Validate dimensions
  dims <- try(niftiDim(nifti_header), silent = TRUE)
  if (inherits(dims, "try-error")) {
    stop("Invalid dimensions in NIFTI header")
  }

  # Validate transformation — need at least one valid transform
  use_sform <- !is.null(nifti_header$sform_code) &&
    nifti_header$sform_code > 0 &&
    is.matrix(nifti_header$sform) &&
    nrow(nifti_header$sform) == 4 && ncol(nifti_header$sform) == 4

  if (!use_sform) {
    if (!is.matrix(nifti_header$qform) || nrow(nifti_header$qform) != 4 ||
        ncol(nifti_header$qform) != 4) {
      stop("Invalid qform matrix in NIFTI header")
    }
  }

  # Prefer sform (direct affine) over qform (quaternion-derived) when available,

  # matching the convention used by FSL, FreeSurfer, and ANTs.
  if (use_sform) {
    ref_xform <- nifti_header$sform
    ref_origin <- nifti_header$sform[1:3, 4]
    ref_spacing <- sqrt(colSums(nifti_header$sform[1:3, 1:3, drop = FALSE]^2))
  } else {
    ref_xform <- nifti_header$qform
    ref_origin <- nifti_header$qoffset
    ref_spacing <- nifti_header$pixdim[2:4]
  }

  # Create object with validation
  tryCatch({
    new("NIFTIMetaInfo",
        header_file = header_file(descriptor, nifti_header$file_name),
        data_file = data_file(descriptor, nifti_header$file_name),
        descriptor = descriptor,
        endian = nifti_header$endian,
        data_offset = nifti_header$vox_offset,
        data_type = nifti_header$data_storage,
        bytes_per_element = as.integer(.getDataSize(nifti_header$data_storage)),
        dims = dims,
        spatial_axes = .nearestAnatomy(ref_xform),
        additional_axes = NullAxis,
        spacing = ref_spacing,
        origin = ref_origin,
        label = strip_extension(descriptor, basename(nifti_header$file_name)),
        intercept = nifti_header$scl_intercept,
        slope = nifti_header$scl_slope,
        header = nifti_header)
  }, error = function(e) {
    stop("Failed to create NIFTIMetaInfo: ", e$message)
  })
}

#' Create AFNIMetaInfo Object
#'
#' @title Create AFNI Format Metadata Object
#' @description Creates an AFNIMetaInfo object containing format-specific metadata
#'   for AFNI format neuroimaging files.
#'
#' @param descriptor AFNIFormat object specifying file format details
#' @param afni_header List containing AFNI header information
#'
#' @return An AFNIMetaInfo object
#'
#' @details
#' The AFNIMetaInfo object extends MetaInfo with AFNI-specific features:
#' \itemize{
#'   \item AFNI brick structure
#'   \item Sub-brick labels and scaling
#'   \item Space transformation
#'   \item Statistical parameters
#' }
#'
#' The function handles:
#' \itemize{
#'   \item Dimension extraction and validation
#'   \item Label generation for sub-bricks
#'   \item Transformation from AFNI to NIFTI space
#'   \item Data type and scaling setup
#' }
#'
#'
#' @keywords internal
AFNIMetaInfo <- function(descriptor, afni_header) {
  # Validate inputs
  if (!inherits(descriptor, "AFNIFormat")) {
    stop("'descriptor' must be an AFNIFormat object")
  }
  if (!is.list(afni_header)) {
    stop("'afni_header' must be a list")
  }

  # Extract and validate dimensions
  if (is.null(afni_header$DATASET_DIMENSIONS) ||
      is.null(afni_header$DATASET_DIMENSIONS$content)) {
    stop("Missing DATASET_DIMENSIONS in AFNI header")
  }

  .Dim <- afni_header$DATASET_DIMENSIONS$content[
    afni_header$DATASET_DIMENSIONS$content > 0
  ]

  if (length(.Dim) < 3) {
    stop("AFNI dataset must have at least 3 dimensions")
  }

  # Add time dimension if present
  if (!is.null(afni_header$DATASET_RANK$content) &&
      afni_header$DATASET_RANK$content[2] > 1) {
    .Dim <- c(.Dim, afni_header$DATASET_RANK$content[2])
  }

  # Generate or extract labels
  labs <- if (is.null(afni_header$BRICK_LABS$content)) {
    paste0("#", seq(0, afni_header$DATASET_RANK$content[2] - 1))
  } else {
    afni_header$BRICK_LABS$content
  }

  # Voxel-to-world transform in RAS (AFNI stores DICOM/RAI coordinates)
  Tras <- .afni_affine(afni_header)

  # Determine data type and size
  # AFNI's MRI_TYPE enum. MRI_byte is *unsigned*; mapping it to the signed
  # 8-bit type turned every value above 127 negative.
  data_type <- switch(as.character(afni_header$BRICK_TYPES$content[1]),
                     "0" = "UBYTE",
                     "1" = "SHORT",
                     "2" = "INT",
                     "3" = "FLOAT",
                     "4" = "DOUBLE",
                     stop("Unsupported BRICK_TYPE in AFNI header"))

  bytes_per_element <- .getDataSize(data_type)

  # Create object with validation
  tryCatch({
    new("AFNIMetaInfo",
        header_file = header_file(descriptor, afni_header$file_name),
        data_file = data_file(descriptor, afni_header$file_name),
        descriptor = descriptor,
        endian = ifelse(afni_header[["BYTEORDER_STRING"]]$content == "MSB_FIRST",
                       "big", "little"),
        data_offset = 0L,
        data_type = data_type,
        bytes_per_element = as.integer(bytes_per_element),
        dims = .Dim,
        spatial_axes = .nearestAnatomy(Tras),
        additional_axes = NullAxis,
        spacing = sqrt(colSums(Tras[1:3, 1:3]^2)),
        origin = Tras[1:3, 4],
        label = labs,
        intercept = 0,
        slope = ifelse(afni_header$BRICK_FLOAT_FACS$content == 0,
                      1,
                      afni_header$BRICK_FLOAT_FACS$content),
        header = afni_header)
  }, error = function(e) {
    stop("Failed to create AFNIMetaInfo: ", e$message)
  })
}

#' read header information of an image file
#'
#'
#' @param file_name the name of the file to read
#' @return an instance of class \code{\linkS4class{FileMetaInfo}}
#' @examples
#' hdr <- read_header(system.file("extdata", "global_mask_v4.nii", package = "neuroim2"))
#' dim(hdr)                  # image dimensions
#' hdr@header$pixdim[5]      # TR in seconds
#' @export read_header
read_header <- function(file_name) {
  desc <- find_descriptor(file_name)
  if (is.null(desc)) {
    stop(paste("could not find reader for file: ", file_name))
  }

  read_meta_info(desc, file_name)
}

.read_volume_header <- function(file_name) {
  meta <- read_header(file_name)
  if (is(meta, "NIFTIMetaInfo") && .is_cifti_header(meta@header)) {
    cli::cli_abort("This file has CIFTI axes. Use read_cifti() and cifti_values() to read its measurements.")
  }
  meta
}

# Coerce MetaInfo to NIFTIMetaInfo.
setAs(from="MetaInfo", to="NIFTIMetaInfo", def=function(from) {
  if (inherits(from, "NIFTIMetaInfo")) {
    from
  } else {
    hdr <- as_nifti_header(from)
    desc <- find_descriptor(hdr$file_name)
    NIFTIMetaInfo(desc, hdr)
  }

})


#' @export
#' @rdname show-methods
setMethod(f="show", signature=signature("FileMetaInfo"),
  def=function(object) {
    cat("an instance of class",  class(object), "\n\n")
    cat("header_file:", "\t", object@header_file, "\n")
    cat("data_file:", "\t", object@data_file, "\n")
    cat("endian:", "\t", object@endian, "\n")
    cat("data_offset:", "\t", object@data_offset, "\n")
    cat("data_type:", "\t", object@data_type, "\n")
    cat("dimensions:", "\t", object@dims, "\n")
    cat("voxel size:", "\t", object@spacing, "\n")
    cat("origin:", "\t", object@origin, "\n")
    cat("label(s):", "\t", object@label, "\n")
    cat("intercept:", "\t", object@intercept, "\n")
    cat("slope:", "\t\t", object@slope, "\n\n")

    cat("additional format-specific info may be contained in @header slot", "\n")
  })

#' @rdname MetaInfo-methods
#' @aliases trans,MetaInfo-method
#'          trans,NIFTIMetaInfo-method
#'          data_reader,AFNIMetaInfo-method
#'          data_reader,NIFTIMetaInfo-method
#' @export
