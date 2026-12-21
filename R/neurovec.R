#' @include all_class.R
NULL
#' @include all_generic.R
NULL

#' @keywords internal
#' @noRd
.normalize_volume_labels <- function(volume_labels, n) {
  if (is.null(volume_labels) || length(volume_labels) == 0L) {
    return(character())
  }

  if (!is.character(volume_labels)) {
    cli::cli_abort("{.arg volume_labels} must be a character vector.")
  }

  if (length(volume_labels) != n) {
    cli::cli_abort(
      "{.arg volume_labels} must have length 0 or match the number of volumes ({n})."
    )
  }

  as.character(volume_labels)
}

#' Check linear voxel indices against the spatial grid of a 4-D object
#'
#' A voxel index outside \code{1..prod(dim(x)[1:3])}, or \code{NA}, is an
#' error: it does not name a voxel, and decoding it anyway returns the series
#' of a different one.
#' @keywords internal
#' @noRd
.check_voxel_index <- function(i, x) {
  if (length(i) == 0L) {
    return(invisible(i))
  }
  nvox <- prod(dim(x)[1:3])
  if (anyNA(i)) {
    cli::cli_abort("{.arg i} must hold voxel indices between 1 and {nvox}, not {.val {NA}}.")
  }
  rng <- range(i)
  if (rng[1L] < 1 || rng[2L] > nvox) {
    bad <- i[i < 1 | i > nvox]
    cli::cli_abort(c(
      "{.arg i} must hold voxel indices between 1 and {nvox}.",
      "x" = "Out of range: {.val {utils::head(bad, 5)}}{if (length(bad) > 5) ', ...' else ''}."
    ))
  }
  invisible(i)
}

#' Check volume indices for sub_vector()
#'
#' One or more indices in \code{1..nt}. Zero and negative indices are
#' refused rather than given base R's meaning: the result's fourth dimension
#' is \code{length(i)}, which an exclusion index would not match.
#' @keywords internal
#' @noRd
.check_volume_index <- function(i, nt) {
  if (length(i) == 0L || anyNA(i) || any(i < 1) || any(i >= nt + 1)) {
    cli::cli_abort("{.arg i} must be one or more volume indices in [1, {nt}].")
  }
  invisible(i)
}

#' @keywords internal
#' @noRd
.subset_volume_labels <- function(volume_labels, i) {
  if (length(volume_labels) == 0L) {
    character()
  } else {
    volume_labels[i]
  }
}

#' @keywords internal
#' @noRd
.combine_volume_labels <- function(vecs) {
  label_list <- lapply(vecs, volume_labels)
  if (!any(vapply(label_list, length, integer(1)) > 0L)) {
    return(character())
  }

  unlist(Map(function(vec, labs) {
    if (length(labs) == 0L) {
      rep("", dim(vec)[4])
    } else {
      labs
    }
  }, vecs, label_list), use.names = FALSE)
}

#' @keywords internal
#' @noRd
.infer_volume_labels_from_vols <- function(vols) {
  labs <- vapply(vols, function(x) {
    if ("label" %in% methods::slotNames(x)) x@label else ""
  }, character(1))

  if (any(nzchar(labs))) labs else character()
}

#' @keywords internal
#' @noRd
.resolve_volume_label_index <- function(x, label) {
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    cli::cli_abort("{.arg label} must be a single, non-missing character string.")
  }

  labs <- volume_labels(x)
  if (length(labs) == 0L) {
    cli::cli_abort("{.cls NeuroVec} object has no per-volume labels.")
  }

  matches <- which(!is.na(labs) & nzchar(labs) & labs == label)
  if (length(matches) == 0L) {
    cli::cli_abort("Unknown volume label {.val {label}}.")
  }
  if (length(matches) > 1L) {
    cli::cli_abort("Volume label {.val {label}} is not unique.")
  }

  matches[[1]]
}

#' @export
#' @rdname volume_labels-methods
#' @param x A \code{NeuroVec} or compatible object.
#' @return A character vector of per-volume labels, or \code{character(0)} if none are set.
setMethod("volume_labels", "NeuroVec", function(x) x@volume_labels)



#' NeuroVec: Neuroimaging Data Vector Class
#'
#' @description
#' The \code{NeuroVec} class represents a vectorized form of neuroimaging data, supporting both in-memory
#' and file-backed data modes. It provides efficient data storage and access methods and integrates with
#' the spatial reference system provided by \code{\linkS4class{NeuroSpace}}.
#'
#' @param data The image data. This can be:
#'   \itemize{
#'     \item A matrix (voxels x time points)
#'     \item A 4D array
#'     \item A list of \code{\linkS4class{NeuroVol}} objects
#'   }
#'   If a list of NeuroVol objects is provided, the geometric space (\code{NeuroSpace})
#'   will be inferred from the constituent volumes, which must all be identical.
#' @param space An optional \code{\linkS4class{NeuroSpace}} object defining the spatial
#'   properties of the image. Not required if \code{data} is a list of NeuroVol objects.
#' @param mask An optional logical array specifying which voxels to include. If provided,
#'   a SparseNeuroVec object will be created.
#' @param label A character string providing a label for the NeuroVec object. Default is an empty string.
#' @param volume_labels Optional character vector of length \code{dim(x)[4]} giving
#'   per-volume labels.
#'
#' @return A concrete instance of the \code{\linkS4class{NeuroVec}} class:
#'   \itemize{
#'     \item If \code{mask} is provided: a \code{\linkS4class{SparseNeuroVec}} object
#'     \item Otherwise: a \code{\linkS4class{DenseNeuroVec}} object
#'   }
#'
#' @details
#' The function performs several operations:
#' \itemize{
#'   \item If \code{data} is a list of NeuroVol objects, it combines them into a single 4D array.
#'   \item It checks that the dimensions of \code{data} match the provided \code{space}.
#'   \item Depending on whether a \code{mask} is provided, it creates either a DenseNeuroVec
#'     or a SparseNeuroVec object.
#' }
#'
#' @examples
#' # Load an example 4D brain image
#' example_file <- system.file("extdata", "global_mask_v4.nii", package = "neuroim2")
#' example_4d_image <- read_vec(example_file)
#'
#' # Create a DenseNeuroVec object
#' dense_vec <- NeuroVec(data = example_4d_image@.Data,
#'                       space = space(example_4d_image))
#' print(dense_vec)
#'
#' # Create a SparseNeuroVec object with a mask
#' mask <- array(runif(prod(dim(example_4d_image)[1:3])) > 0.5,
#'               dim = dim(example_4d_image)[1:3])
#' sparse_vec <- NeuroVec(data = example_4d_image@.Data,
#'                        space = space(example_4d_image),
#'                        mask = mask)
#' print(sparse_vec)
#'
#' @seealso \code{\linkS4class{NeuroSpace}} for spatial information,
#' \code{\link{sub_vector}} for subsetting routines, and
#' \code{\link{index_to_coord}} for coordinate conversion.
#' \code{\link{DenseNeuroVec-class}}, \code{\link{SparseNeuroVec-class}} for the
#' specific NeuroVec types.
#' \code{\link{NeuroVol-class}} for 3D volumetric data.
#'
#' @export
#' @importFrom methods new
#' @rdname NeuroVec-class
NeuroVec <- function(data, space = NULL, mask = NULL, label = "", volume_labels = character()) {
  if (is.list(data)) {
    if (length(volume_labels) == 0L) {
      volume_labels <- .infer_volume_labels_from_vols(data)
    }
    space <- space(data[[1]])
    space <- add_dim(space, length(data))
    data <- do.call(cbind, lapply(data, function(x) as.vector(x)))
  }


	if (is.null(mask)) {
	  if (prod(dim(space)) != length(data)) {
	    stop("dimensions of data argument do not match dimensions of space argument")
	  }
		DenseNeuroVec(data, space, label = label, volume_labels = volume_labels)
	} else {
	  SparseNeuroVec(data, space, mask, label = label, volume_labels = volume_labels)
	}

}

#' Create NeuroVec from list of NeuroVol objects
#'
#' @description
#' Factory function to create a NeuroVec object from a list of NeuroVol objects.
#' This is a convenience wrapper around the NeuroVec constructor that combines
#' multiple 3D volumes into a single 4D NeuroVec.
#'
#' @param vols A list of \code{\linkS4class{NeuroVol}} objects. All volumes must have
#'   identical spatial dimensions.
#' @param mask An optional logical array or \code{\linkS4class{LogicalNeuroVol}} object
#'   defining the subset of voxels to include. If provided, a SparseNeuroVec will be created.
#'
#' @return A \code{\linkS4class{NeuroVec}} object (either DenseNeuroVec or SparseNeuroVec
#'   depending on whether a mask is provided).
#'
#' @examples
#' # Create a simple NeuroVec from list of volumes
#' spc <- NeuroSpace(c(10, 10, 10))
#' vol1 <- NeuroVol(rnorm(10*10*10), spc)
#' vol2 <- NeuroVol(rnorm(10*10*10), spc)
#' vec <- vec_from_vols(list(vol1, vol2))
#' print(dim(vec))  # Should be c(10, 10, 10, 2)
#'
#' @export
#' @seealso \code{\link{NeuroVec}}, \code{\link{NeuroVol}}
vec_from_vols <- function(vols, mask = NULL) {
  if (!is.list(vols)) {
    stop("Input must be a list of NeuroVol objects")
  }
  
  if (length(vols) == 0) {
    stop("List of volumes cannot be empty")
  }
  
  # Check that all elements are NeuroVol objects
  if (!all(sapply(vols, function(x) inherits(x, "NeuroVol")))) {
    stop("All elements in the list must be NeuroVol objects")
  }
  
  # Check that all volumes have the same dimensions
  dims <- lapply(vols, dim)
  if (!all(sapply(dims, function(d) identical(d, dims[[1]])))) {
    stop("All volumes must have the same dimensions")
  }
  
  # Call the NeuroVec constructor with the list
  NeuroVec(vols, mask = mask)
}



#' DenseNeuroVec
#'
#' @description
#' This function constructs a DenseNeuroVec object, which represents a dense
#' four-dimensional brain image. It handles various input data formats and
#' ensures proper dimensionality.
#'
#' @param data The image data. This can be:
#'   \itemize{
#'     \item A 4-dimensional array
#'     \item A 2-dimensional matrix (either nvoxels x ntime-points or
#'           ntime-points x nvoxels)
#'     \item A vector (which will be reshaped to match the space dimensions)
#'   }
#' @param space A \code{\linkS4class{NeuroSpace}} object defining the spatial properties of the image.
#' @param label A character string providing a label for the DenseNeuroVec object. Default is an empty string.
#' @param volume_labels Optional character vector of length \code{dim(space)[4]}
#'   giving per-volume labels.
#'
#' @return A concrete instance of the \code{\linkS4class{DenseNeuroVec}} class.
#'
#' @details
#' The function performs several operations based on the input data type:
#' \itemize{
#'   \item For matrix input: It determines the correct orientation (voxels x time or time x voxels)
#'     and reshapes accordingly. If necessary, it adds a 4th dimension to the space object.
#'   \item For vector input: It reshapes the data to match the dimensions specified in the space object.
#'   \item For array input: It ensures the dimensions match those specified in the space object.
#' }
#'
#' Note that the label parameter is currently not used in the object creation,
#' but is included for potential future use or consistency with other constructors.
#'
#' @examples
#' # Create a simple 4D brain image
#' dim <- c(64, 64, 32, 10)  # 64x64x32 volume with 10 time points
#' data <- array(rnorm(prod(dim)), dim)
#' space <- NeuroSpace(dim, spacing = c(3, 3, 4))
#'
#' # Create a DenseNeuroVec object
#' dense_vec <- DenseNeuroVec(data = data, space = space, label = "Example")
#' print(dense_vec)
#'
#' # Create from a matrix (voxels x time)
#' mat_data <- matrix(rnorm(prod(dim)), nrow = prod(dim[1:3]), ncol = dim[4])
#' dense_vec_mat <- DenseNeuroVec(data = mat_data, space = space)
#' print(dense_vec_mat)
#'
#' @seealso
#' \code{\link{NeuroVec-class}} for the parent class.
#' \code{\link{SparseNeuroVec-class}} for the sparse version of 4D brain images.
#' \code{\link{NeuroSpace-class}} for details on spatial properties.
#'
#' @export
#' @rdname DenseNeuroVec-class
DenseNeuroVec <- function(data, space, label = "none", volume_labels = character()) {
	if (is.matrix(data)) {
		splen <- prod(dim(space)[1:3])
		data <- if (nrow(data) == splen) {
			data
		} else if (ncol(data) == splen) {
			t(data)
		} else {
			stop("matrix dimensions do not match space dimensions")
		}

    if (length(dim(space)) == 3) {
      ## add 4th dim to space arg
      space <- add_dim(space, ncol(data))
    }

		dim(data) <- dim(space)
	} else if (is.vector(data) || length(dim(data)) == 1) {
	  if (length(data) != prod(dim(space))) {
	    cli::cli_abort("{.arg data} has {length(data)} value{?s} but the space has {prod(dim(space))}.")
	  }
	  data <- array(data, dim(space))
	}

	if (!.dims_match_space(data, space)) {
	  cli::cli_abort(c("The dimensions of {.arg data} do not match the space.",
	                   "i" = "{.arg data} is {.val {dim(data)}}; the space is {.val {dim(space)}}."))
	}

	volume_labels <- .normalize_volume_labels(volume_labels, dim(space)[4])
	new("DenseNeuroVec", .Data = data, space = space, label = label,
      volume_labels = volume_labels)

}




#' Load image data from a NeuroVecSource object
#'
#' @description
#' This function loads the image data from a NeuroVecSource object, handling various
#' dimensionalities and applying any necessary transformations.
#'
#' @param x The NeuroVecSource object containing the image metadata and file information.
#'
#'
#' @details
#' This method performs the following steps:
#' 1. Validates the dimensionality of the metadata.
#' 2. Reads the image data using RNifti.
#' 3. Handles 5D arrays by dropping the 4th dimension if it has length 1.
#' 4. Applies slope scaling if present in the metadata.
#' 5. Constructs a NeuroSpace object with appropriate dimensions and spatial information.
#' 6. Creates and returns a DenseNeuroVec object, handling both 3D and 4D input arrays.
#'
#' @note This method currently only supports NIfTI file format through RNifti.
#'
#' @seealso \code{\link{NeuroVecSource}}, \code{\link{DenseNeuroVec}}, \code{\link{NeuroSpace}}
#'
#' @rdname load_data-methods
#' @return a DenseNeuroVec object
#' @export
setMethod(f="load_data", signature=c("NeuroVecSource"),
          def=function(x) {
            meta <- x@meta_info
            stopifnot(length(meta@dims) == 4)

            ind <- as.integer(x@indices)

            # One compiled pass, voxels down the columns -- the layout
            # DenseNeuroVec stores, so nothing is transposed on either side.
            # Gzipped input takes the same path; the decompressor handles the
            # seek to each volume.
            dat <- read_mapped_vols(meta, ind)

            bspace <- NeuroSpace(c(meta@dims[1:3], length(ind)),
                                 meta@spacing,
                                 meta@origin,
                                 meta@spatial_axes,
                                 trans(meta))

            vlabs <- .normalize_volume_labels(
              nifti_volume_labels(meta@header, expected_length = length(ind),
                                  indices = ind),
              length(ind))

            # `dat` was just allocated by the compiled reader and is referenced
            # nowhere else, so it can become the object's payload in place.
            .dense_neurovec_inplace(dat, bspace, meta@data_file, vlabs,
                                    header = meta@header)
          })






#' NeuroVecSource
#'
#' @description
#' This function constructs a NeuroVecSource object, which represents the source
#' of a four-dimensional brain image.
#'
#' @param file_name The name of the 4-dimensional image file.
#' @param indices An optional integer vector specifying the subset of volume indices to load.
#'   If not provided, all volumes will be loaded.
#' @param mask An optional logical array or \code{\linkS4class{NeuroVol}} object defining
#'   the subset of voxels to load. If provided, a SparseNeuroVecSource object will be created.
#'
#' @return An instance of the \code{\linkS4class{NeuroVecSource}} class.
#'
#' @details
#' If a \code{mask} is supplied, it should be a \code{\linkS4class{LogicalNeuroVol}} or
#' \code{\linkS4class{NeuroVol}} instance. If the latter, then the mask will be defined by
#' nonzero elements of the volume.
#'
#' @rdname NeuroVecSource
NeuroVecSource <- function(file_name, indices=NULL, mask=NULL) {
	if (!is.character(file_name)) {
	  cli::cli_abort("{.arg file_name} must be a character string.")
	}
	if (!file.exists(file_name)) {
	  cli::cli_abort("File {.path {file_name}} does not exist.")
	}

	meta_info <- .read_volume_header(file_name)
	meta_info <- .collapse_degenerate_4th_axis(meta_info)

	if (!is.null(indices) && max(indices) > 1) {
	  if (length(dim(meta_info)) != 4) {
	    cli::cli_abort("Image must be 4-dimensional when {.arg indices} is specified, not {length(dim(meta_info))}D.")
	  }
	  if (max(indices) > dim(meta_info)[4]) {
	    cli::cli_abort("Max index {.val {max(indices)}} exceeds 4th dimension size {.val {dim(meta_info)[4]}}.")
	  }
	  if (min(indices) <= 0) {
	    cli::cli_abort("All indices must be > 0, but min is {.val {min(indices)}}.")
	  }
	}

  if (length(meta_info@dims) == 2) {
    stop(paste("cannot create NeuroVec with only two dimensions: ", paste(meta_info@dims, collapse=" ")))
  }

  if (length(meta_info@dims) > 4) {
    cli::cli_abort(c(
      "{.path {file_name}} is {length(meta_info@dims)}-dimensional
       ({paste(meta_info@dims, collapse = ' x ')}).",
      "i" = "Read 5-D images with {.fn read_hyper_vec}, or take a
             sub-image first."
    ))
  }

  if ( length(meta_info@dims) == 3) {
		indices <- 1
    meta_info@dims <- c(meta_info@dims,1)
	} else if (length(meta_info@dims) == 4 && is.null(indices)) {
		indices=seq(1, meta_info@dims[4])
	}

	if (is.null(mask)) {
		new("NeuroVecSource", meta_info=meta_info, indices=as.integer(indices))
	} else {
	  # A shaped mask must have the image's shape. Flattening first and
	  # checking only the length accepted, for example, a 6 x 5 x 4 mask on a
	  # 5 x 6 x 4 image, which selects the wrong voxels.
	  mdim <- dim(mask)
	  if (!is.null(mdim) &&
	      !identical(as.integer(mdim), as.integer(meta_info@dims[1:3]))) {
	    cli::cli_abort(c(
	      "{.arg mask} dimensions ({paste(mdim, collapse = ' x ')}) do not match
	       the image's spatial dimensions ({paste(meta_info@dims[1:3], collapse = ' x ')}).",
	      "i" = "File: {.path {file_name}}."
	    ))
	  }
	  mask <- as.logical(mask)
	  if (any(is.na(mask))) {
	    cli::cli_abort("{.arg mask} must not contain NA values.")
	  }
		SparseNeuroVecSource(meta_info, as.integer(indices), mask)
	}

}




#' Get length of NeuroVec object
#'
#' @description
#' Returns the number of time points (4th dimension) in a NeuroVec object.
#' This represents the temporal dimension of the neuroimaging data.
#'
#' @param x A NeuroVec object
#'
#' @export
#' @rdname length-methods
setMethod("length", signature=c(x="NeuroVec"),
          def=function(x) {
            dim(x)[4]
          })



#' read_vol_list
#'
#' @description
#' This function loads a list of image volumes and returns a NeuroVec object.
#'
#' @param file_names A list of file names to load.
#' @param mask An optional mask defining the subset of voxels to load.
#'
#' @return An instance of the \code{\linkS4class{NeuroVec}} class.
#'
#' @export
#' @importFrom purrr map_lgl
read_vol_list <- function(file_names, mask=NULL) {
	stopifnot(all(map_lgl(file_names, file.exists)))
	meta_info <- lapply(file_names, read_header)

	dims <- do.call(rbind, lapply(meta_info, dim))
	# all.equal() returns a string on mismatch, so wrap it in isTRUE().
	if (!all(map_lgl(1:nrow(dims), function(i) isTRUE(all.equal(dims[1,], dims[i,]))))) {
		stop("list of volumes must all have same dimensions")
	}

	if (!all(apply(dims, 1, length) == 3)) {
		stop("all volumes in list must have dim = 3")
	}

	nvols <- length(file_names)
	sourceList <- lapply(file_names, function(fname) {
		NeuroVolSource(fname, 1)
	})

	vols <- lapply(sourceList, load_data)
	if (is.null(mask)) {
		mat <- do.call(cbind, lapply(vols, function(v) as.vector(v@.Data)))
		dspace <- add_dim(space(vols[[1]]), length(vols))
    labs <- .infer_volume_labels_from_vols(vols)
		DenseNeuroVec(mat, dspace, label = "",
                  volume_labels = if (any(nzchar(labs))) labs else character())
	} else {
		mat <- do.call(cbind, lapply(vols, function(v) as.vector(v@.Data)))
		dspace <- add_dim(space(vols[[1]]), length(vols))
		if (is.vector(mask)) {
			## mask supplied as index vector, convert to logical
			M <- array(logical(prod(dim(dspace)[1:3])), dim(dspace)[1:3])
			M[mask] <- TRUE
			mask <- M
		} else {
			mask <- as.logical(mask)
		}


		#SparseNeuroVec(mat[mask,], dspace, mask=mask, label=map_chr(meta_info, function(m) m@label))
    labs <- .infer_volume_labels_from_vols(vols)
		SparseNeuroVec(mat[mask,], dspace, mask = mask,
                   volume_labels = if (any(nzchar(labs))) labs else character())

	}
}

#' Drop a dimension
#' @export
#' @param x the object to drop a dimension from
#' @rdname drop-methods
#' @return An object of the same class as x with reduced dimensions or elements.
setMethod("drop", signature=(x="NeuroVec"),
          def=function(x) {
            if (dim(x)[4] == 1) {
              x[[1]]
            } else {
              x
            }
          })


# Coerce DenseNeuroVec to array.
setAs("DenseNeuroVec", "array", function(from) from@.Data)

# Coerce NeuroVec to array.
setAs("NeuroVec", "array", function(from) {
  vals <- from[]
  dim(vals) <- dim(from)
  vals
})

#' @rdname show-methods
#' @export
setMethod("show", "NeuroVecSource", function(object) {
  show_header("NeuroVecSource")
  show_field("Indices", paste(head(object@indices, 6), collapse = ", "),
             if (length(object@indices) > 6) " ..." else "")
  show(object@meta_info)
})




#' @rdname show-methods
#' @export
setMethod("show", "NeuroVec", function(object) {
  d <- dim(object)
  class_name <- sub(".*:", "", class(object)[1])
  show_header(class_name, format_mem(object))
  show_rule("Spatial")
  show_field("Dimensions", paste(d[1:3], collapse = " x "))
  show_field("Time Points", d[4])
  show_field("Spacing", paste(spacing(object)[1:3], collapse = " x "))
  show_field("Origin", paste(round(origin(object)[1:3], 2), collapse = ", "))
  show_field("Orientation", safe_axcodes(space(object)))
  if (length(volume_labels(object)) > 0L) {
    show_field("Volume Labels", sum(nzchar(volume_labels(object))), paste0("/", d[4], " named"))
  }
})



#' @export
#' @rdname concat-methods
setMethod(f="concat", signature=signature(x="NeuroVec", y="NeuroVol"),
		def=function(x,y,...) {
			.concat4D(x,y,...)
		})


#' @rdname concat-methods
#' @export
setMethod(f="concat", signature=signature(x="NeuroVol", y="NeuroVec"),
  def=function(x,y,...) {
    .concat4D(x,y,...)
  })



#' @rdname concat-methods
#' @export
setMethod(f="concat", signature=signature(x="NeuroVec", y="NeuroVec"),
		def=function(x,y,...) {
			.concat4D(x,y,...)
		})



#' @rdname concat-methods
#' @export
setMethod(f="concat", signature=signature(x="ROIVec", y="ROIVec"),
          def=function(x,y,...) {
            ll <- list(x,y,...)

            cds <- map(ll, ~ coords(.))
            ident <- map_lgl(cds, ~ all(cds[[1]] == .))
            if (!all(ident)) {
              cli::cli_abort("concat.ROIVec: all {.cls ROIVec} arguments must have the same set of coordinates.")
            }

            dat <- do.call(rbind, map(ll, ~ .@.Data))
            vspace <- space(x)
            nd <- c(dim(vspace)[1:3], nrow(dat))


            nspace <-
              NeuroSpace(
                nd,
                origin = origin(x@space),
                spacing = spacing(x@space),
                axes = axes(x@space),
                trans = trans(x@space)
              )


            ROIVec(nspace, coords=coords(x), data=dat)
          })



#' @rdname series-methods
#' @export
setMethod("series", signature(x="NeuroVec", i="matrix"),
		def=function(x,i) {
			if (ncol(i) != 3) {
			  cli::cli_abort("Coordinate matrix {.arg i} must have 3 columns, not {ncol(i)}.")
			}

		  d4 <- dim(x)[4]
		  expanded <- i[rep(seq_len(nrow(i)), each=d4), , drop = FALSE]
		  expanded <- cbind(expanded, 1:d4)
	    vec <- x[expanded]
	    matrix(vec, d4, nrow(i))
    })


#' @rdname series-methods
#' @export
setMethod("series_roi", signature(x="NeuroVec", i="matrix"),
          def=function(x,i) {
            mat <- series(x, i)
            ROIVec(space(x), coords=i, data=mat)

          })


#' @rdname series-methods
#' @export
setMethod("series", signature(x="NeuroVec", i="ROICoords"),
          def=function(x,i) {
            callGeneric(x, coords(i))
          })


#' @rdname series-methods
#' @export
setMethod("series_roi", signature(x="NeuroVec", i="ROICoords"),
          def=function(x,i) {
            rvol <- series(x, coords(i))
            ROIVec(space(x), coords=coords(i), data=rvol)
          })


#' @rdname series-methods
#' @export
setMethod("series", signature(x="NeuroVec", i="LogicalNeuroVol"),
          def=function(x,i) {
            if (!isTRUE(all.equal(dim(x)[1:3], dim(i)[1:3]))) {
              cli::cli_abort("Spatial dimensions of {.arg x} ({.val {dim(x)[1:3]}}) and {.arg i} ({.val {dim(i)[1:3]}}) must match.")
            }
            idx <- which(i == TRUE)
            if (length(idx) == 0) {
              cli::cli_abort("{.arg i} mask contains no TRUE voxels.")
            }

            grid <- index_to_grid(i, idx)
            callGeneric(x, grid)

          })

#' @rdname series-methods
#' @export
setMethod("series", signature(x="NeuroVec", i="NeuroVol"),
          def=function(x,i) {
            callGeneric(x, as.logical(i))
          })

#' @rdname series-methods
#' @export
setMethod("series_roi", signature(x="NeuroVec", i="LogicalNeuroVol"),
          def=function(x,i) {
            mat <- as.matrix(series(x, i))
            ROIVec(space(x), coords=index_to_grid(i, which(i == TRUE)), data=as.matrix(mat))
          })



#' @export
#' @param j second dimension index
#' @param k third dimension index
#' @param drop whether to drop dimension of length 1
#' @rdname series-methods
setMethod(f="series", signature(x="NeuroVec", i="integer"),
          def=function(x,i,j,k, drop=TRUE) {
            if (missing(j) && missing(k)) {
              .check_voxel_index(i, x)
              nels <- prod(dim(x)[1:3])
              offsets <- seq(0, dim(x)[4]-1) * nels
              idx <- as.vector(outer(offsets, i, "+"))
              vals <- x[idx]
              ret <- matrix(vals, dim(x)[4], length(i))
              if (isTRUE(drop)) base::drop(ret) else ret
            } else {
              ## could be solved with expand.grid, no?
              if (length(i) != 1 || length(j) != 1 || length(k) != 1) {
                cli::cli_abort("When providing {.arg j} and {.arg k}, {.arg i}, {.arg j}, and {.arg k} must each be length 1.")
              }
              ret <- x[i,j,k,]
              if (isTRUE(drop)) base::drop(ret) else matrix(ret, ncol = 1L)
            }
          })


#' @rdname series-methods
#' @export
setMethod("series", signature(x="DenseNeuroVec", i="matrix"),
          def=function(x, i) {
            if (ncol(i) != 3) {
              cli::cli_abort("Coordinate matrix {.arg i} must have 3 columns, not {ncol(i)}.")
            }
            if (!is.numeric(i) || any(!is.finite(i))) {
              cli::cli_abort("Coordinate matrix {.arg i} must contain only finite numeric values.")
            }
            if (any(i != as.integer(i))) {
              cli::cli_abort("Coordinate matrix {.arg i} must contain whole-number voxel coordinates.")
            }
            d <- dim(x)
            validate_indices(d[1:3], list(i[,1], i[,2], i[,3]), c("i", "j", "k"))
            i <- matrix(as.integer(i), ncol = 3)

            # Single compiled pass over (voxel, timepoint). The R fallback below
            # loops over timepoints and rebuilds a double index vector each
            # iteration, which dominates for ROI-sized requests.
            #
            # `x` is handed to the gather directly rather than `x@.Data`: a
            # DenseNeuroVec *is* the REALSXP (typeof(x) == "double"), and
            # materialising the data part as a .Call argument duplicates the
            # whole volume -- 165 ms for a 48x56x40x200 image, which would make
            # this path far slower than the loop it replaces.
            if (typeof(x) == "double") {
              return(series_gather_dense(x, as.integer(d[1:4]), i))
            }

            # Non-double storage (e.g. an integer array): stay in R rather than
            # forcing a copy of the whole volume to double.
            dat <- x@.Data
            lin <- (i[,3] - 1L) * d[1] * d[2] + (i[,2] - 1L) * d[1] + i[,1]
            nt <- d[4]
            nels <- prod(d[1:3])
            out <- matrix(0, nt, nrow(i))
            for (t in seq_len(nt)) {
              out[t, ] <- dat[lin + (t - 1L) * nels]
            }
            out
          })

#' @export
#' @param j second dimension index
#' @param k third dimension index
#' @param drop whether to drop dimension of length 1
#' @rdname series-methods
setMethod(f="series", signature=signature(x="DenseNeuroVec", i="integer"),
          def=function(x,i,j,k,drop=TRUE) {
            if (missing(j) && missing(k)) {
              # indexToGridCpp() decodes modulo the dimensions, so an index
              # past the last voxel used to return another voxel's series.
              .check_voxel_index(i, x)
              g <- indexToGridCpp(i, dim(x)[1:3])
              ret <- callGeneric(x,g)
              if (isTRUE(drop)) base::drop(ret) else ret
            } else {
              if (length(i) != 1 || length(j) != 1 || length(k) != 1) {
                cli::cli_abort("When providing {.arg j} and {.arg k}, {.arg i}, {.arg j}, and {.arg k} must each be length 1.")
              }
              ret <- x[i,j,k,]
              if (isTRUE(drop)) base::drop(ret) else matrix(ret, ncol = 1L)
            }
          })



#' @rdname series-methods
#' @export
setMethod("series", signature(x="NeuroVec", i="numeric"),
		def=function(x, i, j, k, drop=TRUE) {
		  if (missing(j) && missing(k)) {
			  callGeneric(x,as.integer(i), drop=drop)
		  } else {
		    callGeneric(x,as.integer(i), as.integer(j), as.integer(k), drop=drop)
		  }
		})


#' @rdname series-methods
#' @param i first dimension index
#' @param j second dimension index
#' @param k third dimension index
#' @export
setMethod("series_roi", signature(x="NeuroVec", i="numeric"),
          def=function(x, i, j, k, drop=TRUE) {
            if (missing(j) && missing(k)) {
              # arrayInd() wraps an index past the end onto another voxel
              .check_voxel_index(i, x)
              vdim <- dim(x)[1:3]
              vox <- arrayInd(i, vdim)
              callGeneric(x, vox)
            } else if (missing(i) || missing(j) || missing(k)) {
              stop("series_roi: must provide either 1D 'i' or 3D ('i', 'j', 'k') vector indices")
            } else {
              if (length(i) != 1 || length(j) != 1 || length(k) != 1) {
                cli::cli_abort("When providing {.arg j} and {.arg k}, {.arg i}, {.arg j}, and {.arg k} must each be length 1.")
              }
              # Returns the bare series, not an ROIVec (VEC-18 j); pinned by
              # test-neurovec-regressions.R ("series_roi accepts j/k with drop
              # flag") and left for the maintainer to decide.
              ret <- x[i,j,k,]
              if (isTRUE(drop)) base::drop(ret) else matrix(ret, ncol = 1L)
            }
          })







# Coerce NeuroVec to matrix.
setAs(from="NeuroVec", to="matrix",
      function(from) {
        dm <- dim(from)
        d123 <- prod(dm[1:3])
        d4 <- dm[4]
        vals <- from[]
        dim(vals) <- c(d123, d4)
        vals
      })


# Coerce DenseNeuroVec to matrix.
setAs(from="DenseNeuroVec", to="matrix",
		function(from) {
			data <- from@.Data
			dm <- dim(data)
			d123 <- prod(dm[1:3])
			d4 <- dm[4]

			dim(data) <- c(d123,d4)
			return(data)

		})


#' convert a \code{NeuroVec} to \code{list} of volumes.
#'
#' @rdname as.list-methods
#' @param x the object
#' @export
setMethod(f="as.list", signature=signature(x = "NeuroVec"), def=function(x) {
  map(1:length(x), ~ x[[.]])
})


#' convert a \code{NeuroVec} to a matrix
#'
#' @rdname as.matrix-methods
#' @param x the object
#' @param ... Additional arguments
#' @export
setMethod(f="as.matrix", signature=signature(x = "NeuroVec"), def=function(x) {
  dm <- dim(x)
  d123 <- prod(dm[1:3])
  d4 <- dm[4]
  vals <- as.vector(x@.Data)
  dim(vals) <- c(d123, d4)
  vals
})


# Coerce ROIVec to SparseNeuroVec.
setAs(from="ROIVec", to="SparseNeuroVec",
      function(from) {
        dat <- from@.Data
        mask <- array(0, dim(from@space)[1:3])
        mask[coords(from)] <- 1
        SparseNeuroVec(dat, from@space, mask=mask, orientation = "time_x_voxels")
      })


#' @title Convert DenseNeuroVec to sparse representation using mask
#' @description This method converts a DenseNeuroVec object to a sparse representation using a given LogicalNeuroVol mask.
#' @param x A DenseNeuroVec object to convert to a sparse representation.
#' @param mask A LogicalNeuroVol object representing the mask to apply during conversion.
#' @return A SparseNeuroVec object resulting from the conversion.
#' @export
#' @rdname as.sparse-methods
setMethod(f="as.sparse", signature=signature(x="DenseNeuroVec", mask="LogicalNeuroVol"),
          def=function(x, mask) {
            if (!all(dim(x)[1:3] == dim(mask))) {
              cli::cli_abort("Spatial dimensions of {.arg x} ({.val {dim(x)[1:3]}}) must match dimensions of {.arg mask} ({.val {dim(mask)}}).")
            }
            if (!all(spacing(x) == spacing(mask))) {
              cli::cli_abort("Spacing of {.arg x} and {.arg mask} must be identical.")
            }

            vdim <- dim(x)[1:3]
            dat <- as.matrix(x)[mask == TRUE, , drop = FALSE]
            bvec <- SparseNeuroVec(dat, space(x), mask, orientation = "voxels_x_time")

          })


#' @title Convert DenseNeuroVec to sparse representation using a numeric mask
#' @description This method converts a DenseNeuroVec object to a sparse representation using a given numeric mask.
#' @param x A DenseNeuroVec object to convert to a sparse representation.
#' @param mask A numeric vector representing the mask to apply during conversion.
#' @return A SparseNeuroVec object resulting from the conversion.
#' @details For a \code{DenseNeuroVec}, numeric masks use R's vector-indexing
#'   rules: positive indices retain voxels, negative indices exclude voxels,
#'   and zeros are ignored. Repeated indices retain a voxel once. Retained
#'   voxels are stored in ascending spatial-index order, regardless of the
#'   order supplied in \code{mask}. An empty selection produces an all-zero
#'   sparse image with the original dimensions. Missing or non-finite indices
#'   and positive indices outside the spatial extent are rejected.
#' @export
#' @rdname as.sparse-methods
setMethod(f="as.sparse", signature=signature(x="DenseNeuroVec", mask="numeric"),
		def=function(x, mask) {
			vdim <- dim(x)[1:3]
			m <- array(FALSE, vdim)
			selected <- seq_along(m)[mask]
			if (anyNA(selected)) {
				cli::cli_abort("{.arg mask} must select known voxel indices within the spatial extent of {.arg x}.")
			}
			m[selected] <- TRUE
			logivol <- LogicalNeuroVol(m, drop_dim(space(x)))
			# Read rows in the same ascending spatial order as the support map,
			# including repeated, excluded and empty selections.
			dat <- as(x, "matrix")[m, , drop = FALSE]
			SparseNeuroVec(dat, space(x), logivol, orientation = "voxels_x_time")
		})

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "DenseNeuroVec", mask = "ANY"),
          function(x, mask) {
            spatial_space <- drop_dim(space(x))
            mask_vol <- .coerce_spatial_mask(mask, spatial_space)
            keep <- as.vector(as.array(mask_vol))
            out <- as.matrix(x)
            out[!keep, ] <- 0

            DenseNeuroVec(out,
                          space(x),
                          label = x@label,
                          volume_labels = volume_labels(x))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "AbstractSparseNeuroVec", mask = "ANY"),
          function(x, mask) {
            spatial_space <- drop_dim(space(x))
            mask_vol <- .coerce_spatial_mask(mask, spatial_space)
            old_idx <- indices(x)
            keep <- as.vector(as.array(mask_vol))[old_idx]
            data_mat <- temporal_access(x, seq_len(dim(x)[4]))[, keep, drop = FALSE]

            new_mask <- array(FALSE, dim(mask_vol))
            new_mask[old_idx[keep]] <- TRUE

            new("SparseNeuroVec",
                space = space(x),
                mask = LogicalNeuroVol(new_mask, spatial_space),
                map = IndexLookupVol(spatial_space, as.integer(which(new_mask))),
                data = data_mat,
                label = x@label,
                volume_labels = volume_labels(x))
          })

#' @rdname clip_level-methods
#' @export
setMethod("clip_level", signature(x = "DenseNeuroVec"),
          function(x, mfrac = 0.5, gradual = FALSE, representative = "median") {
            ref <- .representative_volume_from_matrix(
              as.matrix(x),
              dim(x)[1:3],
              representative = representative
            )
            sp3 <- drop_dim(space(x))

            if (isTRUE(gradual)) {
              DenseNeuroVol(.afni_gradual_clip_array(ref, mfrac = mfrac), sp3)
            } else {
              .afni_clip_level_numeric(ref, mfrac = mfrac)
            }
          })

#' @rdname clip_level-methods
#' @export
setMethod("clip_level", signature(x = "AbstractSparseNeuroVec"),
          function(x, mfrac = 0.5, gradual = FALSE, representative = "median") {
            ref <- .representative_volume_from_matrix(
              as.matrix(x),
              dim(x)[1:3],
              representative = representative
            )
            sp3 <- drop_dim(space(x))

            if (isTRUE(gradual)) {
              DenseNeuroVol(.afni_gradual_clip_array(ref, mfrac = mfrac), sp3)
            } else {
              .afni_clip_level_numeric(ref, mfrac = mfrac)
            }
          })

#' @rdname automask-methods
#' @export
setMethod("automask", signature(x = "DenseNeuroVec"),
          function(x,
                   mfrac = 0.5,
                   gradual = TRUE,
                   representative = "mean_abs",
                   peels = 1L,
                   peel_threshold = 17L,
                   connect = c("26-connect", "18-connect", "6-connect")) {
            ref <- .representative_volume_from_matrix(
              as.matrix(x),
              dim(x)[1:3],
              representative = representative
            )
            sp3 <- drop_dim(space(x))

            LogicalNeuroVol(
              .automask_array(
                ref,
                mfrac = mfrac,
                gradual = gradual,
                peels = peels,
                peel_threshold = peel_threshold,
                connect = connect
              ),
              sp3
            )
          })

#' @rdname automask-methods
#' @export
setMethod("automask", signature(x = "AbstractSparseNeuroVec"),
          function(x,
                   mfrac = 0.5,
                   gradual = TRUE,
                   representative = "mean_abs",
                   peels = 1L,
                   peel_threshold = 17L,
                   connect = c("26-connect", "18-connect", "6-connect")) {
            ref <- .representative_volume_from_matrix(
              as.matrix(x),
              dim(x)[1:3],
              representative = representative
            )
            sp3 <- drop_dim(space(x))

            LogicalNeuroVol(
              .automask_array(
                ref,
                mfrac = mfrac,
                gradual = gradual,
                peels = peels,
                peel_threshold = peel_threshold,
                connect = connect
              ),
              sp3
            )
          })




#' @export
#' @rdname write_vec-methods
setMethod(f="write_vec", signature=signature(x="NeuroHyperVec", file_name="character", format="missing", data_type="missing"),
          def=function(x, file_name, ...) {
            write_nifti_hyper_vector(x, file_name, ...)
          })

#' @export
#' @rdname write_vec-methods
setMethod(f="write_vec", signature=signature(x="NeuroHyperVec", file_name="character", format="character", data_type="missing"),
          def=function(x, file_name, format, ...) {
            if (toupper(format) %in% c("NIFTI", "NIFTI1", "NIFTI-1")) {
              write_nifti_hyper_vector(x, file_name, ...)
            } else if (toupper(format) %in% c("NIFTI2", "NIFTI-2")) {
              write_nifti_hyper_vector(x, file_name, version = 2, ...)
            } else {
              stop(paste("format ", format, "not supported for NeuroHyperVec."))
            }
          })

#' @export write_vec
#' @rdname write_vec-methods
#' @aliases write_vec,NeuroHyperVec,character,missing,character,ANY-method
setMethod(f="write_vec", signature=signature(x="NeuroHyperVec", file_name="character", format="missing", data_type="character"),
          def=function(x, file_name, data_type, ...) {
            write_nifti_hyper_vector(x, file_name, data_type, ...)
          })



#' @export
#' @rdname as_mmap
setMethod("as_mmap", signature(x = "NeuroVec"),
          function(x, file = NULL, data_type = "FLOAT", overwrite = FALSE, ...) {
            if (inherits(x, "MappedNeuroVec")) {
              return(x)
            }
            # Check before writing a file that could not be mapped.
            .require_mmap()

            if (is.null(file)) {
              file <- tempfile(fileext = ".nii")
            } else if (file.exists(file) && !overwrite) {
              stop("as_mmap: file already exists; set overwrite = TRUE or choose a different path.")
            }

            if (endsWith(file, ".gz")) {
              stop("as_mmap: use an uncompressed .nii file for memory mapping.")
            }

            write_vec(x, file, data_type = data_type)
            MappedNeuroVec(file)
          })



#' @export
#' @rdname show-methods
setMethod("show", "DenseNeuroVec", function(object) {
  d <- dim(object)
  sp <- space(object)
  show_header("DenseNeuroVec", format_mem(object))
  show_rule("Spatial")
  show_field("Dimensions", paste(d[1:3], collapse = " x "),
             paste0(" (", d[4], " timepoints)"))
  show_field("Spacing", paste(spacing(sp)[1:3], collapse = " x "))
  show_field("Origin", paste(round(origin(sp)[1:3], 2), collapse = ", "))
  show_field("Orientation", safe_axcodes(sp))
  show_rule("Data")
  first_vol <- object[,,,1]
  show_field("Mean +/- SD", sprintf("%.3f +/- %.3f",
             mean(first_vol, na.rm = TRUE), sd(first_vol, na.rm = TRUE)),
             " (t=1)")
  if (!is.null(object@label) && nchar(object@label) > 0) {
    show_field("Label", object@label)
  }
  if (length(volume_labels(object)) > 0L) {
    show_field("Volume Labels", sum(nzchar(volume_labels(object))), paste0("/", d[4], " named"))
  }
})






#' @export
#' @rdname split_blocks-methods
setMethod(f="split_blocks", signature=signature(x="NeuroVec", indices="integer"),
          def = function(x, indices,...) {
            if (length(indices) != dim(x)[4]) {
              cli::cli_abort("{.arg indices} length ({length(indices)}) must equal the 4th dimension of {.arg x} ({dim(x)[4]}).")
            }
            isplit <- split(1:length(indices), indices)

            f <- function(i) {
              sub_vector(x, isplit[[i]])
            }

            ret <- deflist::deflist(f, length(isplit), names=names(isplit))
            ret
          })



#' read_vec
#'
#' @description
#' Loads a neuroimaging volume from one or more files, with support for various input formats
#' and memory management strategies.
#'
#' @param file_name A character vector of one or more file paths to load. A 3D file
#'   is promoted to a 4D \code{NeuroVec} with a single time point (see Details). When
#'   multiple paths are supplied the result is always a \code{\linkS4class{NeuroVecSeq}}
#'   (which itself extends \code{\linkS4class{NeuroVec}}), regardless of whether the
#'   individual files are 3D, 4D, or a mix of both.
#' @param indices The indices of the sub-volumes to load (e.g. if the file is 4-dimensional).
#'   Only supported in "normal" mode.
#' @param mask A logical mask defining which spatial elements to load. Required for "bigvec" mode
#'   and optional for other modes.
#' @param mode The IO mode which is one of:
#'   * "normal": Standard in-memory loading
#'   * "mmap": Memory-mapped access (more memory efficient); needs the suggested
#'     \pkg{mmap} package
#'   * "bigvec": Optimized for large datasets with masking; needs the suggested
#'     \pkg{bigstatsr} package
#'   * "filebacked": File-backed storage with on-demand loading
#'
#' @details
#' This function supports multiple file formats:
#' * .nii: Standard NIfTI format
#' * .nii.gz: Compressed NIfTI (not supported in mmap mode)
#'
#' Memory management modes:
#' * "normal": Loads entire dataset into memory. Best for smaller datasets or when memory
#'   is not a constraint.
#' * "mmap": Memory-maps the file, providing efficient access for large files without
#'   loading entirely into memory. Not available for compressed files.
#' * "bigvec": Optimized for large datasets where only a subset of voxels are of interest.
#'   Requires a mask to specify which voxels to load.
#' * "filebacked": Similar to mmap but with more flexible caching strategies.
#'
#' \strong{Which mode to use.} \code{"normal"} is the default because it is the
#' simplest thing that works, but it is the wrong default once the data stops
#' being small. An R image always holds \code{double}s, so a 56 MB int16 run
#' becomes 236 MB in memory and a session-worth of runs will not fit. Two
#' cheaper routes exist and both are usually \emph{faster}, not just smaller:
#'
#' * \strong{Pass a \code{mask}} when the analysis only touches part of the brain
#'   -- which is nearly every analysis. Only the in-mask voxels are read, and the
#'   result is a sparse \code{NeuroVec} that \code{\link{series}} and the
#'   searchlight iterators consume directly.
#' * \strong{Use \code{mode = "mmap"}} when voxels are visited in a scattered
#'   order, as in searchlight, ROI and connectivity work. The file is not read up
#'   front and pages are served on demand.
#'
#' On an ordinary single run (64 x 64 x 36 x 200), extracting 5,000 scattered
#' voxel time series measured 44 ms with \code{mask=}, 144 ms via \code{"mmap"}
#' including the open, and 4.8 s by loading the whole image first. Reach for
#' \code{"normal"} when you genuinely need every voxel of a small image in
#' memory at once.
#'
#' \strong{3D inputs:} A path pointing at a 3D image is not rejected. It is promoted
#' to a 4D \code{NeuroVec} whose fourth dimension has length 1, so the return type is
#' always a \code{NeuroVec}, never a \code{\linkS4class{NeuroVol}}. If you want a true
#' volume, use \code{\link{read_vol}} (or \code{vec[[1]]}).
#'
#' \strong{Multiple files:} When \code{file_name} has length > 1, each file is loaded
#' independently and the results are wrapped with \code{\link{NeuroVecSeq}}. No data is
#' copied or re-concatenated into a single dense 4D array; the returned
#' \code{NeuroVecSeq} holds the constituent \code{NeuroVec}s in its \code{@@vecs} slot
#' and exposes them as a single logical time series. Time-point lookups (e.g.
#' \code{x[[i]]}, \code{sub_vector(x, i)}, \code{linear_access(x, i)}) transparently
#' walk across the segments. The per-file time lengths may differ (e.g. a 3D file
#' contributes 1 time point, a 4D file contributes \code{dim(file)[4]}); all spatial
#' dimensions must match.
#'
#' @return The return type depends on how many files are supplied:
#' \itemize{
#'   \item \strong{Single 3D file} --- a \code{\linkS4class{NeuroVec}} with
#'         \code{dim(x)[4] == 1} (concrete class depends on \code{mode}: e.g.
#'         \code{\linkS4class{DenseNeuroVec}} for \code{"normal"},
#'         \code{\linkS4class{MappedNeuroVec}} for \code{"mmap"},
#'         \code{\linkS4class{BigNeuroVec}} for \code{"bigvec"},
#'         \code{\linkS4class{FileBackedNeuroVec}} for \code{"filebacked"}).
#'   \item \strong{Single 4D file} --- a \code{\linkS4class{NeuroVec}} of the same
#'         concrete class as above, with \code{dim(x)[4]} equal to the 4th dimension
#'         of the file (or \code{length(indices)} when \code{indices} is supplied).
#'   \item \strong{Multiple files (any mix of 3D and 4D)} --- a
#'         \code{\linkS4class{NeuroVecSeq}} wrapping one \code{NeuroVec} per input
#'         file in the order given. Because \code{NeuroVecSeq} extends
#'         \code{\linkS4class{NeuroVec}}, it can be used wherever a \code{NeuroVec}
#'         is accepted, but its underlying storage is segmented rather than a single
#'         contiguous 4D array. For example, \code{read_vec(c(vol, vec, vec, vol))}
#'         returns a 4-element \code{NeuroVecSeq} whose segments have time lengths
#'         \code{c(1, T2, T3, 1)}.
#' }
#'
#' @examples
#'
#' # Load a single NIfTI file
#' img <- read_vec(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#'
#' # Memory-mapped loading for large files (needs the suggested mmap package)
#' if (requireNamespace("mmap", quietly = TRUE)) {
#'   big_img <- read_vec(system.file("extdata", "global_mask_v4.nii", package="neuroim2"), mode="mmap")
#' }
#'
#' # Read only the voxels in a mask
#' mask <- as.logical(img[[1]])
#' masked_data <- read_vec(system.file("extdata", "global_mask_v4.nii", package="neuroim2"),
#'                         mask=mask)
#'
#' # File-backed matrix storage (needs the suggested bigstatsr package)
#' if (requireNamespace("bigstatsr", quietly = TRUE)) {
#'   big_data <- read_vec(system.file("extdata", "global_mask_v4.nii", package="neuroim2"),
#'                        mask=mask, mode="bigvec")
#' }
#'
#'
#' @export
#' @note
#' * Memory-mapping (\code{mode = "mmap"}) a gzipped file first inflates it to
#'   a new temporary file in \code{tempdir()}, which needs as much free space
#'   as the uncompressed image; the file is deleted when the returned object is
#'   garbage collected, or when R exits. A file whose byte order differs from the machine's,
#'   or whose data type is 64-bit integer or unsigned 32-bit, cannot be mapped
#'   and is refused with an error; read it with \code{"normal"} or
#'   \code{"filebacked"}.
#' * \code{"mmap"} and \code{"filebacked"} serve the whole file: they refuse
#'   \code{mask} (and \code{"filebacked"} refuses \code{indices}) rather than
#'   ignore it.
#' * A \code{mask} with dimensions must have the image's spatial dimensions.
#' * The bigvec mode requires a mask to be specified
#' * When loading multiple files, they must have compatible dimensions
read_vec  <- function(file_name, indices=NULL, mask=NULL, mode=c("normal", "mmap", "bigvec", "filebacked")) {
  mode <- match.arg(mode)

  get_source <- function(x, indices, mask) {
    if (endsWith(x, ".nii")) {
      NeuroVecSource(x, indices, mask)
    } else if (endsWith(x, ".nii.gz")) {
      NeuroVecSource(x, indices, mask)
    } else {
      cli::cli_abort(c(
        "{.fn read_vec} reads NIfTI files ending in {.file .nii} or
         {.file .nii.gz}: {.path {x}}.",
        "i" = "Use {.fn read_vol} for a single volume of another format, or
               {.fn FileBackedNeuroVec} for an ANALYZE or AFNI time series."
      ))
    } #else if (endsWith(x, ".lv.h5")) {
      #if (!is.null(indices)) {
      #  warning("do not support indices argument for .lv.h5 files.")
      #}
      #if (!is.null(mask)) {
      #  warning("do not support mask argument for .lv.h5 files.")
      #}
      #
      #LatentNeuroVecSource(file_name)
    #} else if (endsWith(x, ".h5")) {
    #  if (!is.null(indices)) {
    #    warning("do not support indices argument for .h5 files.")
    #  }
    #  if (!is.null(mask)) {
    #    warning("do not support mask argument for .h5 files.")
    #  }
    #  H5NeuroVecSource(file_name=x)
    #}
  }

  vecs <- if (mode == "normal") {
	  lapply(file_name, function(fn) load_data(get_source(fn, indices, mask)))
	  #load_data(src)
  } else if (mode == "mmap") {
    .require_mmap()
    if (!is.null(indices)) {
      stop("read_vec: memory mapped mode does not currently support volume 'indices'")
    }
    if (!is.null(mask)) {
      cli::cli_abort(c(
        "{.code mode = \"mmap\"} maps the whole image and cannot apply {.arg mask}.",
        "i" = "Drop {.arg mask}, or read with {.code mode = \"normal\"} (the
               default), which reads only the masked voxels."
      ))
    }

    out <- vector(length(file_name), mode="list")

    for (i in seq_along(file_name)) {
      fname <- file_name[i]
      if (endsWith(fname, ".gz")) {
        # Reject CIFTI, and anything else that cannot be mapped once inflated,
        # before inflating a potentially large payload.
        meta <- .read_volume_header(fname)
        meta@descriptor@data_encoding <- "raw"
        meta@data_file <- sub("\\.gz$", "", meta@data_file)
        .assert_mmap_ok(meta)
        # A fresh temporary name every time: a name derived from the input's
        # basename collided on the second call for the same file and on any
        # other file with the same basename (bold.nii.gz in two subject
        # directories, say).
        oname <- tempfile(pattern = "neuroim2-mmap-", fileext = ".nii")
        .gunzip_to(fname, oname)
        warning(paste("uncompressing gzipped file", fname, "to temporary file", oname, "for mem-mapping"))
        out[[i]] <- tryCatch(load_data(MappedNeuroVecSource(oname)),
                             error = function(e) {
                               unlink(oname)
                               stop(e)
                             })
        # The inflated copy lives as long as its mapping: remove it when the
        # handle is garbage collected, or when R exits.
        .remove_with_handle(out[[i]]@filemap, oname)
      } else {
        message("loading ", fname, " as mmaped file ")
        out[[i]] <- load_data(MappedNeuroVecSource(fname))
      }
    }
    out
  } else if (mode == "bigvec") {
    if (is.null(mask)) {
      stop("read_vec: 'bigvec' mode requires a mask")
    }
    .require_bigstatsr()

    out <- vector(length(file_name), mode="list")

    for (i  in seq_along(file_name)) {
      message("loading ", file_name[i], " as bigvec ")
      v <- load_data(NeuroVecSource(file_name[i], indices, mask))
      # v@data is time x voxels; say so, or a square matrix is transposed
      out[[i]] <- BigNeuroVec(v@data, space(v), mask,
                              volume_labels = volume_labels(v),
                              orientation = "time_x_voxels")
    }

    out
  } else if (mode == "filebacked") {
    if (!is.null(mask) || !is.null(indices)) {
      cli::cli_abort(c(
        "{.code mode = \"filebacked\"} serves every voxel and volume of the
         file and cannot apply {.arg {if (is.null(mask)) 'indices' else 'mask'}}.",
        "i" = "Drop the argument, or read with {.code mode = \"normal\"},
               which honours {.arg mask} and {.arg indices}."
      ))
    }
    lapply(file_name, function(fn) FileBackedNeuroVec(fn))
  } else {
    stop()
  }

  if (length(vecs) == 1) {
    vecs[[1]]
  } else {
    do.call(NeuroVecSeq, vecs)
  }
}



 

#' @export
#' @rdname split_clusters-methods
setMethod(f="split_clusters", signature=signature(x="NeuroVec", clusters="integer"),
          def = function(x, clusters,...) {

            if (length(clusters) != prod(dim(x)[1:3])) {
              cli::cli_abort("{.arg clusters} length ({length(clusters)}) must equal the number of spatial voxels ({prod(dim(x)[1:3])}).")
            }
            keep <- which(clusters > 0 & !is.na(clusters))
            clusters <- clusters[keep]
            if (length(clusters) == 0) {
              cli::cli_abort("{.arg clusters} contains no positive, non-NA values.")
            }

            isplit <- split(keep, clusters)

            f <- function(i) {
              series_roi(x, isplit[[i]])
            }

            ret <- deflist::deflist(f, length(isplit), names=names(isplit))
            #ret <- deferred_list(out)
            #names(ret) <- names(isplit)
            ret
          })

#' @export
#' @rdname split_clusters-methods
setMethod(f="split_clusters", signature=signature(x="NeuroVec", clusters="numeric"),
          def = function(x, clusters,...) {
            callGeneric(x, as.integer(clusters), ...)
          })


#' @export
#' @rdname split_clusters-methods
setMethod(f="split_clusters", signature=signature(x="NeuroVec", clusters="ClusteredNeuroVol"),
          def = function(x, clusters,...) {
            if (prod(dim(x)[1:3]) != length(clusters@mask)) {
              cli::cli_abort("Number of spatial voxels in {.arg x} ({prod(dim(x)[1:3])}) must equal length of {.arg clusters} mask ({length(clusters@mask)}).")
            }
            m <- which(clusters@mask > 0)
            clus <- rep(0, length(clusters@mask))
            clus[m] <- clusters@clusters
            split_clusters(x,clus)
          })

#' @rdname split_blocks-methods
#' @export
setMethod(f="split_blocks", signature=signature(x="NeuroVec", indices="factor"),
          def = function(x, indices,...) {
            if (length(indices) != dim(x)[4]) {
              cli::cli_abort("{.arg indices} length ({length(indices)}) must equal the 4th dimension of {.arg x} ({dim(x)[4]}).")
            }
            # A level with no volumes has no block: drop it, so the names
            # line up with the blocks (they did not, and naming failed).
            indices <- droplevels(indices)
            ret <- callGeneric(x, as.integer(indices))
            names(ret) <- levels(indices)
            ret
          })

#' @export
#' @rdname vectors-methods
setMethod(f="vectors", signature=signature(x="NeuroVec", subset="missing"),
          def = function(x) {
            ind <- 1:prod(dim(x)[1:3])
            f <- function(i) series(x, ind[i])
            deflist::deflist(f, length(ind))
          })

#' @export
#' @rdname vectors-methods
setMethod(f="vectors", signature=signature(x="DenseNeuroVec", subset="missing"),
          def = function(x) {
            # Extract the S4 data part once. On R-devel, doing this in the
            # deferred callback can copy the complete 4D array for every voxel.
            data <- x@.Data
            d <- dim(x)
            nels <- prod(d[1:3])
            # Voxel i's series is the strided read data[i + (t - 1) * nels].
            # Building a time x 4 index matrix per element cost 10x as much
            # (audit 2026-12-20, PERF-8). Offsets are double, so no integer
            # overflow on large images.
            off <- (seq_len(d[4]) - 1) * nels
            f <- function(i) data[i + off]
            deflist::deflist(f, nels)
          })

#' @export
#' @rdname vectors-methods
setMethod(f="vectors", signature=signature(x="NeuroVec", subset="numeric"),
          def = function(x, subset) {
            ind <- subset
            if (max(ind) > prod(dim(x)[1:3])) {
              cli::cli_abort("Max index in {.arg subset} ({max(ind)}) exceeds number of spatial voxels ({prod(dim(x)[1:3])}).")
            }
            f <- function(i) series(x, ind[i])
            deflist::deflist(f, length(ind))
          })

#' @export
#' @rdname vectors-methods
setMethod(f="vectors", signature=signature(x="NeuroVec", subset="logical"),
          def = function(x, subset) {
            if (length(subset) != prod(dim(x)[1:3])) {
              cli::cli_abort("{.arg subset} length ({length(subset)}) must equal the number of spatial voxels ({prod(dim(x)[1:3])}).")
            }
            ind <- which(subset)
            if (length(ind) == 0) {
              cli::cli_abort("{.arg subset} contains no TRUE values.")
            }
            f <- function(i) series(x, ind[i])
            deflist::deflist(f, length(ind))
          })

#' @export
#' @rdname vols-methods
setMethod(f="vols", signature=signature(x="NeuroVec", indices="numeric"),
          def = function(x, indices) {
            if (min(indices) <= 0 || max(indices) > dim(x)[4]) {
              cli::cli_abort("{.arg indices} must be in range [1, {dim(x)[4]}], got range [{min(indices)}, {max(indices)}].")
            }
            force(x)
            f <- function(i) x[[indices[i]]]
            #lis <- lapply(indices, function(i) function(i) x[[i]])
            #deferred_list(lis)
            deflist::deflist(f, length(indices))
          })

#' @export
#' @rdname vols-methods
setMethod(f="vols", signature=signature(x="NeuroVec", indices="missing"),
          def = function(x) {
            f <- function(i) x[[i]]
            #lis <- lapply(1:(dim(x)[4]), function(i) f)
            #deferred_list(lis)
            deflist::deflist(f, dim(x)[4])
          })

#' @rdname sub_vector-methods
#' @export
setMethod(f="sub_vector", signature=signature(x="NeuroVec", i="numeric"),
          def=function(x, i) {
            .check_volume_index(i, dim(x)[4])
            xs <- space(x)
            # drop = FALSE: with one volume, x[,,,i] is a 3-D array, and the
            # result was a DenseNeuroVec whose payload had no fourth dimension
            dat <- x[,,,i, drop = FALSE]

            newdim <- c(dim(x)[1:3], length(i))
            bspace <- NeuroSpace(newdim, spacing=spacing(xs), origin=origin(xs), axes(xs), trans(xs))
            out <- DenseNeuroVec(
              dat,
              bspace,
              label = x@label,
              volume_labels = .subset_volume_labels(volume_labels(x), i)
            )
            # the source header carries TR, units and sform_code to a write
            out@header <- x@header
            out
          })

#' @rdname sub_vector-methods
#' @export
setMethod(f = "sub_vector", signature = signature(x = "NeuroVec", i = "character"),
          def = function(x, i) {
            idx <- vapply(i, function(lbl) .resolve_volume_label_index(x, lbl), integer(1))
            sub_vector(x, idx)
          })



#' One volume number for `[[`: a single index in 1..n, truncated to a whole
#' number as base R does. Dense and sparse vectors used to return an all-NA
#' volume for 0 or NA and the second volume for -1, while the other classes
#' refused them.
#' @keywords internal
#' @noRd
.check_one_volume_index <- function(i, n) {
  if (length(i) != 1L) {
    cli::cli_abort("{.arg i} must be a single index, not length {length(i)}.")
  }
  .check_volume_index(i, n)
  as.integer(i)
}

#' [[
#'
#' @description
#' This function extracts a single volume from a NeuroVec object.
#'
#' @param x The NeuroVec object.
#' @param i The volume index to extract.
#'
#' @return a DenseNeuroVol object
#' @rdname extract-methods
#' @export
setMethod(f="[[", signature=signature(x="NeuroVec", i="numeric"),
          def = function(x, i) {
            i <- .check_one_volume_index(i, dim(x)[4])
            xs <- space(x)
            # Use drop=FALSE to prevent dropping dimensions
            dat <- x[,,,i, drop=FALSE]
            newdim <- dim(x)[1:3]
            dat <- array(dat, dim=newdim)
            bspace <- NeuroSpace(newdim, spacing=spacing(xs),
                                 origin=origin(xs), axes(xs), trans(xs))
            out <- DenseNeuroVol(dat, bspace)
            out@header <- x@header
            out
          })

#' @export
#' @rdname extract-methods
setMethod(f = "[[", signature = signature(x = "NeuroVec", i = "character"),
          def = function(x, i) {
            x[[.resolve_volume_label_index(x, i)]]
          })


#' @export
#' @rdname write_vec-methods
setMethod(f="write_vec",signature=signature(x="ROIVec", file_name="character", format="missing", data_type="missing"),
          def=function(x, file_name, ...) {
            callGeneric(as(x, "SparseNeuroVec"), file_name, ...)
          })


#' @export
#' @rdname write_vec-methods
setMethod(f="write_vec",signature=signature(x="NeuroVec", file_name="character", format="missing", data_type="missing"),
		def=function(x, file_name, ...) {
			write_nifti_vector(x, file_name, ...)
		})


#' @export
#' @rdname write_vec-methods
#' @param nbit set nbit compression
#' @param compression compression level 1 to 9
#' @param chunk_dim the dimensions of each chunk
setMethod(f="write_vec",signature=signature(x="NeuroVec", file_name="character", format="character", data_type="missing"),
		def=function(x, file_name, format, nbit=FALSE, compression=5, chunk_dim=c(10,10,10,dim(x)[4]), ...) {
			if (toupper(format) %in% c("NIFTI", "NIFTI1", "NIFTI-1")) {
				callGeneric(x, file_name, ...)
			} else if (toupper(format) %in% c("NIFTI2", "NIFTI-2")) {
				callGeneric(x, file_name, version = 2, ...)
			} else {
			  stop(paste("format ", format, "not supported."))
			}
		})


#' @export write_vec
#' @rdname write_vec-methods
#' @aliases write_vec,NeuroVec,character,missing,character,ANY-method
setMethod(f="write_vec",signature=signature(x="NeuroVec", file_name="character", format="missing", data_type="character"),
		def=function(x, file_name, data_type, ...) {
			write_nifti_vector(x, file_name, data_type, ...)

		})



#' @export
#' @rdname show-methods
setMethod("show", "NeuroVecSeq", function(object) {
  n <- length(object@vecs)
  show_header("NeuroVecSeq", paste(n, "vectors"))
  show_rule("Sequence")
  for (i in seq_len(min(n, 5))) {
    v <- object@vecs[[i]]
    d <- dim(v)
    show_field(paste0("  [", i, "]"), paste0(class(v)[1], " ",
               paste(d[1:3], collapse="x"), " x ", d[4], "t"))
  }
  if (n > 5) {
    cat("  ... and", n - 5, "more\n")
  }
  if (length(volume_labels(object)) > 0L) {
    show_field("Volume Labels", sum(nzchar(volume_labels(object))),
               paste0("/", dim(object)[4], " named"))
  }
})


#' @export
#' @rdname as.matrix-methods
setMethod("as.matrix", "DenseNeuroVec",
  function(x) {
    d <- dim(x)
    # A voxels-by-time matrix is the same memory with a different `dim`, so
    # reshape rather than copy. `matrix(as.array(x@.Data), ...)` duplicated the
    # whole payload -- 116 MB for a 60-volume run, and it was over half of
    # automask()'s runtime. R still copies on the first write to the result, so
    # the source object is untouched.
    m <- x@.Data
    dim(m) <- c(prod(d[1:3]), d[4])
    m
  }
)

#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "DenseNeuroVec"), function(x, ...) x@.Data)

#' @details For a \code{NeuroVec} that does not hold its data in memory
#'   (\code{MappedNeuroVec}, \code{FileBackedNeuroVec}, \code{BigNeuroVec},
#'   \code{NeuroVecSeq}, \code{ClusteredNeuroVec}), \code{as.array()} reads
#'   the whole image into a plain 4D array, zero outside any mask.
#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "NeuroVec"), function(x, ...) {
  m <- as.matrix(x)
  dim(m) <- dim(x)
  m
})

#' Convert a NeuroVec to a plain vector
#'
#' Flattens any \code{NeuroVec} to its voxel values in array order (x fastest,
#' then y, z and time), as \code{as.vector(as.array(x))} would.
#'
#' @param x A \code{NeuroVec}.
#' @param mode Coercion mode, see \code{\link[base]{as.vector}}.
#' @return A vector of length \code{prod(dim(x))}.
#' @rdname as.vector-methods
#' @export
setMethod("as.vector", signature(x = "NeuroVec"), function(x, mode = "any") {
  as.vector(as.matrix(x), mode = mode)
})

#' @rdname as.dense-methods
#' @export
setMethod(f = "as.dense", signature = signature(x = "DenseNeuroVec"),
          def = function(x) x)

#' @details \code{as.dense()} on any other \code{NeuroVec} reads the data into
#'   a \code{DenseNeuroVec} on the same space, keeping the label and volume
#'   labels.
#' @rdname as.dense-methods
#' @export
setMethod(f = "as.dense", signature = signature(x = "NeuroVec"),
          def = function(x) {
            DenseNeuroVec(as.array(x), space(x), label = x@label,
                          volume_labels = x@volume_labels)
          })

setAs(from = "NeuroVec", to = "DenseNeuroVec", def = function(from) as.dense(from))

#' @rdname mask-methods
#' @export
setMethod("mask", "DenseNeuroVec",
          function(x) {
            # Extract 3D spatial dimensions for the mask
            # drop_dim() keeps the affine; a space rebuilt from spacing and
            # origin alone is RAS and axis-aligned, which mirrors or rotates
            # the mask of any LAS or oblique image
            LogicalNeuroVol(array(TRUE, dim(x)[1:3]), drop_dim(space(x)))
          })
