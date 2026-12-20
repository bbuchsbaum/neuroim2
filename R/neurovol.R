#' @importFrom Matrix sparseVector
#' @include all_class.R
#' @include all_generic.R
NULL


#' @importFrom methods new
NULL

#' NeuroVol: 3D Neuroimaging Volume Class
#'
#' @description
#' The \code{NeuroVol} class encapsulates 3D volumetric neuroimaging data. It provides methods
#' for accessing slices, performing spatial transformations, and integrating with the spatial
#' reference provided by \code{\linkS4class{NeuroSpace}}.
#'
#' @param data A 3D array containing the volumetric data.
#' @param space An object of class \code{\linkS4class{NeuroSpace}} defining the spatial properties.
#' @param label A character string providing a label for the volume (default: "").
#' @param indices An optional vector of indices for sparse representation (default: NULL).
#'
#' @return A \code{NeuroVol} object.
#'
#' @examples
#' bspace <- NeuroSpace(c(64,64,64), spacing=c(1,1,1))
#' dat <- array(rnorm(64*64*64), c(64,64,64))
#' bvol <- NeuroVol(dat,bspace, label="test")
#' @export NeuroVol
#' @rdname NeuroVol
NeuroVol <- function(data, space,  label="", indices=NULL) {
	DenseNeuroVol(data,space, label=label, indices=indices)
}

#' Construct a DenseNeuroVol object
#'
#' Construct a \code{\linkS4class{DenseNeuroVol}} instance
#' @param data a three-dimensional \code{array}
#' @param space an instance of class \code{\linkS4class{NeuroSpace}}
#' @param label a \code{character} string
#' @param indices an optional 1-d index vector
#' @return \code{\linkS4class{DenseNeuroVol}} instance
#' @export DenseNeuroVol
#' @rdname DenseNeuroVol-class
DenseNeuroVol <- function(data, space, label="", indices=NULL) {

	if (length(dim(space)) != 3) {
		stop("DenseNeuroVol: space argument must have three dimensions")
	}

  if (is.matrix(data)) {
    if (nrow(data) == 1 || ncol(data) == 1) {
      data <- as.vector(data)
    }
  }

	if (length(data) == prod(dim(space)) && is.vector(data)) {
		dim(data) <- dim(space)
	}

	if (ndim(space) != 3) {
		stop("DenseNeuroVol: space argument must have three dimensions")
	}

	if (is.null(dim(data)) && is.null(indices)) {
		stop(sprintf("DenseNeuroVol: data has %d values but the space has %d voxels",
		             length(data), as.integer(prod(dim(space)))))
	}

	if (is.null(indices) && !.dims_match_space(data, space)) {
		stop("DenseNeuroVol: data and space argument must have equal dimensions")
	}


	if (!is.null(indices)) {
	  if (length(indices) != length(data)) {
	    cli::cli_abort("Length of {.arg indices} ({length(indices)}) must equal length of {.arg data} ({length(data)}).")
	  }
		newdat <- array(0, dim(space))
		newdat[indices] <- data
		data <- newdat
	}


	new("DenseNeuroVol", data, space=space)

}






#' SparseNeuroVol
#'
#' Construct a \code{\linkS4class{SparseNeuroVol}} instance
#' @param data a numeric vector or ROIVol
#' @param space an instance of class \code{\linkS4class{NeuroSpace}}
#' @param indices a index vector indicating the 1-d coordinates of the data values
#' @param label a \code{character} string
#' @return \code{\linkS4class{SparseNeuroVol}} instance
#' @export SparseNeuroVol
#' @import Matrix
#' @details
#' Image data is backed by \code{Matrix::sparseVector}.
#' @examples
#' data <- 1:10
#' indices <- seq(1,1000, length.out=10)
#' bspace <- NeuroSpace(c(64,64,64), spacing=c(1,1,1))
#' sparsevol <- SparseNeuroVol(data,bspace,indices=indices)
#' densevol <- NeuroVol(data,bspace,indices=indices)
#' sum(sparsevol) == sum(densevol)
#'
#' @rdname SparseNeuroVol-class
SparseNeuroVol <- function(data, space, indices=NULL, label="") {
  # Handle ROIVol input
  if (inherits(data, "ROIVol")) {
    if (is.null(indices)) {
      indices <- indices(data)
    }
    data <- as.numeric(data)
  }

  # Ensure data and indices are numeric vectors
  data <- as.numeric(data)
  indices <- as.numeric(indices)

  if (length(indices) != length(data)) {
    stop(paste("length of 'data' must equal length of 'indices'"))
  }

  if (any(indices < 1 | indices > prod(dim(space)))) {
    stop("indices must be within 1..prod(dim(space))")
  }

  # Create sparseVector with explicit class
  sv <- Matrix::sparseVector(x=data, i=indices, length=prod(dim(space)))

  new("SparseNeuroVol", data=sv, space=space)
}



#' LogicalNeuroVol
#'
#' This function constructs a \code{\linkS4class{LogicalNeuroVol}} instance.
#'
#' @param data A three-dimensional \code{array}, a 1D vector with length equal to \code{prod(dim(space))}, or a set of \code{indices} where elements are \code{TRUE}.
#' @param space An instance of class \code{\linkS4class{NeuroSpace}}.
#' @param label A \code{character} string.
#' @param indices An optional 1-d index vector.
#'
#' @return A \code{\linkS4class{LogicalNeuroVol}} instance.
#'
#' @examples
#' # Load an example brain mask
#' brain_mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Convert the brain mask to a LogicalNeuroVol
#' logical_vol <- LogicalNeuroVol(brain_mask, space(brain_mask))
#'
#' @export LogicalNeuroVol
#' @rdname LogicalNeuroVol-class
LogicalNeuroVol <- function(data, space, label="", indices=NULL) {

	if (is.null(dim(data)) && length(data) == prod(dim(space))) {
		data <- array(data, dim(space))
	} else if (is.null(dim(data)) && !is.null(indices)) {
	  newdat <- array(FALSE, dim(space))
	  newdat[indices] <- data
	  data <- newdat
	}

	if (length(dim(data)) != 3) {
		stop("LogicalNeuroVol: data argument must have three dimensions")
	}

	if (ndim(space) != 3) {
		stop("LogicalVolume: space argument must have three dimensions")
	}


	if (!is.logical(data)) {
		D <- dim(data)
		data <- as.logical(data > 0)
		dim(data) <- D
	}

	new("LogicalNeuroVol", .Data=data, space=space)
}



#' Convert DenseNeuroVol to array
#'
#' This function converts a DenseNeuroVol object to an array.
#'
#' @param from A DenseNeuroVol object.
#'
#' @return An array resulting from the conversion.
#'
#' @keywords internal
#' @name as,DenseNeuroVol,array
setAs(from="DenseNeuroVol", to="array", def=function(from) from@.Data)






#' Convert SparseNeuroVol to array
#'
#' This function converts a SparseNeuroVol object to an array object.
#'
#' @param from A SparseNeuroVol object.
#'
#' @return An array object resulting from the conversion.
#'
#' @keywords internal
#' @name SparseNeuroVol,array
setAs(from="SparseNeuroVol", to="array", def=function(from) {
  arr <- array(0, dim(from))
  idx <- from@data@i
  if (length(idx) > 0) {
    arr[idx] <- from@data@x
  }
  arr
})

#' Convert SparseNeuroVol to a base array
#'
#' Provides an `as.array` S4 method so sparse volumes can be coerced with the
#' same syntax used for dense objects.
#'
#' @param x A `SparseNeuroVol` instance.
#' @param ... Additional arguments (currently ignored).
#' @return A dense array with voxel values at their spatial locations and zeros
#'   elsewhere.
#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "SparseNeuroVol"), function(x, ...) {
  as(x, "array")
})

#' Convert a dense image to a plain base array
#'
#' The S4 slots of an object that extends \code{array} are stored as attributes
#' on that array, so the default coercion handed back the voxel data still
#' carrying \code{space}, \code{header} and \code{class}. Anyone calling
#' \code{as.array()} wants the numbers without the wrapper; these methods give
#' exactly that.
#'
#' @param x A \code{\linkS4class{DenseNeuroVol}}, \code{\linkS4class{DenseNeuroVec}}
#'   or \code{\linkS4class{NeuroSlice}}.
#' @param ... Additional arguments (currently ignored).
#' @return A base array with only a \code{dim} attribute.
#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "DenseNeuroVol"), function(x, ...) x@.Data)

#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "NeuroSlice"), function(x, ...) x@.Data)

#' Convert SparseNeuroVol to a base vector
#'
#' Supplies an `as.vector` S4 method that flattens sparse volumes to a dense
#' vector, keeping the same voxel ordering as `as.array`.
#'
#' @param x A `SparseNeuroVol` instance.
#' @param mode Optional coercion mode (see [base::as.vector]).
#' @return A vector of length `prod(dim(x))`.
#' @rdname as.vector-methods
#' @export
setMethod("as.vector", signature(x = "SparseNeuroVol"), function(x, mode = "any") {
  as.vector(as.array(x), mode = mode)
})


#' @export
#' @rdname show-methods
setMethod("show", "DenseNeuroVol", function(object) {
  d <- dim(object)
  sp <- space(object)
  show_header("DenseNeuroVol", format_mem(object))
  show_rule("Spatial")
  show_field("Dimensions", paste(d, collapse = " x "))
  show_field("Spacing", paste(round(spacing(sp), 3), collapse = " x "), " mm")
  show_field("Origin", paste(round(origin(sp), 2), collapse = ", "))
  show_field("Orientation", safe_axcodes(sp))
  show_rule("Data")
  dat <- object@.Data
  # show_range() reads the data in place; is.na() builds a full-length vector,
  # so count missing values only when there are some (PERF-12).
  show_range(dat)
  nas <- if (anyNA(dat)) sum(is.na(dat)) else 0L
  if (nas > 0) show_field("NAs", format(nas, big.mark = ","))
})



#' Convert SparseNeuroVol to numeric
#'
#' This function converts a SparseNeuroVol object to a numeric object.
#'
#' @param from A SparseNeuroVol object.
#'
#' @return A numeric object resulting from the conversion.
#' @keywords internal
#' @name SparseNeuroVol,numeric
setAs(from="SparseNeuroVol", to="numeric", def=function(from) {
  as.numeric(from@data)
})


#' Convert SparseNeuroVol to numeric
#'
#' @rdname as.numeric-methods
#' @param x the object to convert
#' @export
setMethod(f="as.numeric", signature=signature(x = "SparseNeuroVol"), def=function(x) {
  as(x, "numeric")
})



# conversion from NeuroVol to LogicalNeuroVol.
# Coerce NeuroVol to LogicalNeuroVol.
setAs(from="NeuroVol", to="LogicalNeuroVol", def=function(from) {
	LogicalNeuroVol(as.array(from), space(from))
})

# LogicalNeuroVol extends DenseNeuroVol, so for a DenseNeuroVol R's implicit
# superclass-to-subclass coercion is an exact match and wins over the method
# above: it relabelled the doubles as a mask without converting them. Register
# the conversion explicitly so dense and sparse volumes follow one rule, the
# constructor's (value > 0).
setAs(from="DenseNeuroVol", to="LogicalNeuroVol", def=function(from) {
	LogicalNeuroVol(from@.Data, space(from))
})



# conversion from NeuroVol to array.
# Coerce NeuroVol to array.
setAs(from="NeuroVol", to="array", def=function(from) from[,,])

#'
#' @importFrom utils object.size
#' @export
#' @rdname show-methods
setMethod(f="show", signature=signature("NeuroVol"),
          def=function(object) {
            d <- dim(object)
            sp <- space(object)
            class_name <- sub(".*:", "", class(object)[1])
            show_header(class_name, format_mem(object))
            show_rule("Spatial")
            show_field("Dimensions", paste(d, collapse = " x "))
            show_field("Spacing", paste(round(spacing(sp), 3), collapse = " x "), " mm")
            show_field("Origin", paste(round(origin(sp), 2), collapse = ", "))
            show_field("Orientation", safe_axcodes(sp))
            show_rule("Data")
            rng <- tryCatch(range(object, na.rm = TRUE), error = function(e) c(NA, NA))
            if (!anyNA(rng)) {
              show_field("Range", sprintf("[%.3f, %.3f]", rng[1], rng[2]))
            }
            show_field("Voxels", format(prod(d), big.mark = ","))
          })


#' @importFrom utils object.size
#' @importFrom Matrix which
#' @rdname show-methods
#' @export
setMethod(f="show", signature=signature("SparseNeuroVol"),
          def=function(object) {
            d <- dim(object)
            sp <- space(object)
            n_nonzero <- length(Matrix::which(object@data != 0))
            n_total <- prod(d)
            pct <- sprintf("%.1f%% non-zero", 100 * n_nonzero / n_total)
            show_header("SparseNeuroVol", pct)
            show_rule("Spatial")
            show_field("Dimensions", paste(d, collapse = " x "))
            show_field("Spacing", paste(round(spacing(sp), 3), collapse = " x "), " mm")
            show_field("Origin", paste(round(origin(sp), 2), collapse = ", "))
            show_field("Orientation", safe_axcodes(sp))
            show_rule("Sparse Data")
            show_field("Active", paste0(format(n_nonzero, big.mark = ","), " / ",
                       format(n_total, big.mark = ",")))
            if (n_nonzero > 0) {
              show_range(as.numeric(object))
            }
            show_field("Size", format_mem(object))
          }
)



#' @rdname load_data-methods
#' @export
setMethod(f="load_data", signature=c(x="NeuroVolSource"),
		def=function(x) {

			meta <- x@meta_info
			nels <- prod(meta@dims[1:3])

			### for brain buckets, the sub-volume is selected by element offset
			dat <- .read_data_block(meta, first = nels * (x@index - 1) + 1, n = nels)

			# Apply per-volume scaling (slope/intercept) when present
			dat <- .apply_data_scaling(dat, meta, index = x@index)

			bspace <- NeuroSpace(meta@dims[1:3], meta@spacing, meta@origin, meta@spatial_axes, trans(meta))
			# `dat` came straight from the compiled reader; adopt it in place.
			.dense_neurovol_inplace(dat, bspace, header = meta@header)

		})

#' Constructor for NeuroVolSource
#'
#' @param input the input file name
#' @param index the image subvolume index
#' @export
#' @rdname NeuroVolSource-class
#' @return a new instance of type \code{NeuroVolSource}
NeuroVolSource <- function(input, index=1) {
	stopifnot(index >= 1)
	stopifnot(is.character(input))

	if (!file.exists(input)) {
		# Complete a missing image extension, but only an exact one: globbing
		# on the prefix read sub-10_T1w.nii when asked for "sub-1".
		exts <- c(".nii", ".nii.gz", ".hdr", ".hdr.gz", ".HEAD")
		candidates <- paste0(input, exts)
		candidates <- candidates[file.exists(candidates)]
		if (length(candidates) == 1L) {
			input <- candidates
		} else if (length(candidates) > 1L) {
			cli::cli_abort(c(
				"{.path {input}} does not exist, and more than one image has that name
				 with an extension added.",
				"i" = "Candidates: {.path {candidates}}. Give the full file name."
			))
		} else {
			cli::cli_abort("File {.path {input}} does not exist.")
		}
	}

	meta_info <- .read_volume_header(input)

	if (length(meta_info@dims) < 4) {
		if (index > 1) {
			stop(sprintf("index cannot be greater than 1 for a 3D image (dimensions: %s)",
			            paste(meta_info@dims, collapse="x")))
		}
	} else if (index > meta_info@dims[4]) {
		stop(sprintf("index %d exceeds available volumes in 4D image (max: %d)",
		            index, meta_info@dims[4]))
	}

	new("NeuroVolSource", meta_info=meta_info, index=as.integer(index))
}

#' Load a single 3D image volume from a file
#'
#' @description
#' Reads exactly one 3D volume from a neuroimaging file and returns it as a
#' \code{\linkS4class{DenseNeuroVol}}. Accepts both 3D files (where only
#' \code{index = 1} is valid) and 4D files (where \code{index} selects a single
#' sub-volume along the 4th dimension).
#'
#' @param file_name Path to a single image file (NIfTI \code{.nii} or \code{.nii.gz}).
#'   A character vector of length > 1 is not supported --- use \code{\link{read_vec}}
#'   if you need to read multiple files, or call \code{read_vol} in a loop.
#' @param index Integer giving the index of the sub-volume to load. Must be \code{1}
#'   for a 3D file. For a 4D file, must satisfy \code{1 <= index <= dim(file)[4]}.
#'
#' @return A \code{\linkS4class{DenseNeuroVol}} (always 3D, always dense). The
#'   associated \code{\linkS4class{NeuroSpace}} has three spatial dimensions even
#'   when the source file is 4D.
#'
#' @seealso
#' \code{\link{read_vec}} for loading 4D data as a \code{\linkS4class{NeuroVec}},
#' \code{\link{read_image}} for automatic dimensionality-based dispatch, and
#' \code{\link{read_hyper_vec}} for 5D data.
#'
#' @examples
#' # Read the first volume from a 4D file
#' fname <- system.file("extdata", "global_mask_v4.nii", package="neuroim2")
#' x <- read_vol(fname)
#' print(dim(x))    # 3D
#' space(x)
#'
#' # Read the 3rd sub-volume from the same 4D file
#' x3 <- read_vol(fname, index = 3)
#'
#' @export read_vol
read_vol  <- function(file_name, index=1) {
	src <- NeuroVolSource(file_name, index)
	load_data(src)
}


#' @export
#' @rdname slices-methods
#' @param x A NeuroVol object
#' @return A deflist object containing functions that return 2D slices of the volume along the z-axis.
#'         The length of the deflist equals the number of slices in the z dimension.
setMethod(f="slices", signature=signature(x="NeuroVol"),
          def = function(x) {
            nslices <- dim(x)[3]
            f <- function(i) slice(x, i, 3)
            #lis <- lapply(1:nslices, function(i) f)
            #deferred_list(lis)
            deflist::deflist(f, nslices)
          })


#' @rdname extract-methods
#' @export
setMethod(f="[", signature=signature(x = "NeuroVol", i = "ROICoords", j = "missing"),
          def=function (x, i, j, k, ..., drop=TRUE) {
            callGeneric(x, i@coords)
          }
)

#' @export
#' @rdname extract-methods
setMethod(f="[", signature=signature(x = "NeuroVol", i = "ROIVol", j = "missing"),
          def=function (x, i, j, k, ..., drop=TRUE) {
            coords <- coords(i)
            idx <- grid_to_index(x, coords)
            linear_access(x, idx)
          })

# ensure DenseNeuroVol dispatches ROIVol subsetting
#' @rdname extract-methods
#' @export
setMethod(f="[", signature=signature(x = "DenseNeuroVol", i = "ROIVol", j = "missing"),
          def=function (x, i, j, k, ..., drop=TRUE) {
            coords <- coords(i)
            idx <- grid_to_index(x, coords)
            linear_access(x, idx)
          })



#' @rdname concat-methods
#' @export
setMethod(f="concat", signature=signature(x="DenseNeuroVol", y="missing"),
          def=function(x,y,...) {
            # Convert single 3D volume to 4D NeuroVec with 1 time point
            # This ensures consistent behavior - concat always returns 4D
            mat <- as.matrix(x)
            new_space <- add_dim(space(x), 1)
            DenseNeuroVec(mat, new_space)
          })


#' @note dimensions of x and y must be equal
#' @export
#' @rdname concat-methods
setMethod(f="concat", signature=signature(x="DenseNeuroVol", y="DenseNeuroVol"),
		def=function(x,y,...) {
			.concat4D(x,y,...)
		})


#' @export
#' @rdname map_values-methods
setMethod(f="map_values", signature=signature(x="NeuroVol", lookup="list"),
          def=function(x,lookup) {
            if (is.null(names(lookup))) {
              names(lookup) <- seq_along(lookup)
            }
            keys <- suppressWarnings(as.numeric(names(lookup)))
            if (any(is.na(keys))) {
              stop("map_values: list names must be numeric keys")
            }
            out <- match(as.numeric(x), keys)
            vals <- unlist(lookup, use.names = FALSE)
            outv <- vals[out]
            outv[is.na(outv)] <- 0
            NeuroVol(array(outv, dim(x)), space(x))
          })

#' @export
#' @rdname map_values-methods
setMethod(f="map_values", signature=signature(x="NeuroVol", lookup="matrix"),
          def=function(x,lookup) {
            if (ncol(lookup) != 2) {
              stop("map_values: lookup matrix must have two columns: column 1 is key, column 2 is value")
            } else if (nrow(lookup) < 1) {
              stop("map_values: lookup matrix have at least one row")
            }

            m <- match(as.vector(x), lookup[,1])
            outv <- lookup[m,2]
            outv[is.na(outv)] <- 0
            NeuroVol(array(outv, dim(x)), space(x))
          })


#' @export
#' @rdname split_fill-methods
setMethod(f="split_fill", signature=signature(x="NeuroVol", fac="factor", FUN="function"),
		def=function(x,fac,FUN) {
			stopifnot(length(x) == length(fac))
			# split(drop = TRUE) leaves empty levels out of the list while
			# unsplit() below indexes it by position in levels(fac); with an
			# unused level the two disagree and groups get each other's values.
			fac <- droplevels(fac)
			S <- split(1:length(x), fac, drop=TRUE)
			res <- map(S, function(ind) {
						X <- FUN(x[ind])
						if (length(X) == length(ind)) {
							X
						} else {
							rep(X, length(ind))
						}
			})

			ovol <- x
			ovol[1:length(x)] <- unsplit(res, fac)
			ovol

		})

#' @keywords internal
#' @noRd
fast.expand.grid <- function(seq1,seq2, constant) {
  cbind(Var1 = rep.int(seq1, length(seq2)),
        Var2 = rep.int(seq2, rep.int(length(seq1),length(seq2))),
        Var3=constant)
}

#' @export
#' @rdname slice-methods
setMethod(f="slice", signature=signature(x="NeuroVol", zlevel="numeric", along="numeric",
                                         orientation="missing"),
          def=function(x, zlevel, along, orientation) {
            stopifnot(along >= 1 && along <=3)
            stopifnot(zlevel >= 1 && zlevel <= dim(x)[along])

            imslice <- switch(as.character(along),
                              "1"=x[zlevel,,],
                              "2"=x[,zlevel,],
                              "3"=x[,,zlevel])

            NeuroSlice(imslice, drop_dim(space(x), along))


          })

#' @export
#' @rdname slice-methods
setMethod(f="slice", signature=signature(x="NeuroVol", zlevel="numeric", along="NeuroSpace",
                                         orientation="AxisSet3D"),
          def=function(x, zlevel, along, orientation) {


            xdim <- dim_of(along, orientation@i)
            ydim <- dim_of(along, orientation@j)
            zdim <- dim_of(along, orientation@k)


            stopifnot(zlevel >= 1 && zlevel <= zdim)

            vox <- as.matrix(fast.expand.grid(seq(1,xdim), seq(1,ydim), zlevel))

            gg <- grid_to_grid(along, vox)

            imslice <- x[gg]

            NeuroSlice(matrix(imslice, xdim,ydim), drop_dim(along,which_dim(along, orientation@k)))


          })


#' @title Convert NeuroVol to a mask
#' @description This method converts a NeuroVol object to a mask by setting all positive values to TRUE and all non-positive values to FALSE.
#' @param x A NeuroVol object to convert to a mask.
#' @param indices A missing argument; not used in this method.
#' @return A LogicalNeuroVol object representing the mask created from the input NeuroVol.
#' @export
#' @rdname as.mask-methods
setMethod(f="as.mask", signature=signature(x="NeuroVol", indices="missing"),
          def=function(x) {
            LogicalNeuroVol(x > 0, space(x))
          })

#' @title Convert NeuroVol to a mask with specified indices
#' @description This method converts a NeuroVol object to a mask by setting the specified indices to TRUE and the remaining elements to FALSE.
#' @param x A NeuroVol object to convert to a mask.
#' @param indices A numeric vector containing the indices of the input NeuroVol that should be set to TRUE in the resulting mask.
#' @return A LogicalNeuroVol object representing the mask created from the input NeuroVol with specified indices.
#' @export
#' @rdname as.mask-methods
setMethod(f="as.mask", signature=signature(x="NeuroVol", indices="numeric"),
          def=function(x, indices) {
            M <- array(0, dim(x))
            M[indices] <- 1
            LogicalNeuroVol(M, space(x))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "NeuroVol", mask = "ANY"),
          function(x, mask) {
            mask_vol <- .coerce_spatial_mask(mask, space(x))
            out <- as.array(x)
            out[!as.array(mask_vol)] <- 0
            DenseNeuroVol(out, space(x))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "LogicalNeuroVol", mask = "ANY"),
          function(x, mask) {
            mask_vol <- .coerce_spatial_mask(mask, space(x))
            LogicalNeuroVol(as.array(x) & as.array(mask_vol), space(x))
          })

#' @rdname apply_mask-methods
#' @export
setMethod("apply_mask", signature(x = "SparseNeuroVol", mask = "ANY"),
          function(x, mask) {
            mask_vol <- .coerce_spatial_mask(mask, space(x))
            idx <- x@data@i
            keep <- as.vector(as.array(mask_vol))[idx]
            SparseNeuroVol(data = x@data@x[keep], space = space(x), indices = idx[keep])
          })

#' @rdname clip_level-methods
#' @export
setMethod("clip_level", signature(x = "NeuroVol"),
          function(x, mfrac = 0.5, gradual = FALSE, representative = "median") {
            arr <- as.array(x)

            if (isTRUE(gradual)) {
              DenseNeuroVol(.afni_gradual_clip_array(arr, mfrac = mfrac), space(x))
            } else {
              .afni_clip_level_numeric(arr, mfrac = mfrac)
            }
          })

#' @rdname automask-methods
#' @export
setMethod("automask", signature(x = "NeuroVol"),
          function(x,
                   mfrac = 0.5,
                   gradual = TRUE,
                   representative = "mean_abs",
                   peels = 1L,
                   peel_threshold = 17L,
                   connect = c("26-connect", "18-connect", "6-connect")) {
            mask_arr <- .automask_array(
              abs(as.array(x)),
              mfrac = mfrac,
              gradual = gradual,
              peels = peels,
              peel_threshold = peel_threshold,
              connect = connect
            )

            LogicalNeuroVol(mask_arr, space(x))
          })


#' @export
#' @rdname coord_to_grid-methods
setMethod(f="coord_to_grid", signature=signature(x="NeuroVol", coords="matrix"),
          def=function(x, coords) {
            callGeneric(space(x), coords)
          })

#' @export
#' @rdname coord_to_grid-methods
setMethod(f="coord_to_grid", signature=signature(x="NeuroVol", coords="numeric"),
          def=function(x, coords) {
            coords <- matrix(coords, nrow=1)
            callGeneric(x, coords)
          })


# Local maxima of a component: the voxels kept as peaks by conn_comp().
#
# Two things were wrong with what this did before, and both were invisible from
# the outside because the second one hid the first.
#
# It read the neighbour distances from `dbscan::kNN()`'s `$distances`. That
# component is called `dist`, and `$` does not partially match a name longer
# than the one it is looking for, so the lookup returned NULL, `NULL[, 2]`
# returned NULL, `NULL < mindist & ...` was logical(0), and `any(pruneSet)` was
# therefore always FALSE. Nothing was ever pruned: `conn_comp()`'s
# `local_maxima` table listed every in-mask voxel -- 25,538 rows for 12
# components on a 3 mm map, 25,527 of them from a single component and every one
# of them a voxel away from the next -- whatever `local_maxima_dist` was set to.
#
# Underneath that, the rule itself did not deliver the minimum distance it
# promises. It compared each point only against its single nearest neighbour, so
# with `mindist = 15` three points at 0, 5 and 12 mm valued 5, 1 and 9 keep the
# 5 and the 9: the 5 survives because its *nearest* neighbour is the 1, and the
# result is two "local maxima" twelve millimetres apart. "The nearest neighbour"
# is not well defined here either -- on a voxel grid more than half of all
# points have several neighbours at exactly the same distance, and which one
# came back depended on the kd-tree's traversal order.
#
# The rule now is the one `local_maxima_dist` describes: keep a point when no
# other point within `mindist` has a larger value. It is deterministic, it holds
# the minimum distance by construction, and it needs a single pass.
#' @keywords internal
#' @noRd
.pruneCoords <- function(coord.set, vals, mindist = 10) {
	n <- NROW(coord.set)
	if (n <= 1L) {
		return(seq_len(n))
	}
	prune_local_maxima_cpp(as.matrix(coord.set), as.numeric(vals), mindist)
}



#' @title Create a patch set from a NeuroVol object
#' @description This function creates a patch set from a NeuroVol object given specified dimensions
#' @return A deferred list of patches.
#' @param x a NeuroVol object
#' @param dims the dimensions of the patch
#' @param ... additional args
#' @export
#' @rdname patch_set-methods
setMethod(f="patch_set", signature=signature(x="NeuroVol",
                                             dims="numeric",
                                             mask="missing"),
          def=function(x, dims, ...) {
            mask <- LogicalNeuroVol(array(1, dim(x)), space=space(x))
            callGeneric(x, dims, mask)
          })


#' @title Create a patch set from a NeuroVol object
#' @description This function creates a patch set from a NeuroVol object given specified dimensions and a mask.
#' @return A deferred list of patches.
#' @param x a NeuroVol object
#' @param dims the dimensions of the patch
#' @param mask the mask defining the valid patch centers
#' @param ... additional args
#' @export
#' @rdname patch_set-methods
setMethod(f="patch_set", signature=signature(x="NeuroVol",
                                            dims="numeric",
                                            mask="LogicalNeuroVol"),
          def=function(x, dims, mask, ...) {
            if (!all(dims > 0)) {
              stop("all 'dims' must be greater than zero")
            }

            if (!all(dims %% 2 == 1)) {
              stop("all 'dims' must be odd numbers")
            }

            # Offsets -h..h about the centre voxel (dims are odd). These were
            # wrapped in a second seq(), which is seq_along() on a vector and
            # turned -1:1 into 1:3, shifting every patch off its centre.
            half <- as.integer(dims) %/% 2L
            template <- as.matrix(expand.grid
                                    (x=seq(-half[1], half[1]),
                                    y=seq(-half[2], half[2]),
                                    z=seq(-half[3], half[3])))

            xdim <- dim(x)
            grid <- index_to_grid(mask, which(mask>0))

            f <- function(i) {
              g <- grid[i,]
              m <- t(t(template) + g)
              m[,1] <- pmax(pmin(m[,1], xdim[1]), 1)
              m[,2] <- pmax(pmin(m[,2], xdim[2]), 1)
              m[,3] <- pmax(pmin(m[,3], xdim[3]), 1)
              ret <- x[m]
              attr(ret, "idx") <- grid_to_index(x, m)
              ret

            }

            patches <- deflist::deflist(f, nrow(grid))
            patches
            #patches <- deferred_list(lapply(1:nrow(grid), function(i) f))

          })


#' @rdname values-methods
#' @export
setMethod(f="values", signature=signature(x="DenseNeuroVol"),
          def=function(x) {
            x@.Data
          })

#' @rdname values-methods
#' @export
setMethod(f="values", signature=signature(x="SparseNeuroVol"),
          def=function(x) {
            as.vector(x@data)
          })

#' apply a kernel function to a \code{\linkS4class{NeuroVol}}
#'
#' @rdname map-methods
#' @param mask restrict application of kernel to masked area
#' @export
setMethod(f="mapf", signature=signature(x="NeuroVol", m="Kernel"),
          def=function(x, m, mask=NULL) {
            ovol <- array(0, dim(x))
            hwidth <- map_dbl(m@width, function(d) ceiling(d/2 -1)) + 1
            dims <- dim(x)

            if (!is.null(mask)) {
              if (!isTRUE(all.equal(dim(mask), dim(ovol)))) {
                stop("mask must have same dimensions as input volume")
              }
              grid <- index_to_grid(mask, which(mask != 0))
            } else {
              grid <- as.matrix(expand.grid(i=hwidth[1]:(dims[1] - hwidth[1]),
                                            j=hwidth[2]:(dims[2] - hwidth[2]),
                                            k=hwidth[3]:(dims[3] - hwidth[3])))
            }

            kern_vox <- m@voxels
            wts <- m@weights

            # A kernel tap is a fixed coordinate offset, so in linear index
            # terms it is a fixed *scalar* offset -- the same translate-a-
            # template trick the spherical ROI builders use. That turns the
            # convolution into one vectorised pass per tap (a few dozen) rather
            # than a scalar R iteration per centre (up to a million).
            # as.numeric: `grid` and `dim(x)` are both integer, so an
            # all-integer product overflows to NA past 2^31 voxels.
            slice <- as.numeric(dims[1]) * dims[2]
            centre_lin <- grid[,1] + (grid[,2] - 1) * as.numeric(dims[1]) +
                          (grid[,3] - 1) * slice
            tap_lin <- kern_vox[,1] + kern_vox[,2] * as.numeric(dims[1]) +
                       kern_vox[,3] * slice

            # Taps that fall outside the volume contribute nothing. The old
            # per-centre `x[cbind(ii, jj, kk)]` gather could not express that:
            # a coordinate past the far face raised "subscript out of bounds",
            # and one before the near face silently returned a *shorter* vector
            # that then recycled against the weights, giving a wrong number with
            # only a recycling warning. Out-of-volume taps are now skipped.
            #
            # Every interior result is unchanged. Two cases are not interior and
            # do change: a `mask` reaching within the kernel's radius of a face,
            # and -- less obviously -- an unmasked volume thinner than twice the
            # kernel half-width, because `hwidth:(dims - hwidth)` counts
            # *backwards* when `dims < 2 * hwidth` and so yields centres inside
            # the margin rather than none. On a 10 x 3 x 10 slab with a 3x3x3
            # kernel the j range is `2:1`. Those centres previously recycled;
            # they now get the clipped convolution.
            xdata <- as.vector(as.array(x))
            res <- numeric(nrow(grid))

            # Whether a tap can leave the volume at all is decided by the
            # extreme centres, so test that per tap with three scalar
            # comparisons and only fall back to a per-centre test when the tap
            # actually straddles a face. Unmasked centres are held clear of the
            # border, so that fallback never runs for them.
            #
            # An empty mask leaves nothing to convolve; min()/max() below would
            # warn on the empty grid.
            if (nrow(grid) == 0L) {
              return(NeuroVol(ovol, space(x)))
            }
            lo <- c(min(grid[,1]), min(grid[,2]), min(grid[,3]))
            hi <- c(max(grid[,1]), max(grid[,2]), max(grid[,3]))

            for (t in seq_along(tap_lin)) {
              off <- kern_vox[t,]
              if (all(lo + off >= 1L) && all(hi + off <= dims[1:3])) {
                res <- res + wts[t] * xdata[centre_lin + tap_lin[t]]
              } else {
                ii <- grid[,1] + off[1]; jj <- grid[,2] + off[2]
                kk <- grid[,3] + off[3]
                ok <- ii >= 1L & ii <= dims[1] & jj >= 1L & jj <= dims[2] &
                      kk >= 1L & kk <= dims[3]
                if (any(ok)) {
                  res[ok] <- res[ok] + wts[t] * xdata[centre_lin[ok] + tap_lin[t]]
                }
              }
            }

            ovol[grid] <- res
            NeuroVol(ovol, space(x))
          })


#' @export
#' @rdname show-methods
setMethod("show", "Kernel", function(object) {
  show_header("Kernel", paste(dim(object@weights), collapse = " x "))
  show_field("Widths", paste(object@width, collapse = " x "))
  show_field("Voxels", prod(dim(object@weights)))
  show_field("Sum", round(sum(object@weights), 4))
})




#' Find connected components in NeuroVol
#'
#' @export
#' @importFrom purrr map_int
#' @param threshold threshold defining lower intensity bound for image mask
#' @param cluster_table return cluster_table
#' @param local_maxima return table of local maxima
#' @param local_maxima_dist Minimum distance, in the units of \code{spacing(x)},
#'   between reported local maxima. A voxel is reported when no other voxel of
#'   its component within this distance has a larger value, so the maxima of a
#'   component are at least \code{local_maxima_dist} apart. Default 15.
#' @rdname conn_comp-methods
setMethod(f="conn_comp", signature=signature(x="NeuroVol"),
	def=function(x, threshold=0, cluster_table=TRUE, local_maxima=TRUE, local_maxima_dist=15,...) {
		mask <- (x > threshold)
		stopifnot(any(mask))

		comps <- conn_comp_3D(mask,...)

		# Keep the voxel coordinates and values as matrices/vectors alongside the
		# data frames the result exposes. Everything below used to re-derive them
		# per component with as.matrix(loc), which was the largest remaining cost
		# once the labelling itself was compiled.
		lin_idx <- which(mask > 0)
		gridm <- index_to_grid(mask, lin_idx)
		colnames(gridm) <- c("x", "y", "z")
		cid <- comps$index[lin_idx]
		vals_in <- x[lin_idx]

		rows <- split(seq_along(cid), cid)
		# One data frame per component, assembled from column slices rather than
		# by subsetting a data frame. `grid[r, , drop = FALSE]` re-dispatches
		# `[.data.frame` and rebuilds the row names for every component, which at
		# 4,989 components cost 0.39 s against 0.03 s for the labelling itself.
		# The pieces below are what that call produces: same column types, same
		# integer row names (the positions selected), same order.
		gx <- gridm[, 1L]; gy <- gridm[, 2L]; gz <- gridm[, 3L]
		locations <- lapply(rows, function(r)
			structure(list(x = gx[r], y = gy[r], z = gz[r]),
			          class = "data.frame", row.names = r))

		ret <- list(index=ClusteredNeuroVol(mask, clusters=cid), size=NeuroVol(comps$size, space(x)), voxels=locations)

		if (cluster_table) {
			# One grouped arg-max instead of a which.max per component. Ordering by
			# (component, decreasing value) and taking the first row of each group
			# picks the same voxel which.max would, including its tie-break on the
			# first occurrence. `vals_in` cannot contain NA: a voxel with an NA
			# value fails `x > threshold` and is not in the mask.
			o <- order(cid, -vals_in)
			sel <- o[!duplicated(cid[o])]
			maxima <- gridm[sel, , drop = FALSE]
			N <- comps$size[lin_idx[sel]]
			Area <- N * prod(spacing(x))
			maxvals <- vals_in[sel]
			# as.vector() strips the dimnames a matrix column carries: with a
			# single cluster `maxima[, 1]` comes back named "x", and data.frame()
			# would turn that into a character row name where it used to be 1.
			ret$cluster_table <- data.frame(index=1:NROW(maxima),
			                                x=as.vector(maxima[,1]),
			                                y=as.vector(maxima[,2]),
			                                z=as.vector(maxima[,3]),
			                                N=N, Area=Area, value=maxvals)
		}

		if (local_maxima) {
			# Scale to millimetres once for the whole mask rather than per component.
			sp <- spacing(x)
			gridw <- gridm * rep(sp, each = nrow(gridm))

			# A one-voxel component is its own maximum, so it skips the call and
			# the coordinate subsetting behind it -- at 4,989 components more than
			# half are single voxels. The kept positions are collected as one
			# integer vector and indexed once, which also replaces a
			# do.call(rbind, .) over thousands of one- and two-row matrices.
			keep <- lapply(rows, function(r) {
				if (length(r) == 1L) r
				else r[.pruneCoords(gridw[r, , drop=FALSE], vals_in[r], mindist=local_maxima_dist)]
			})
			sel <- unlist(keep, use.names = FALSE)
			# vals_in[sel] is x at those voxels: `sel` indexes into the in-mask
			# voxels, whose values vals_in already holds.
			loc.max <- cbind(rep(seq_along(keep), lengths(keep)),
			                 gridm[sel, , drop=FALSE], vals_in[sel])

			row.names(loc.max) <- 1:NROW(loc.max)
			colnames(loc.max) <- c("index", "x", "y", "z", "value")
			ret$local_maxima <- loc.max
		}

		ret


	})




### TODO when the source voulme is an AFNI BRIK the output file does not preserve orientation
### e.g. write_vol(x, space(BRIK), ...)
### if BRIK was RAI, output NIFTI file reverts to LPI


#' @export
#' @rdname write_vol-methods
setMethod(f="write_vol",signature=signature(x="NeuroVol", file_name="character", format="missing", data_type="missing"),
		def=function(x, file_name, ...) {
			write_nifti_volume(x, file_name, ...)
		})


#' @export
#' @rdname write_vol-methods
setMethod(f="write_vol",signature=signature(x="ClusteredNeuroVol", file_name="character", format="missing", data_type="missing"),
          def=function(x, file_name, ...) {
            callGeneric(as(x, "DenseNeuroVol"), file_name, ...)
          })




#' @export
#' @rdname write_vol-methods
setMethod(f="write_vol",signature=signature(x="NeuroVol", file_name="character", format="character", data_type="missing"),
		def=function(x, file_name, format, ...) {
			if (toupper(format) %in% c("NIFTI", "NIFTI1", "NIFTI-1")) {
				callGeneric(x, file_name, ...)
			} else if (toupper(format) %in% c("NIFTI2", "NIFTI-2")) {
				callGeneric(x, file_name, version = 2, ...)
			} else {
				stop(paste("sorry, cannot write format: ", format))
			}
		})


#' @export
#' @rdname write_vol-methods
setMethod(f="write_vol",signature=signature(x="ROIVol", file_name="character", format="character", data_type="missing"),
          def=function(x, file_name, format, ...) {
            if (toupper(format) %in% c("NIFTI", "NIFTI1", "NIFTI-1")) {
              callGeneric(as.dense(x), file_name, ...)
            } else if (toupper(format) %in% c("NIFTI2", "NIFTI-2")) {
              callGeneric(as.dense(x), file_name, version = 2, ...)
            } else {
              stop(paste("sorry, cannot write format: ", format))
            }
          })



#' @export write_vol
#' @rdname write_vol-methods
setMethod(f="write_vol",signature=signature(x="NeuroVol", file_name="character", format="missing", data_type="character"),
		def=function(x, file_name, data_type, ...) {
			write_nifti_volume(x, file_name, data_type, ...)

		})

#' as.logical
#'
#' Convert NeuroVol to \code{\linkS4class{LogicalNeuroVol}}
#'
#' the image values will be converted to using R base function \code{as.logical} and wrapped in \code{LogicalNeuroVol}
#'
#' @param x the object
#' @return an instance of \code{\linkS4class{LogicalNeuroVol}}
#' @rdname as.logical-methods
#' @export
setMethod(f="as.logical", signature=signature(x = "NeuroVol"), def=function(x) {
			vals <- as.logical(as.vector(x))
			LogicalNeuroVol(vals, space(x))
})

#' @rdname as.sparse-methods
#' @export
setMethod(f="as.sparse", signature=signature(x="DenseNeuroVol", mask="LogicalNeuroVol"),
          def=function(x, mask) {
            if (!all(dim(x) == dim(mask))) {
              cli::cli_abort("Dimensions of {.arg x} ({.val {dim(x)}}) must match dimensions of {.arg mask} ({.val {dim(mask)}}).")
            }
            if (!all(spacing(x) == spacing(mask))) {
              cli::cli_abort("Spacing of {.arg x} and {.arg mask} must be identical.")
            }
            dat <- x[mask]
            bvec <- SparseNeuroVol(data=dat, space=space(x),indices=which(mask>0))

})


#' @rdname partition-methods
setMethod("partition", signature=signature(x="LogicalNeuroVol", k="integer"),
          def=function(x,k) {
            if (k <= 1) {
              cli::cli_abort("{.arg k} must be > 1, not {.val {k}}.")
            }
            idx <- which(x != 0)
            cds <- index_to_coord(x,idx)
            kres <- kmeans(cds, centers=k, iter.max=200)
            ClusteredNeuroVol(x, kres$cluster)
          })

#' @rdname partition-methods
setMethod("partition", signature=signature(x="LogicalNeuroVol", k="numeric"),
          def=function(x,k) {
            callGeneric(x, as.integer(k))
          })

#' @rdname partition-methods
setMethod("partition", signature=signature(x="DenseNeuroVol", k="numeric"),
          def=function(x,k) {
            callGeneric(as.logical(x), as.integer(k))
          })

#' @rdname as.sparse-methods
#' @export
setMethod(f="as.sparse", signature=signature(x="DenseNeuroVol", mask="numeric"),
          def=function(x, mask) {
            m <- as.integer(mask)
            bvol <- SparseNeuroVol(x[m], space(x), indices=m)
            bvol
          })


#' Coerce SparseNeuroVol to DenseNeuroVol
#'
#' Convert a sparse volumetric image to a dense representation with the same
#' spatial geometry. Non-zero values stored in the sparse vector are placed at
#' their corresponding linear indices in the dense array; all other voxels are 0.
#'
#' @rdname as.dense-methods
#' @param x A SparseNeuroVol to densify
#' @return A DenseNeuroVol with identical spatial dimensions and values expanded
#'   from the sparse representation.
#' @export
setMethod(f = "as.dense", signature = signature(x = "SparseNeuroVol"),
          def = function(x) {
            d <- dim(x)
            arr <- array(0, d)
            idx <- x@data@i
            if (length(idx) > 0) {
              arr[idx] <- x@data@x
            }
            DenseNeuroVol(arr, space(x))
          })

#' @rdname as.dense-methods
#' @description Identity method: returns a \code{DenseNeuroVol} (or subclass such
#'   as \code{LogicalNeuroVol}) unchanged.
#' @export
setMethod(f = "as.dense", signature = signature(x = "DenseNeuroVol"),
          def = function(x) x)




#' @rdname linear_access-methods
#' @export
setMethod(f="linear_access", signature=signature(x = "SparseNeuroVol", i = "numeric"),
          def=function (x, i) {
            x@data[as.numeric(i)]
          })




#' @rdname extract-methods
#' @export
setMethod(f="[", signature=signature(x = "SparseNeuroVol", i = "numeric", j = "numeric", drop="ANY"),
          def=function (x, i, j, k, ..., drop=TRUE) {
            if (missing(k)) {
              k <- seq(1, dim(x)[3])
            }
            # as the dense volume and base arrays do: a subscript past a
            # dimension is an error, not the voxel the arithmetic wraps to
            validate_indices(dim(x), list(i, j, k), c("i", "j", "k"))

            nel <- length(i) * length(j) * length(k)
            mind <- cbind(rep(i, length.out=nel), rep(j, each=length(i)), rep(k, each=length(i) * length(j)))

            ind <- grid_to_index(x, mind)
            dat <- x@data[as.numeric(ind)]
            array(dat, c(length(i), length(j), length(k)))

          })





#' Plot a NeuroVol
#'
#' Display slices of a \code{\linkS4class{NeuroVol}} as a faceted montage.
#'
#' When a second volume \code{y} is supplied it is treated as an overlay
#' (e.g.\ a statistical map) composited on top of \code{x} with
#' adjustable transparency.  This delegates to \code{\link{plot_overlay}}.
#'
#' @name plot,NeuroVol-method
#' @aliases plot,NeuroVol,missing-method plot,NeuroVol,NeuroVol-method
#' @rdname plot-methods
#' @param x the background volume to display.
#' @param y optional overlay volume (same dimensions as \code{x}).
#'   When supplied, the plot is rendered as a background + overlay composite.
#' @param cmap palette name or hex-color vector for the background
#'   (default \code{"grays"}).  See \code{\link{resolve_cmap}}.
#' @param zlevels integer slice indices to display.
#'   Default: 9 evenly-spaced slices (3 \eqn{\times}{x} 3 grid).
#' @param along native voxel-grid axis along which to slice. For canonically
#'   ordered images, 1 = sagittal, 2 = coronal, and 3 = axial (the default).
#'   Display orientation is inferred from the image affine.
#' @param irange numeric length-2 intensity range for the color scale.
#' @param thresh a 2-element vector indicating the lower and upper
#'   transparency thresholds.
#' @param alpha opacity for the background layer (0--1).
#' @param ov_cmap overlay palette; \code{NULL} (default) chooses a two-sided
#'   palette for signed maps and a sequential one otherwise.
#' @param ov_alpha overlay opacity (default 0.5).
#' @param ov_thresh overlay threshold; values with
#'   \eqn{|v| < } \code{ov_thresh} become transparent (default 0).
#' @param legend logical; show the colour bar?
#' @seealso \code{\link{as.raster}}
#' @importFrom graphics plot
#' @examples
#'
#' dat <- matrix(rnorm(100*100), 100, 100)
#' slice <- NeuroSlice(dat, NeuroSpace(c(100,100)))
#' \donttest{
#' plot(slice)
#' }
#' @export
setMethod("plot", signature=signature(x="NeuroVol", y="missing"),
          def=function(x, y,
                       cmap="grays",
                       zlevels=NULL,
                       along=3L,
                       irange=range(x, na.rm=TRUE),
                       thresh=c(0,0),
                       alpha=1,
                       legend=TRUE) {

            if (!requireNamespace("ggplot2", quietly = TRUE)) {
              stop("Package \"ggplot2\" needed for this function to work. Please install it.",
                   call. = FALSE)
            }

            along <- as.integer(along)
            if (length(along) != 1L || is.na(along) || along < 1L || along > 3L) {
              stop("`along` must be one of 1, 2, or 3.", call. = FALSE)
            }
            if (is.null(zlevels)) {
              zlevels <- unique(round(seq(1, dim(x)[along], length.out=9)))
            }
            panel_args <- validate_slice_panel_args(zlevels, along, dim(x), 3L)
            zlevels <- panel_args$zlevels
            along <- panel_args$along
            colors <- resolve_cmap(cmap)
            slice_axis <- c("x", "y", "z")[[along]]

            df1 <- do.call(rbind, purrr::map(zlevels, function(i) {
              oriented <- orient_volume_slice_for_raster(x, i, along = along)
              df <- oriented_raster_df(oriented)

              if (diff(thresh) > 0) {
                df$value[df$value >= thresh[1] & df$value <= thresh[2]] <- NA_real_
              }
              df$z <- i
              df
            }))

            {y_coord = value = NULL} # to appease R CMD check

            p <- ggplot2::ggplot(df1, ggplot2::aes(x = x, y = y, fill = value)) +
              ggplot2::geom_raster(alpha = alpha) +
              ggplot2::scale_fill_gradientn(colours = colors,
                                           limits = irange,
                                           guide = if (legend) ggplot2::guide_colourbar(barheight = grid::unit(3, "cm")) else "none",
                                           na.value = "transparent") +
              ggplot2::facet_wrap(~ z, ncol = 3L,
                                 labeller = ggplot2::labeller(
                                   z = function(z) paste(slice_axis, "=", z))) +
              ggplot2::coord_fixed() +
              theme_neuro()

            p
          })

#' @rdname plot-methods
#' @export
setMethod("plot", signature=signature(x="NeuroVol", y="NeuroVol"),
          def=function(x, y,
                       cmap="grays",
                       zlevels=NULL,
                       along=3L,
                       ov_cmap=NULL,
                       ov_alpha=0.5,
                       ov_thresh=0) {
            .require_patchwork(paste(
              "{.code plot(x, y)} draws an assembled figure; call",
              "{.code plot_overlay(x, y, assemble = FALSE)} for the slices as a",
              "list of ggplot panels."))
            plot_overlay(bgvol = x, overlay = y,
                         zlevels = zlevels, along = along,
                         bg_cmap = cmap, ov_cmap = ov_cmap,
                         ov_alpha = ov_alpha, ov_thresh = ov_thresh,
                         ncol = 3L)
          })

#' @rdname mask-methods
#' @export
setMethod("mask", "DenseNeuroVol",
          function(x) {
            LogicalNeuroVol(array(TRUE, dim(x)), space(x))
          })

#' @rdname mask-methods
#' @export
setMethod("mask", "LogicalNeuroVol",
          function(x) {
            # When a LogicalNeuroVol is used as data (not as a mask),
            # return a filled mask indicating all voxels are valid
            LogicalNeuroVol(array(TRUE, dim(x)), space(x))
          })
# Coerce DenseNeuroVol to matrix.
setAs(from="DenseNeuroVol", to="matrix", function(from) {
  arr <- from@.Data
  if (length(dim(arr)) != 3) {
    stop("DenseNeuroVol data must be 3D")
  }
  d123 <- prod(dim(arr)[1:3])
  mat <- matrix(arr, nrow = d123, ncol = 1)
  mat
})
