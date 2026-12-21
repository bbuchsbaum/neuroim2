#' @include all_class.R
NULL
#' @include all_generic.R
NULL



#' SparseNeuroVecSource
#'
#' Constructs a SparseNeuroVecSource object
#'
#' @param meta_info an object of class \code{\linkS4class{MetaInfo}}
#' @param indices an optional vector of 1D indices the subset of volumes to load
#' @param mask a logical 3D \code{array},  a logical 1D \code{vector} or a \code{LogicalNeuroVol}
#' @return A \code{SparseNeuroVecSource} object
#' @keywords internal
#' @noRd
SparseNeuroVecSource <- function(meta_info, indices=NULL, mask) {

  # Input validation
  if (length(dim(meta_info)) < 3) {
    cli::cli_abort("{.arg meta_info} must have at least 3 dimensions, not {length(dim(meta_info))}.")
  }

  indices <- if(is.null(indices)) seq(1, dim(meta_info)[4]) else indices
  if (!all(indices >= 1 & indices <= dim(meta_info)[4])) {
    cli::cli_abort("{.arg indices} must be within valid range [1, {dim(meta_info)[4]}].")
  }

	D <- dim(meta_info)[1:3]

  if (!inherits(mask, "LogicalNeuroVol")) {
    mask_arr <- normalize_mask(mask, D)
    # pass the header affine: without it the mask space is RAS and
    # axis-aligned, whatever the orientation of the image
    mspace <- NeuroSpace(dim(mask_arr), meta_info@spacing, meta_info@origin,
                         meta_info@spatial_axes, trans(meta_info))
    mask <- LogicalNeuroVol(mask_arr, mspace)
  }

	if (!all(dim(mask) == D)) {
	  cli::cli_abort("Mask dimensions {.val {dim(mask)}} must match data dimensions {.val {D}}.")
	}

	new("SparseNeuroVecSource", meta_info=meta_info, indices=indices, mask=mask)
}

#' @noRd
prep_sparsenvec <- function(data, space, mask, orientation = "auto") {
  if (!inherits(mask, "LogicalNeuroVol")) {
    mspace <- NeuroSpace(dim(space)[1:3],
                         spacing(space),
                         origin(space),
                         axes(space),
                         trans(space))
    mask <- LogicalNeuroVol(as.logical(mask), mspace)
  }

  cardinality <- sum(mask)

  if (is.matrix(data)) {
    Nind <- sum(mask == TRUE)
    if (orientation != "auto") {
      # Normalize to the internal [time x voxels] store.
      if (orientation == "voxels_x_time") {
        data <- t(data)
      }
      if (ncol(data) != Nind) {
        cli::cli_abort(c(
          "Explicit matrix {.arg orientation} does not match mask cardinality.",
          "x" = "After applying {.val {orientation}}, expected {Nind} voxel columns, got {ncol(data)}."
        ))
      }
    } else if (nrow(data) == Nind && ncol(data) == Nind) {
      # Square matrices are ambiguous under auto; keep the historic
      # voxels-by-time convention and surface the choice.
      cli::cli_warn(c(
        "Matrix is square ({Nind} x {Nind}); assuming {.val voxels_x_time}.",
        "i" = "Pass {.code orientation = \"time_x_voxels\"} for a square {.fn series} result, or {.code orientation = \"voxels_x_time\"} to silence this warning."
      ))
      data <- t(data)
    } else if (nrow(data) == Nind) {
      data <- t(data)
      if (ncol(data) != cardinality) {
        cli::cli_abort("Data matrix columns ({ncol(data)}) must match cardinality of {.arg mask} ({cardinality}).")
      }
    } else if (ncol(data) == Nind) {
      if (ncol(data) != cardinality) {
        cli::cli_abort("Data matrix columns ({ncol(data)}) must match cardinality of {.arg mask} ({cardinality}).")
      }
    } else {
      stop(sprintf("Matrix dimensions %s do not match mask cardinality %d",
                   paste(dim(data), collapse=" x "), Nind))
    }
    D4 <- dim(data)[1]
  } else if (length(dim(data)) == 4) {
    dims <- dim(data)
    mask_idx <- which(mask@.Data)
    if (!isS4(data) && (is.double(data) || is.integer(data) || is.logical(data))) {
      # One gather on the voxels x time view. Copying each volume out, then
      # flattening and indexing it, made three full-volume temporaries per
      # time point (audit 2026-12-20, PERF-7). Stored as double, as before.
      dim(data) <- c(prod(dims[1:3]), dims[4])
      data_mat <- t(data[mask_idx, , drop = FALSE])
      storage.mode(data_mat) <- "double"
    } else {
      data_mat <- matrix(0, nrow = dims[4], ncol = length(mask_idx))
      for (t in seq_len(dims[4])) {
        data_mat[t, ] <- as.vector(data[,,,t])[mask_idx]
      }
    }
    data <- data_mat
    D4 <- dims[4]
  } else {
    stop("Data must be either a matrix or a 4D array.")
  }

  if (ndim(space) == 3) {
    space <- add_dim(space, D4)
  }

  stopifnot(ndim(space) == 4)

  list(mask = mask, data = data, space = space)
}

#' Construct a SparseNeuroVec Object
#'
#' Constructs a SparseNeuroVec object for efficient representation and manipulation
#' of sparse neuroimaging data with many zero or missing values.
#'
#' @param data A matrix or a 4-D array containing the neuroimaging data.
#'   For matrix input, rows/columns must match either voxels-by-time or
#'   time-by-voxels relative to \code{mask}; when unambiguous,
#'   \code{orientation = "auto"} infers the layout from mask cardinality.
#'   When the matrix is square (\code{n_voxels == n_timepoints}), auto mode
#'   assumes voxels-by-time and warns -- pass \code{orientation} explicitly
#'   if the matrix is time-by-voxels (as from \code{\link{series}}).
#'   For 4-D arrays, axes are always \eqn{x, y, z, time}.
#' @param space A \link{NeuroSpace} object representing the dimensions and voxel spacing of the neuroimaging data.
#' @param mask A 3D array, 1D vector of type logical, or an instance of type \link{LogicalNeuroVol}, which specifies the locations of the non-zero values in the data.
#' @param label Optional character string providing a label for the vector
#' @param volume_labels Optional character vector of length \code{dim(space)[4]}
#'   giving per-volume labels.
#' @param orientation Matrix orientation: \code{"auto"} (default) infers it
#'   from mask cardinality; a square matrix is interpreted as voxels by time.
#'   Use \code{"time_x_voxels"} for output from \code{\link{series}}, or
#'   \code{"voxels_x_time"} to declare rows as voxels explicitly. Ignored for
#'   4-D arrays.
#' @return A SparseNeuroVec object, containing the sparse neuroimaging data, mask, and associated NeuroSpace information.
#' @export
#'
#' @examples
#' bspace <- NeuroSpace(c(10,10,10,100), c(1,1,1))
#' mask <- array(rnorm(10*10*10) > .5, c(10,10,10))
#' mat <- matrix(rnorm(sum(mask)), 100, sum(mask))
#' svec <- SparseNeuroVec(mat, bspace, mask)
#' length(indices(svec)) == sum(mask)
#' @rdname SparseNeuroVec-class
SparseNeuroVec <- function(data, space, mask, label = "", volume_labels = character(),
                           orientation = c("auto", "voxels_x_time", "time_x_voxels")) {
  orientation <- match.arg(orientation)
	stopifnot(inherits(space, "NeuroSpace"))

  # Ensure space has 4 dimensions
  if (ndim(space) != 4) {
    stop("The 'space' argument must have exactly 4 dimensions")
  }

  p <- prep_sparsenvec(data, space, mask, orientation = orientation)
  volume_labels <- .normalize_volume_labels(volume_labels, dim(p$space)[4])

	new("SparseNeuroVec", space=p$space, mask=p$mask,
	    map=IndexLookupVol(space(p$mask), as.integer(which(p$mask))), data=p$data,
      label=label, volume_labels = volume_labels)
}

#' @rdname load_data-methods
#' @export
setMethod(f="load_data", signature=c("SparseNeuroVecSource"),
			def=function(x) {

				meta <- x@meta_info
				nels <- prod(dim(meta)[1:3])

				ind <- as.integer(x@indices)
				mask_idx <- which(x@mask@.Data)

				# One compiled pass over the requested volumes in file order,
				# keeping only the masked voxels, straight into the time x voxel
				# matrix SparseNeuroVec stores. It decodes every NIfTI datatype in
				# either byte order, plain or gzipped, in double: the earlier mmap
				# and readBin branches refused USHORT/UINT/LONG/ULONG, wrapped
				# UINT above 2^31, narrowed LONG to int and turned INT_MIN into NA,
				# and were 5-11x slower than reading the whole image.
				arr <- nifti_read_volumes_masked_cpp(
				  meta@data_file, as.numeric(meta@data_offset), as.numeric(nels),
				  as.numeric(ind), as.integer(mask_idx),
				  .getDataCode(meta@data_type), .meta_needs_swap(meta),
				  .meta_is_gzipped(meta))
				arr <- .scale_volume_rows(arr, meta, ind)

				bspace <- NeuroSpace(c(dim(meta)[1:3], length(ind)), meta@spacing,
				                     meta@origin, meta@spatial_axes, trans=trans(meta))

				out <- SparseNeuroVec(
          arr,
          bspace,
          x@mask,
          label = meta@data_file,
          orientation = "time_x_voxels",
          volume_labels = nifti_volume_labels(
            meta@header,
            expected_length = length(ind),
            indices = ind
          )
        )
				# keep TR, units, sform_code etc. for a later write
				.attach_header(out, meta)

			})

#' Apply per-volume source scaling to a time x voxel matrix.
#'
#' Row r of `mat` holds volume `ind[r]`. A no-op for unscaled files; one
#' whole-matrix pass when every volume shares the same scaling.
#' @keywords internal
#' @noRd
.scale_volume_rows <- function(mat, meta, ind) {
  if (length(ind) == 0L || ncol(mat) == 0L) return(mat)
  pars <- lapply(ind, function(v) .data_scale_params(meta, index = v))
  slopes <- vapply(pars, `[[`, numeric(1), "slope")
  inters <- vapply(pars, `[[`, numeric(1), "intercept")
  if (all(slopes == 1) && all(inters == 0)) return(mat)
  if (length(unique(slopes)) == 1L && length(unique(inters)) == 1L) {
    return(mat * slopes[1] + inters[1])
  }
  for (r in seq_along(ind)) {
    mat[r, ] <- mat[r, ] * slopes[r] + inters[r]
  }
  mat
}


#' @rdname indices-methods
#' @export
setMethod(f="indices", signature=signature(x="AbstractSparseNeuroVec"),
          def=function(x) {
            indices(x@map)
          })


#' @export
#' @rdname coords
setMethod(f="coords", signature=signature(x="AbstractSparseNeuroVec"),
          def=function(x,i) {
            if (missing(i)) {
              return(coords(x@map))
            }
            coords(x@map, i)
          })



#' @rdname series-methods
#' @export
setMethod("series", signature(x="AbstractSparseNeuroVec", i="ROICoords"),
          def=function(x,i) {
            callGeneric(x, coords(i))
          })


#' @export
#' @rdname series-methods
setMethod(f="series", signature=signature(x="AbstractSparseNeuroVec", i="matrix"),
         def=function(x,i) {
           idx <- grid_to_index(x@mask, i)
           # A coordinate matrix always gives time x voxels, one voxel too.
           series(x, as.integer(idx), drop = FALSE)
         })


#' @export
#' @rdname series-methods
setMethod("series", signature(x="AbstractSparseNeuroVec", i="numeric"),
          def=function(x,i, j, k, drop = TRUE) {
            if (missing(j) && missing(k)) {
              callGeneric(x, as.integer(i), drop = drop)
            } else {
              callGeneric(x, as.integer(i), as.integer(j), as.integer(k), drop = drop)
            }
          })

#' Compiled column gather for the sparse [time x voxel] store
#'
#' Reads \code{x@data} directly, so it is only valid for classes whose
#' \code{matricized_access()} method is plain column indexing into that slot.
#' That is exactly \code{SparseNeuroVec} -- \code{BigNeuroVec} keeps its data in
#' an FBM, and user-defined lazy subclasses may hold a placeholder in
#' \code{@data} while serving real values from an overridden
#' \code{matricized_access()}. The test is deliberately on the concrete class,
#' not \code{is()}: any subclass may override the accessor, and honouring that
#' hook matters more than the speed-up.
#'
#' Returns \code{NULL} when the fast path does not apply, so callers fall back
#' to the accessor-based implementation.
#'
#' @keywords internal
#' @noRd
.sparse_series_fast <- function(x, mapped_idx) {
  # class(x) on an S4 object carries a "package" attribute; class(x)[1L] would
  # drop it, so a same-named class from elsewhere -- or a rewritten class
  # attribute -- could take this path and bypass the accessor hook.
  if (!identical(class(x), getClass("SparseNeuroVec")@className)) {
    return(NULL)
  }
  dat <- x@data
  if (!is.matrix(dat) || !is.double(dat)) {
    return(NULL)
  }
  # The zero-fill-and-scatter implementation this replaces produced a
  # dim(x)[4]-row result; refuse rather than silently return a different shape
  # if the store and the space disagree.
  if (nrow(dat) != dim(x)[4L]) {
    return(NULL)
  }
  series_gather_sparse(dat, as.integer(mapped_idx))
}


#' @rdname series-methods
#' @export
setMethod(
  "series",
  signature(x = "AbstractSparseNeuroVec", i = "integer"),
  function(x, i, j, k, drop = TRUE) {
    # Case 1: user provided only i (voxel linear indices)
    if (missing(j) && missing(k)) {
      # Map linear indices -> actual row in sparse matrix or 0 if none
      mapped_idx <- lookup(x, i)  # vector of the same length as i

      # One compiled pass writes the mapped columns and leaves the rest zero,
      # instead of allocating a zero matrix and scattering into it.
      out <- .sparse_series_fast(x, mapped_idx)
      if (is.null(out)) {
        out <- matrix(0, nrow = dim(x)[4], ncol = length(i))
        nz <- which(mapped_idx > 0)
        if (length(nz) > 0) {
          # x@data is (time x voxels): fill out[, nz] from x@data[, mapped_idx[nz]]
          out[, nz] <- matricized_access(x, mapped_idx[nz])
        }
      }

      # If user says drop=TRUE and asked for a single voxel, drop down to vector
      if (drop && length(i) == 1) {
        out <- drop(out)  # becomes a vector
      }
      return(out)

    } else {
      # Case 2: user gave i,j,k (3D coordinates).
      # same approach: convert (i,j,k) to linear indices, then do the same logic
      if (length(i) == 1 && length(j) == 1 && length(k) == 1) {
        # single voxel coordinate => we fill a single time-series
        # 1) convert (i,j,k) -> linear
        idx <- .gridToIndex3D(dim(x)[1:3], matrix(c(i, j, k), nrow=1))
        mapped_idx <- lookup(x, idx)
        out <- rep(0, dim(x)[4])  # time vector
        if (mapped_idx > 0) {
          out <- matricized_access(x, mapped_idx)[, 1, drop = TRUE]
        }
        if (drop) {
          # already a 1D vector, so nothing special
          return(out)
        } else {
          # return a 2D matrix [time x 1]
          return(matrix(out, nrow = length(out), ncol = 1))
        }
      } else {
        # multiple 3D coords. Return a matrix [time x #coords]
        # expand (i, j, k) to a set of voxel indices
        coords_mat <- cbind(i, j, k)
        lin_idx <- .gridToIndex3D(dim(x)[1:3], coords_mat)
        mapped_idx <- lookup(x, lin_idx)
        out <- .sparse_series_fast(x, mapped_idx)
        if (is.null(out)) {
          out <- matrix(0, nrow = dim(x)[4], ncol = nrow(coords_mat))
          nz <- which(mapped_idx > 0)
          if (length(nz) > 0) {
            out[, nz] <- matricized_access(x, mapped_idx[nz])
          }
        }
        # If user requested drop=TRUE and exactly one voxel, drop dimension
        if (drop && nrow(coords_mat) == 1) {
          out <- drop(out)  # becomes a vector of length = time
        }
        return(out)
      }
    }
  }
)


#' @param nonzero only include nonzero vectors in output list
#' @export
#' @rdname vectors-methods
#' @examples
#'
#' file_name <- system.file("extdata", "global_mask_v4.nii", package="neuroim2")
#' vec <- read_vec(file_name)
#' v <- vectors(vec)
#' mean(v[[1]])
setMethod(f="vectors", signature=signature(x="SparseNeuroVec", subset="missing"),
          def = function(x, nonzero=FALSE) {
            if (nonzero) {
              force(x)
              ind <- indices(x)
              f <- function(i) series(x, ind[i])
              #lis <- lapply(seq_along(ind), function(i) f)
              deflist::deflist(f, length(ind))
            } else if (identical(class(x), getClass("SparseNeuroVec")@className) &&
                       is.matrix(x@data) && is.double(x@data) &&
                       nrow(x@data) == dim(x)[4]) {
              # A column of the store, or zeros outside the mask: what
              # series(x, i, j, k) returns, without a dispatch and a
              # coordinate lookup per element (audit 2026-12-20, PERF-8).
              dat <- x@data
              map <- lookup(x, seq_len(prod(dim(x)[1:3])))
              zero <- numeric(nrow(dat))
              f <- function(i) {
                col <- map[i]
                if (col > 0L) dat[, col] else zero
              }
              deflist::deflist(f, length(map))
            } else {
              ind <- 1:prod(dim(x)[1:3])
              vox <- index_to_grid(x, ind)
              f <- function(i) series(x, vox[i,1], vox[i,2], vox[i,3])
              #lis <- map(ind, function(i) f)
              deflist::deflist(f, length(ind))
            }

          })





#' @rdname concat-methods
#' @export
setMethod(f="concat", signature=signature(x="AbstractSparseNeuroVec", y="missing"),
          def=function(x,y,...) {
            x
          })


#' @export
#' @rdname concat-methods
setMethod(f="concat", signature=signature(x="SparseNeuroVec", y="SparseNeuroVec"),
          def=function(x,y,...) {
            rest <- list(...)
            if (!all(vapply(rest, is, logical(1), "SparseNeuroVec"))) {
              return(.concat4D(x, y, ...))
            }
            .check_same_grid(c(list(x, y), rest))
            # Every argument, not only the first two, must have the same mask:
            # the data matrices are stacked column for column.
            ix <- indices(x)
            for (z in c(list(y), rest)) {
              if (!identical(as.integer(indices(z)), as.integer(ix))) {
                stop("cannot concatenate arguments with different index maps")
              }
            }

            ndat <- rbind(x@data, y@data)
            d1 <- dim(x)
            d2 <- dim(y)


            if (length(rest) >= 1) {
              mat <- do.call(rbind, map(rest, ~ .@data))

              ndim <- c(d1[1:3], d1[4] + d2[4] + nrow(mat))
              ndat <- rbind(ndat, mat)
              nspace <- NeuroSpace(ndim, spacing(x@space),  origin(x@space), axes(x@space), trans(x@space))
              SparseNeuroVec(
                ndat,
                nspace,
                mask = x@mask,
                orientation = "time_x_voxels",
                volume_labels = .combine_volume_labels(c(list(x, y), rest))
              )
            } else {
              ndim <- c(d1[1:3], d1[4] + d2[4])
              nspace <- NeuroSpace(ndim, spacing(x@space),  origin(x@space), axes(x@space), trans(x@space))
              SparseNeuroVec(
                ndat,
                nspace,
                mask = x@mask,
                orientation = "time_x_voxels",
                volume_labels = .combine_volume_labels(list(x, y))
              )
            }

          })



#' @rdname lookup
#' @export
setMethod(f="lookup", signature=signature(x="AbstractSparseNeuroVec", i="numeric"),
         def=function(x,i) {
            lookup(x@map, i)
          })

#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "SparseNeuroVec", i = "matrix"),
          def=function (x, i) {
            x@data[i]
          })

#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "SparseNeuroVec", i = "integer"),
          def=function (x, i) {
            x@data[,i, drop = FALSE]
          })

#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "SparseNeuroVec", i = "numeric"),
          def=function (x, i) {
            x@data[,i, drop = FALSE]
          })


#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "BigNeuroVec", i = "matrix"),
          def=function (x, i) {
            x@data[i]
          })

#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "BigNeuroVec", i = "integer"),
          def=function (x, i) {
            x@data[,i, drop = FALSE]
          })

#' @export
#' @rdname matricized_access-methods
setMethod(f="matricized_access", signature=signature(x = "BigNeuroVec", i = "numeric"),
          def=function (x, i) {
            x@data[,i, drop = FALSE]
          })

#' @export
#' @rdname temporal_access-methods
setMethod(f="temporal_access", signature=signature(x = "SparseNeuroVec", i = "integer"),
          def=function (x, i) {
            x@data[i, , drop = FALSE]
          })

#' @export
#' @rdname temporal_access-methods
setMethod(f="temporal_access", signature=signature(x = "SparseNeuroVec", i = "numeric"),
          def=function (x, i) {
            x@data[i, , drop = FALSE]
          })

#' @export
#' @rdname temporal_access-methods
setMethod(f="temporal_access", signature=signature(x = "BigNeuroVec", i = "integer"),
          def=function (x, i) {
            x@data[i, , drop = FALSE]
          })

#' @export
#' @rdname temporal_access-methods
setMethod(f="temporal_access", signature=signature(x = "BigNeuroVec", i = "numeric"),
          def=function (x, i) {
            x@data[i, , drop = FALSE]
          })


#' @export
#' @rdname as.dense-methods
setMethod(f="as.dense", signature=signature(x="SparseNeuroVec"),
          def=function(x) {
            # Get dimensions from space
            dims <- dim(x@space)

            # Initialize matrix (voxels x time)
            nvox <- prod(dims[1:3])
            nt   <- dims[4]
            mat  <- matrix(0, nrow = nvox, ncol = nt)

            # Fill only masked voxels
            mask_idx <- which(x@mask == TRUE)
            mat[mask_idx, ] <- t(x@data)

            # Reshape back to 4D array and construct DenseNeuroVec
            arr <- array(mat, dim = dims)
            DenseNeuroVec(arr, x@space, label = x@label,
                          volume_labels = x@volume_labels)
          })




#' @export
#' @rdname linear_access-methods
setMethod(
  f = "linear_access",
  signature = signature(x = "AbstractSparseNeuroVec", i = "numeric"),
  def = function(x, i) {
    if (!is.numeric(i)) {
      stop("'i' must be a numeric vector.")
    }
    if (anyNA(i)) {
      stop("'i' contains NA values, which are not allowed.")
    }

    dims <- dim(x)
    if (is.null(dims) || length(dims) < 4) {
      stop("The object 'x' must have at least 4 dimensions.")
    }

    spatial_nels <- prod(dims[1:3])
    num_timepoints <- dims[4]
    total_elements <- spatial_nels * num_timepoints

    # Single-pass bounds check avoids allocating logical vectors for large i.
    rng <- range(i)
    if (rng[1L] <= 0) {
      stop("All indices in 'i' must be positive integers.")
    }
    if (rng[2L] > total_elements) {
      stop(sprintf("Indices in 'i' exceed the total number of elements (%d).", total_elements))
    }
    if (!is.integer(i) && any(i != floor(i))) {
      stop("All indices in 'i' must be integers.")
    }

    # Map linear indices to (timepoint, spatial offset).
    i0 <- i - 1
    timepoints <- (i0 %/% spatial_nels) + 1
    spatial_offsets <- (i0 %% spatial_nels) + 1

    # Direct reverse-map lookup: spatial_offsets are guaranteed in [1, spatial_nels],
    # so we can skip the re-validation that lookup()/IndexLookupVol would perform.
    lookup_values <- x@map@map[spatial_offsets]

    non_zero_indices <- which(lookup_values > 0L)
    if (length(non_zero_indices) == 0L) {
      return(numeric(length(i)))
    }

    data_indices <- lookup_values[non_zero_indices]

    # x@data is stored as [time x voxel]; matrix index is (row = timepoint, col = voxel).
    idx_matrix <- cbind(timepoints[non_zero_indices], data_indices)
    non_zero_values <- matricized_access(x, idx_matrix)

    output_values <- numeric(length(i))
    output_values[non_zero_indices] <- non_zero_values
    output_values
  }
)


#setMethod(
#  f = "[",
#  signature = signature(x = "AbstractSparseNeuroVec", i = "numeric", j = "numeric"),
#  def = function(x, i, j, k, m, ..., drop = TRUE) {
#    # -------------------------------
#    # Input Validation
#    # -------------------------------
#    dims <- dim(x)
#    if (missing(k)) {
#      k <- seq_len(dims[3])
#    }
#    if (missing(m)) {
#      m <- seq_len(dims[4])
#    }
#
#    # Generate all combinations of spatial indices
#    grid <- expand.grid(i = i, j = j, k = k)
#    ind <- .gridToIndex3D(dims[1:3], as.matrix(grid))
#
#    # Perform lookup to get data indices in the sparse representation
#    mapped <- lookup(x, ind)
#
#    # Identify non-zero mappings
#    non_zero_positions <- which(mapped > 0)
#    if (length(non_zero_positions) == 0) {
#      result <- array(0, dim = c(length(i), length(j), length(k), length(m)))
#      if (drop) {
#        return(drop(result))
#      } else {
#        return(result)
#      }
#    }
#
#    # Extract mapped indices and corresponding grid positions for non-zero entries
#    data_indices <- mapped[non_zero_positions]  # Indices in the sparse data matrix
#    grid_indices <- grid[non_zero_positions, ]  # Corresponding spatial indices
#
#    # Retrieve data for specified voxels and timepoints
#    # Data is stored as [time, voxels], where each column is a voxel's time series
#    data_values <- x@data[m, data_indices, drop = FALSE]  # dimensions: n_m x n_voxels
#
#    # Initialize output array
#    result <- array(0, dim = c(length(i), length(j), length(k), length(m)))
#
#    # Calculate output positions
#    i_pos <- match(grid_indices$i, i)
#    j_pos <- match(grid_indices$j, j)
#    k_pos <- match(grid_indices$k, k)
#
#    # Fill the output array
#    for (idx in seq_along(non_zero_positions)) {
#        result[i_pos[idx], j_pos[idx], k_pos[idx], ] <- data_values[, idx]
#    }
#
#    if (drop) {
#        return(drop(result))
#    } else {
#        return(result)
#    }
#  }
#)


#' Extractor Method for AbstractSparseNeuroVec
#'
#' @description
#' Extracts a subset of data from a sparse four-dimensional brain image based on provided indices.
#'
#' @param x An object of class \code{AbstractSparseNeuroVec}
#' @param i Numeric vector specifying the indices for the first dimension
#' @param j Numeric vector specifying the indices for the second dimension
#' @param k Numeric vector specifying the indices for the third dimension (optional)
#' @param m Numeric vector specifying the indices for the fourth dimension (optional)
#' @param ... Additional arguments passed to methods
#' @param drop Logical indicating whether to drop dimensions of length one (default: TRUE)
#'
#' @return An array containing the extracted subset
#'
#' @rdname extract-methods
#' @export
setMethod(f="[", signature=signature(x = "AbstractSparseNeuroVec", i = "numeric", j = "numeric"),
          def = function (x, i, j, k, m, ..., drop = TRUE) {
            dims <- dim(x)
            if (missing(k)) {
              k <- seq_len(dims[3])
            }
            if (missing(m)) {
              m <- seq_len(dims[4])
            }

            validate_indices(dims, list(i = i, j = j, k = k, m = m), c("i", "j", "k", "m"))

            i <- as.integer(i)
            j <- as.integer(j)
            k <- as.integer(k)
            m <- as.integer(m)

            ni <- length(i)
            nj <- length(j)
            nk <- length(k)
            nm <- length(m)
            dimout <- c(ni, nj, nk, nm)

            # Build spatial linear indices directly in array order:
            # i varies fastest, then j, then k.
            ii <- rep.int(i, times = nj * nk)
            jj <- rep(rep.int(j, times = 1L), each = ni, times = nk)
            kk <- rep(k, each = ni * nj)
            spatial_idx <- ii + (jj - 1L) * dims[1] + (kk - 1L) * dims[1] * dims[2]

            mapped <- lookup(x, spatial_idx)
            nz_idx <- which(mapped > 0L)

            if (length(nz_idx) == 0L) {
              out0 <- array(0, dimout)
              return(if (drop) base::drop(out0) else out0)
            }

            out_mat <- matrix(0, nrow = ni * nj * nk, ncol = nm)
            if (identical(class(x), getClass("SparseNeuroVec")@className) &&
                is.matrix(x@data)) {
              # Only the requested time points: gathering every time point
              # and then keeping row m made x[,,,t] cost T volumes
              # (audit 2026-12-20, VEC-17).
              vals <- x@data[m, mapped[nz_idx], drop = FALSE]
            } else {
              vals <- matricized_access(x, mapped[nz_idx])
              vals <- vals[m, , drop = FALSE]
            }
            out_mat[nz_idx, ] <- t(vals)

            dim(out_mat) <- dimout
            if (drop) base::drop(out_mat) else out_mat
})


#' Extract a sub-vector
#' @name sub_vector
#' @rdname sub_vector-methods
#' @aliases sub_vector,AbstractSparseNeuroVec,numeric-method
#' @export
setMethod(f="sub_vector", signature=signature(x="AbstractSparseNeuroVec", i="numeric"),
          def=function(x, i) {
            .check_volume_index(i, dim(x)[4])

            # Get the subset of data for the requested timepoints
            res <- temporal_access(x, i)

            # Create new space with updated dimensions
            xs <- space(x)
            newdim <- c(dim(x)[1:3], length(i))
            bspace <- NeuroSpace(newdim, spacing=spacing(xs), origin=origin(xs),
                               axes(xs), trans(xs))

            # Create new SparseNeuroVec with subset of data
            new("SparseNeuroVec", space=bspace, mask=x@mask,
                map=x@map, data=res, label=x@label,
                volume_labels = .subset_volume_labels(volume_labels(x), i),
                header = x@header)
          })

#' [[
#'
#' @rdname SparseNeuroVec-methods
#' @param x the object
#' @param i the volume index
#' @return a SparseNeuroVol object
#' @export
setMethod(f="[[", signature=signature(x="AbstractSparseNeuroVec", i="numeric"),
          def = function(x, i) {
            i <- .check_one_volume_index(i, dim(x)[4])
            xs <- space(x)
            dat <- temporal_access(x, i)
            dat <- dat[1, , drop = TRUE]
            newdim <- dim(xs)[1:3]
            bspace <- NeuroSpace(newdim, spacing=spacing(xs), origin=origin(xs), axes(xs), trans(xs))
            out <- SparseNeuroVol(dat, bspace, indices=indices(x))
            out@header <- x@header
            out
          })



# Coerce AbstractSparseNeuroVec to matrix.
setAs(from="AbstractSparseNeuroVec", to="matrix",
		  function(from) {
		    as.matrix(from)
		  })


# Coerce SparseNeuroVec to DenseNeuroVec.
setAs(from="SparseNeuroVec", to="DenseNeuroVec",
      function(from) as.dense(from))


#' @export
#' @rdname as_mmap
setMethod("as_mmap", signature(x = "SparseNeuroVec"),
          function(x, file = NULL, data_type = "FLOAT", overwrite = FALSE, ...) {
            .require_mmap()
            dense <- as(x, "DenseNeuroVec")
            as_mmap(dense, file = file, data_type = data_type, overwrite = overwrite, ...)
          })


#' Convert to Matrix
#'
#' @aliases as.matrix,AbstractSparseNeuroVec-method
#'          as.matrix,NeuroVec-method
#' @param x The object to convert to a matrix
#' @param ... Additional arguments
#' @return A matrix representation of the object
#' @rdname as.matrix-methods
#' @export
setMethod(f="as.matrix", signature=signature(x = "AbstractSparseNeuroVec"), def=function(x,...) {
            dsp  <- dim(x)
            nvox <- prod(dsp[1:3])
            nt   <- dsp[4L]
            out  <- matrix(0, nrow = nvox, ncol = nt)
            idx  <- indices(x)
            # Fill each timepoint column using the sparse data rows
            # Chunk to reduce overhead on very long time series
            chunk <- 64L
            groups <- split(seq_len(nt), ceiling(seq_len(nt)/chunk))
            for (g in groups) {
              dat <- temporal_access(x, g)  # |g| x K
              out[idx, g] <- t(dat)         # K x |g|, direct assignment
            }
            out
          })

#' Convert SparseNeuroVec to an array
#'
#' @param x A SparseNeuroVec object.
#' @param ... Additional arguments (currently ignored).
#' @return A dense 4D array with sparse values inserted at mask indices and
#'   zeros elsewhere.
#' @rdname as.array-methods
#' @export
setMethod("as.array", signature(x = "SparseNeuroVec"), function(x, ...) {
  d <- dim(x)
  out <- as.matrix(x)
  array(out, dim = d)
})

#' as.list
#'
#' convert SparseNeuroVec to list of \code{\linkS4class{DenseNeuroVol}}
#'
#' @rdname as.list-methods
#' @export
setMethod(f="as.list", signature=signature(x = "SparseNeuroVec"), def=function(x) {
			D4 <- dim(x)[4]
			lapply(1:D4, function(i) x[[i]])

})


#' @export
#' @rdname show-methods
setMethod("show", "SparseNeuroVec", function(object) {
  d <- dim(object)
  class_name <- sub(".*:", "", class(object)[1])
  show_header(class_name, format_mem(object))
  show_rule("Spatial")
  show_field("Dimensions", paste(d[1:3], collapse = " x "))
  show_field("Time Points", d[4])
  show_field("Spacing", paste(spacing(object)[1:3], collapse = " x "))
  show_field("Origin", paste(round(origin(object)[1:3], 2), collapse = ", "))
  show_rule("Sparse")
  show_field("Cardinality", length(object@map@indices))
  if (nchar(object@label) > 0) show_field("Label", object@label)
  if (length(volume_labels(object)) > 0L) {
    show_field("Volume Labels", sum(nzchar(volume_labels(object))), paste0("/", d[4], " named"))
  }
})

#' @rdname mask-methods
#' @export
setMethod("mask", "AbstractSparseNeuroVec",
          function(x) {
            x@mask
          })

#' @rdname mask-methods
#' @export
setMethod("mask", "SparseNeuroVecSource",
          function(x) {
            x@mask
          })
