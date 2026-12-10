#' @include cifti.R
NULL

#' Index measurements and grayordinates in a dense CIFTI image
#'
#' A small selection can require a large read. For a standard 600-frame
#' float32 series with 91,282 grayordinates, \code{x[2:4, ]} reads the
#' entire 219 MB payload in bounded blocks. Adjacent grayordinates in this
#' layout occupy consecutive bytes on disk.
#' @param x A \code{\linkS4class{CiftiImage}}.
#' @param i,j Measurement rows and grayordinate columns, respectively.
#'   Use numeric or logical subscripts without missing values. An omitted
#'   subscript selects its entire axis. Use a comma to select rows or columns.
#' @param ... Further subscripts are unsupported.
#' @param drop Logical. Keep both matrix dimensions by default.
#' @return A numeric matrix, or a vector if requested by \code{drop = TRUE}.
#' @seealso \code{\link{read_cifti}}, \code{\link{surface_values}},
#'   \code{\link{as_neurovec}}
#' @aliases [,CiftiImage,ANY,ANY,ANY-method
#' @name cifti-subset
#' @export
setMethod("[", "CiftiImage", function(x, i, j, ..., drop = FALSE) {
  axis_count <- nargs() - 1L - as.integer(!missing(drop))
  if (...length() || (!missing(i) && axis_count == 1L)) {
    cli::cli_abort("Use two CIFTI axes: x[measurements, grayordinates].")
  }
  if (!is.logical(drop) || length(drop) != 1L || is.na(drop)) {
    cli::cli_abort("{.arg drop} must be TRUE or FALSE.")
  }
  axes <- dim(x)
  rows <- if (!missing(i)) .cifti_subscript(i, axes[1L])
  cols <- if (!missing(j)) .cifti_subscript(j, axes[2L])
  values <- cifti_values(x, maps = rows, grayordinates = cols)
  if (drop) base::drop(values) else values
})

.cifti_subscript <- function(index, n) {
  if (is.null(index)) return(integer())
  if (is.object(index) || !is.null(dim(index)) || anyNA(index) ||
      !(is.numeric(index) || is.logical(index))) {
    cli::cli_abort("CIFTI subscripts must be numeric or logical vectors without missing values.")
  }
  if (is.logical(index)) {
    if (length(index) > n) cli::cli_abort("Logical CIFTI subscript is longer than its axis.")
  } else if (any(!is.finite(index)) || any(index != trunc(index)) || any(index > n)) {
    cli::cli_abort("CIFTI subscript contains an invalid or out-of-range index.")
  }
  seq_len(n)[index]
}

#' Extract CIFTI values in cortical mesh vertex order
#'
#' @param x A dense image returned by \code{\link{read_cifti}}.
#' @param hemisphere \code{"left"} or \code{"right"}.
#' @param maps One-based measurement indices. The default selects every map.
#' @param fill A numeric value for vertices absent from the file. Defaults to
#'   \code{NA}. Measured zeroes and missing measurements are preserved.
#' @return A numeric matrix with one row per selected measurement and one
#'   column per vertex on the declared hemisphere. Column \code{v + 1} holds
#'   zero-based vertex ID \code{v}. Rendering requires matching geometry.
#' @export
surface_values <- function(x, hemisphere, maps = NULL, fill = NA_real_) {
  if (!is(x, "CiftiImage")) cli::cli_abort("{.arg x} must be a CiftiImage.")
  if (missing(hemisphere)) cli::cli_abort("Specify the left or right hemisphere.")
  hemisphere <- match.arg(hemisphere, c("left", "right"))
  if (!(is.numeric(fill) || identical(fill, NA)) || length(fill) != 1L || is.object(fill)) {
    cli::cli_abort("{.arg fill} must be a single numeric value or NA.")
  }
  structure <- paste0("CIFTI_STRUCTURE_CORTEX_", toupper(hemisphere))
  models <- cifti_axes(x)$brain_models$models
  hit <- which(vapply(models, function(m) m$type == "surface" && m$structure == structure,
                      logical(1)))
  if (!length(hit)) cli::cli_abort("No {hemisphere} cortical surface in this CIFTI file.")
  model <- models[[hit]]
  values <- cifti_values(x, maps = maps, grayordinates = .cifti_model_columns(model))
  full <- matrix(as.double(fill), nrow = nrow(values), ncol = model$surface_total)
  full[, model$indices + 1] <- values
  full
}

.cifti_model_columns <- function(model) seq_len(model$count) + model$offset

#' Extract the voxel models of a dense CIFTI image
#'
#' @param x A dense image returned by \code{\link{read_cifti}}.
#' @param structure Optionally select one voxel structure, such as
#'   \code{"THALAMUS_LEFT"}. The default includes all voxel brain models.
#' @return An in-memory \code{\linkS4class{SparseNeuroVec}}, including for a
#'   single map. The mask identifies sampled voxels independently of value,
#'   and its affine maps voxel indices to world millimetres.
#'   Scalar and label map names become volume labels. The original measurement
#'   mapping (including label tables or series units) is retained in
#'   \code{header(result)$raw$cifti_measurements}. For an increasing time
#'   axis in seconds, \code{header(result)$TR} and
#'   \code{header(result)$raw$toffset} give the interval and start in seconds.
#' @export
as_neurovec <- function(x, structure = NULL) {
  if (!is(x, "CiftiImage")) cli::cli_abort("{.arg x} must be a CiftiImage.")
  axes <- cifti_axes(x)
  brain <- axes$brain_models
  models <- Filter(function(m) m$type == "voxels", brain$models)
  if (!is.null(structure)) {
    name <- .cifti_structure_name(structure)
    models <- Filter(function(m) m$structure == name, models)
  }
  if (!length(models)) cli::cli_abort("No voxel model for the requested CIFTI selection.")

  volume <- brain$volume
  if (prod(volume$dimensions) > .Machine$integer.max) {
    cli::cli_abort("Volume grid exceeds the SparseNeuroVec voxel index limit.")
  }
  affine <- volume$affine
  affine[1:3, ] <- affine[1:3, ] * 10^(volume$meter_exponent + 3)
  if (any(!is.finite(affine))) cli::cli_abort("Volume affine is not representable in mm.")
  space <- NeuroSpace(volume$dimensions, trans = affine)
  ijk <- do.call(rbind, lapply(models, "[[", "indices"))
  voxels <- grid_to_index(space, ijk + 1)
  columns <- unlist(lapply(models, .cifti_model_columns), use.names = FALSE)
  values <- cifti_values(x, grayordinates = columns[order(voxels)])
  mask <- array(FALSE, dim = volume$dimensions)
  mask[voxels] <- TRUE
  axis <- axes$measurements
  out <- SparseNeuroVec(values, add_dim(space, nrow(values)), LogicalNeuroVol(mask, space),
                        volume_labels = axis$names, orientation = "time_x_voxels")
  # Keep CIFTI mapping metadata without copying dense intent or data scaling
  # into a volumetric NIfTI header. Only physical time intervals become a TR.
  h <- list(cifti_measurements = axis, xyzt_units = 2L,
            pixdim = c(1, spacing(space), NA_real_, 0, 0, 0))
  if (axis$type == "series" && axis$unit == "SECOND" && axis$step > 0) {
    step <- axis$step * 10^axis$exponent
    start <- axis$start * 10^axis$exponent
    if (!is.finite(step) || step <= 0 || !is.finite(start)) {
      cli::cli_abort("CIFTI time axis cannot be represented in seconds.")
    }
    h$xyzt_units <- 10L
    h$pixdim[5L] <- step
    h$toffset <- start
  }
  out@header <- h
  out
}
