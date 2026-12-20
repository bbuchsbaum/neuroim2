#' @include all_class.R
NULL
#' @include all_generic.R
NULL

#' Searchlight Analysis Methods
#'
#' @name searchlight-methods
#' @description Methods for performing searchlight analyses on neuroimaging data
NULL

#' @importFrom purrr map map_dbl map_int
#' @importFrom stats kmeans
#' @importFrom dbscan frNN
#' @importFrom utils object.size
NULL


#' Create a spherical random searchlight iterator
#'
#' @description
#' This function generates a spherical random searchlight iterator for analyzing
#' local neighborhoods of voxels within a given radius in a brain mask.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object representing the brain mask.
#' @param radius A numeric value specifying the radius of the searchlight sphere in voxel units.
#' @param nonzero Logical; if \code{TRUE} (default) discard zero-valued voxels in
#'   the mask when forming each searchlight.
#'
#' @return A list of \code{\linkS4class{ROIVolWindow}} objects, each representing
#'   a spherical searchlight region.
#'
#' @examples
#' # Create a simple brain mask
#' mask_data <- array(TRUE, c(10, 10, 10))
#' mask_data[1, 1, 1] <- FALSE
#' mask <- LogicalNeuroVol(mask_data, NeuroSpace(c(10,10,10)))
#'
#' # Generate random searchlight iterator with a radius of 2 voxels
#' \donttest{
#' searchlights <- random_searchlight(mask, radius = 6)
#' }
#'
#' @export
random_searchlight <- function(mask, radius, nonzero = TRUE) {
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (radius <= 0) {
    cli::cli_abort("{.arg radius} must be positive, not {.val {radius}}.")
  }
  if (!is.logical(nonzero) || length(nonzero) != 1) {
    cli::cli_abort("{.arg nonzero} must be a single logical value (TRUE or FALSE).")
  }

  mask.idx <- which(mask != 0)
  grid <- index_to_grid(mask, mask.idx)
  n_total <- length(mask.idx)

  # Lookup array: maps voxel coords to index in mask.idx
  lookup <- array(0, dim(mask))
  lookup[mask.idx] <- seq_along(mask.idx)

  # Preallocate a result list
  slist <- vector("list", n_total)
  counter <- 1

  # Free list of voxels not yet claimed by a searchlight.
  #
  # `free[seq_len(n_free)]` holds the remaining voxels and `pos[v]` is where v
  # sits in it, 0 once removed. Removing a batch overwrites the holes it leaves
  # in the surviving prefix with survivors taken from the tail, so it costs
  # O(batch) rather than O(remaining). The previous free list was rebuilt with
  # `remain_indices[remaining[remain_indices]]` on every iteration, which is
  # quadratic in the mask size overall and measured at about half the runtime of
  # a whole-brain call.
  free <- seq_len(n_total)
  pos <- seq_len(n_total)
  n_free <- n_total

  # v must be live and duplicate-free. Both callers satisfy that -- ROI
  # coordinates are distinct and are filtered to the still-available ones -- but
  # unlike the logical vector this replaced, a swap-with-last list is neither
  # idempotent nor duplicate-safe: violating either silently desynchronises
  # `n_free` from the live set, after which voxels go unclaimed. The contract is
  # load-bearing, so it is checked rather than assumed. Cost is O(batch).
  drop_voxels <- function(v) {
    if (anyDuplicated(v) || any(pos[v] == 0L)) {
      cli::cli_abort(c(
        "Internal error: searchlight free list given a repeated or already-claimed voxel.",
        i = "Please report this with the mask and radius that triggered it."
      ))
    }
    p <- pos[v]
    pos[v] <<- 0L
    keep_n <- n_free - length(v)
    holes <- p[p <= keep_n]
    if (length(holes)) {
      # Exactly as many live voxels sit in the tail as there are holes in the
      # surviving prefix, so this pairs them off.
      tail_pos <- seq.int(keep_n + 1L, n_free)
      movers <- free[tail_pos[pos[free[tail_pos]] != 0L]]
      free[holes] <<- movers
      pos[movers] <<- holes
    }
    n_free <<- keep_n
  }

  # Progress reporting
  use_pb <- interactive() && n_total >= 100
  if (use_pb) {
    cli::cli_progress_bar("Searchlight", total = n_total,
                          .auto_close = TRUE, .envir = environment())
  }

  while (n_free > 0L) {
    # sample a center index from the remaining voxels
    sel <- sample.int(n_free, 1)
    center_idx <- free[sel]
    center_coord <- grid[center_idx, , drop=FALSE]

    # Compute spherical ROI
    search <- spherical_roi(mask, center_coord, radius, nonzero = nonzero)
    vox <- coords(search)

    # If no voxels in ROI, remove center_idx to avoid infinite loop
    if (nrow(vox) == 0) {
      # Mark center voxel as used to progress
      drop_voxels(center_idx)
      # continue to next iteration without adding to slist
      next
    }

    # Lookup voxel indices
    idx_lookup <- lookup[vox]
    mask_hits <- idx_lookup > 0

    active_mask <- rep(FALSE, nrow(vox))
    active_mask[mask_hits] <- pos[idx_lookup[mask_hits]] > 0L

    # If none of the masked voxels are available, drop current center and move on
    if (!any(active_mask)) {
      drop_voxels(center_idx)
      next
    }

    # Keep masked voxels that are still available;
    # optionally keep out-of-mask voxels when nonzero = FALSE
    kept <- active_mask | (!mask_hits & !nonzero)
    kept_vox <- vox[kept, , drop = FALSE]

    # Centre/parent bookkeeping and coord normalisation are shared with the ROI
    # builders. `nonzero` was already applied above, so pass FALSE here.
    search2 <- .build_roi_window(mask, drop(center_coord), kept_vox,
                                 rep(1, nrow(kept_vox)), FALSE)

    # Expose row index within the ROI coordinates for downstream consumers
    attr(search2, "center_row_index") <- search2@center_index
    # Index of the center voxel within the mask's nonzero ordering
    attr(search2, "mask_index") <- as.integer(center_idx)

    # Mark chosen voxels (that are in the mask) as used
    idx_keep <- idx_lookup[mask_hits & active_mask]
    drop_voxels(idx_keep)

    slist[[counter]] <- search2
    counter <- counter + 1

    if (use_pb) {
      cli::cli_progress_update(set = n_total - n_free,
                               .envir = environment())
    }
  }

  # Trim slist to the actual number of used slots
  slist[seq_len(counter - 1)]
}

#
# random_searchlight2 <- function(mask, radius) {
#   stopifnot(inherits(mask, "NeuroVol"))
#
#   mask.idx <- which(mask != 0)
#
#   n_voxels <- length(mask.idx)
#
#   remaining <- rep(TRUE, n_voxels)
#
#   grid <- index_to_grid(mask, mask.idx)
#
#   lookup <- integer(prod(dim(mask)))
#   lookup[mask.idx] <- seq_len(n_voxels)
#
#   slist <- list()
#   counter <- 1
#
#   while (any(remaining)) {
#     # Select a random index among the remaining indices
#     remaining_indices <- which(remaining)
#     center_idx_in_remaining <- sample(remaining_indices, 1)
#
#     center_idx <- mask.idx[center_idx_in_remaining]
#     center_coord <- grid[center_idx_in_remaining, ]
#
#     # Get a searchlight surrounding the center
#     search <- spherical_roi(mask, center_coord, radius, nonzero = TRUE)
#
#     # Get the indices of the voxels in the searchlight
#     vox_coords <- coords(search)
#     vox_indices <- lookup[grid_to_index(mask, vox_coords)]
#     vox_indices <- vox_indices[vox_indices > 0]
#
#     # Keep only the voxels that are still remaining
#     in_remaining <- remaining[vox_indices]
#     vox_indices <- vox_indices[in_remaining]
#     vox_coords <- vox_coords[in_remaining, , drop = FALSE]
#
#     if (length(vox_indices) > 0) {
#       # Mark these voxels as no longer remaining
#       remaining[vox_indices] <- FALSE
#
#       # Create a new ROIVolWindow
#       search2 <- new("ROIVolWindow", rep(1, length(vox_indices)), space=space(mask),
#                               coords=vox_coords, parent_index=as.integer(1), center_index=as.integer(center_idx))
#
#       slist[[counter]] <- search2
#       counter <- counter + 1
#     }
#   }
#
#   slist
# }

#' Create a resampled searchlight iterator
#'
#' @description
#' This function generates a resampled searchlight iterator by sampling regions
#' from within a brain mask. By default it builds spherical searchlights, but
#' users can provide a custom \code{shape_fun} to return ellipsoids, cubes, or
#' arbitrary irregular searchlight shapes. Centers are drawn with replacement,
#' so the same voxel (and its neighborhood) may appear multiple times. Each
#' searchlight can also draw its radius from a user-specified set of radii.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object representing the brain mask.
#' @param radius A numeric scalar or vector specifying candidate radii (in voxel
#'   units) for the searchlight sphere. If a vector is supplied, a radius is
#'   sampled uniformly (with replacement) for each searchlight. All radii must
#'   be positive. Default is 8.
#' @param iter An integer specifying the total number of searchlights to sample
#'   (with replacement). Default is 100.
#' @param shape_fun Either \code{NULL} (default spherical kernel), a character
#'   keyword (\code{"sphere"}, \code{"ellipsoid"}, \code{"cube"}, \code{"blobby"}),
#'   or a custom function. Custom functions are called as
#'   \code{shape_fun(mask, center, radius, iter, nonzero)} and must return either
#'   a \code{\linkS4class{ROIVolWindow}} or an \code{n x 3} integer matrix of
#'   voxel coordinates. This enables anisotropic or irregular searchlights.
#' @param nonzero Logical; if \code{TRUE} (default), the generated searchlight is
#'   intersected with the non-zero voxels of \code{mask}. Applies to both the
#'   default sphere and any \code{shape_fun} that returns coordinates.
#'
#' @return A \code{deferred_list} object containing \code{\linkS4class{ROIVolWindow}}
#'   objects, each representing a sampled searchlight region drawn from within the mask.
#'
#' @details
#' Searchlight centers are sampled with replacement, so the same center (and its
#' surrounding voxels) can be selected multiple times. When multiple radii are
#' provided, each searchlight independently samples one radius from the supplied
#' values. Supplying \code{shape_fun} lets you draw non-spherical searchlights
#' (e.g., ellipsoids, cubes, blobby deformations, or task-specific kernels).
#' Built-in shortcuts are available via \code{shape_fun = "ellipsoid"},
#' \code{"cube"}, and \code{"blobby"}; \code{"sphere"} or \code{NULL} uses the
#' default spherical kernel.
#'
#' @examples
#' # Load an example brain mask
#' mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Generate a resampled searchlight iterator with radii drawn from {4,6,8}
#' searchlights <- resampled_searchlight(mask, radius = c(4, 6, 8))
#'
#' # Use a custom shape: random ellipsoid scaled along each axis
#' ellipsoid_fun <- function(mask, center, radius, iter, nonzero) {
#'   scales <- runif(3, 0.5, 1.5)        # axis-wise stretch/compress
#'   vox <- spherical_roi(mask, center, radius, nonzero = FALSE)@coords
#'   ctr_mat <- matrix(center, nrow(vox), 3, byrow = TRUE)
#'   keep <- rowSums(((vox - ctr_mat) * scales)^2) <= radius^2
#'   vox[keep, , drop = FALSE]
#' }
#' ellip_searchlights <- resampled_searchlight(mask, radius = c(4, 6),
#'                                             iter = 50, shape_fun = ellipsoid_fun)
#'
#' # Or use built-in named shapes
#' ellip_builtin <- resampled_searchlight(mask, radius = 6, shape_fun = "ellipsoid")
#' cube_builtin  <- resampled_searchlight(mask, radius = 6, shape_fun = "cube")
#' 
#'
#' @name resampled_searchlight
#' @aliases resampled_searchlight bootstrap_searchlight
#' @rdname resampled_searchlight
#' @export
resampled_searchlight <- function(mask,
                                  radius = 8,
                                  iter = 100,
                                  shape_fun = NULL,
                                  nonzero = TRUE) {
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (!is.numeric(radius) || length(radius) == 0 || !all(radius > 0)) {
    cli::cli_abort("{.arg radius} must be a positive numeric value or vector.")
  }
  if (length(iter) != 1 || !is.finite(iter) || iter <= 0) {
    cli::cli_abort("{.arg iter} must be a single positive number, not {.val {iter}}.")
  }
  if (!is.null(shape_fun) && !is.function(shape_fun) &&
      !(is.character(shape_fun) && length(shape_fun) == 1)) {
    cli::cli_abort("{.arg shape_fun} must be NULL, a function, or one of the built-in shape names.")
  }
  if (!is.logical(nonzero) || length(nonzero) != 1) {
    cli::cli_abort("{.arg nonzero} must be a single logical value (TRUE or FALSE).")
  }

  iter <- as.integer(iter)

  mask.idx <- which(mask != 0)
  if (length(mask.idx) == 0) {
    cli::cli_abort("{.arg mask} contains no nonzero voxels to sample.")
  }

  grid <- index_to_grid(mask, mask.idx)

  # Sample centers with replacement; allows iter > nrow(grid)
  center_idx <- sample.int(nrow(grid), iter, replace = TRUE)

  # Sample radius per iteration when a vector is supplied
  radii <- if (length(radius) == 1L) rep(radius, iter) else sample(radius, iter, replace = TRUE)

  # Resolve built-in shape keywords to concrete functions
  if (is.character(shape_fun)) {
    shape_fun <- match.arg(shape_fun, c("sphere", "ellipsoid", "cube", "blobby"))
    shape_fun <- switch(shape_fun,
                        sphere    = NULL,
                        ellipsoid = ellipsoid_shape(),
                        cube      = cube_shape(),
                        blobby    = blobby_shape())
  }

  force(mask)
  # helper to coerce arbitrary shape output into a ROIVolWindow
  to_roi_window <- function(obj, center_coord) {
    center_vec <- .roi_centroid(center_coord, dim(mask))

    # User supplied a ROIVolWindow already; optionally filter nonzero voxels
    if (inherits(obj, "ROIVolWindow")) {
      coords <- obj@coords
      vals   <- obj@.Data

      if (nonzero && nrow(coords) > 0) {
        keep <- mask[coords] != 0
        coords <- coords[keep, , drop = FALSE]
        vals   <- vals[keep]
      }

      return(.build_roi_window(mask, center_vec, coords, vals, FALSE))
    }

    # Allow a bare matrix of voxel coordinates (integer, 3 cols)
    if (is.matrix(obj) && ncol(obj) == 3) {
      coords <- obj

      # keep in-bounds coordinates
      vdim <- dim(mask)
      in_bounds <- coords[,1] >= 1 & coords[,1] <= vdim[1] &
                   coords[,2] >= 1 & coords[,2] <= vdim[2] &
                   coords[,3] >= 1 & coords[,3] <= vdim[3]
      coords <- coords[in_bounds, , drop = FALSE]

      # apply mask filtering if requested
      if (nonzero && nrow(coords) > 0) {
        keep <- mask[coords] != 0
        coords <- coords[keep, , drop = FALSE]
      }

      return(.build_roi_window(mask, center_vec, coords, rep(1, nrow(coords)), FALSE))
    }

    stop("shape_fun must return a ROIVolWindow or an n x 3 matrix of voxel coordinates")
  }

  f <- function(i) {
    ctr <- grid[center_idx[i], , drop = FALSE]
    rad <- radii[i]

    roi_obj <- if (is.null(shape_fun)) {
      spherical_roi(mask, ctr, rad, nonzero = nonzero)
    } else {
      shape_fun(mask = mask, center = ctr, radius = rad, iter = i, nonzero = nonzero)
    }

    out <- to_roi_window(roi_obj, center_coord = ctr)
    attr(out, "mask_index") <- as.integer(center_idx[i])
    out
  }

  deflist::deflist(f, iter)
}

#' @rdname resampled_searchlight
#' @export
bootstrap_searchlight <- function(mask, radius=8, iter=100) {
  .Deprecated("resampled_searchlight", package = "neuroim2")
  resampled_searchlight(mask, radius=radius, iter=iter)
}

#' Convenience shape generators for \code{resampled_searchlight()}
#'
#' Helpers that return ready-to-use \code{shape_fun} callbacks for
#' \code{resampled_searchlight()}, covering a few sensible non-spherical
#' defaults.
#'
#' Each returned function has signature \code{function(mask, center, radius, iter, nonzero)}
#' and should return an \eqn{n \times 3} integer coordinate matrix. The
#' coordinates are later converted to a \code{ROIVolWindow} internally.
#'
#' @param scales Length-3 positive numeric vector scaling the x/y/z axes relative
#'   to a sphere (for \code{ellipsoid_shape}). Values >1 stretch; <1 compress.
#' @param jitter Non-negative numeric; standard deviation of multiplicative
#'   Gaussian noise applied to \code{scales} each draw (ellipsoid).
#' @param drop Numeric in [0,1]; probability of dropping a voxel (blobby).
#' @param edge_fraction Numeric in (0,1]; fraction of farthest voxels (by
#'   Euclidean distance from the center, in voxel units) considered "edge" and
#'   eligible for random dropping (blobby).
#'
#' @return A function suitable for the \code{shape_fun} argument of
#'   \code{resampled_searchlight()}.
#'
#' @examples
#' mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Ellipsoid stretched along z with modest per-iteration jitter
#' sl_ellip <- resampled_searchlight(mask, radius = 6,
#'                                    shape_fun = ellipsoid_shape(scales = c(1, 1, 1.4),
#'                                                               jitter = 0.1))
#'
#' # Simple axis-aligned cube (Chebyshev ball)
#' sl_cube <- resampled_searchlight(mask, radius = 5, shape_fun = "cube")
#'
#' # Blobby sphere with 40% dropout on boundary voxels
#' sl_blob <- resampled_searchlight(mask, radius = 6,
#'                                  shape_fun = blobby_shape(drop = 0.4, edge_fraction = 0.6))
#'
#' @name searchlight_shape_functions
NULL

#' @rdname searchlight_shape_functions
#' @export
ellipsoid_shape <- function(scales = c(1, 1, 1), jitter = 0) {
  if (!is.numeric(scales) || length(scales) != 3 || !all(scales > 0)) {
    cli::cli_abort("{.arg scales} must be a length-3 positive numeric vector.")
  }
  if (!is.numeric(jitter) || length(jitter) != 1 || jitter < 0) {
    cli::cli_abort("{.arg jitter} must be a single non-negative number, not {.val {jitter}}.")
  }

  function(mask, center, radius, iter, nonzero) {
    vox <- spherical_roi(mask, center, radius, nonzero = FALSE)@coords
    if (nrow(vox) == 0) {
      return(matrix(ncol = 3, nrow = 0))
    }

    # Optionally jitter axis scales per draw
    sc <- scales
    if (jitter > 0) {
      sc <- pmax(scales * (1 + stats::rnorm(3, 0, jitter)), .Machine$double.eps)
    }

    ctr_mat <- matrix(center, nrow(vox), 3, byrow = TRUE)
    keep <- rowSums(((vox - ctr_mat) * sc)^2) <= radius^2
    vox[keep, , drop = FALSE]
  }
}

#' @rdname searchlight_shape_functions
#' @export
cube_shape <- function() {
  function(mask, center, radius, iter, nonzero) {
    spc <- spacing(mask)
    half_width <- ceiling(radius / spc)

    coords <- as.matrix(expand.grid(
      seq.int(center[1] - half_width[1], center[1] + half_width[1]),
      seq.int(center[2] - half_width[2], center[2] + half_width[2]),
      seq.int(center[3] - half_width[3], center[3] + half_width[3])
    ))

    coords
  }
}

#' @rdname searchlight_shape_functions
#' @export
blobby_shape <- function(drop = 0.3, edge_fraction = 0.7) {
  if (!is.numeric(drop) || length(drop) != 1 || drop < 0 || drop > 1) {
    cli::cli_abort("{.arg drop} must be a single number in [0, 1], not {.val {drop}}.")
  }
  if (!is.numeric(edge_fraction) || length(edge_fraction) != 1 ||
      edge_fraction <= 0 || edge_fraction > 1) {
    cli::cli_abort("{.arg edge_fraction} must be a single number in (0, 1], not {.val {edge_fraction}}.")
  }

  function(mask, center, radius, iter, nonzero) {
    roi <- spherical_roi(mask, center, radius, nonzero = FALSE)
    coords <- roi@coords
    if (nrow(coords) == 0) {
      return(coords)
    }

    ctr_mat <- matrix(center, nrow(coords), 3, byrow = TRUE)
    dist <- sqrt(rowSums((coords - ctr_mat)^2))

    # Identify edge voxels; drop a fraction of them at random
    threshold <- stats::quantile(dist, probs = edge_fraction)
    edge_idx <- dist >= threshold
    drop_mask <- edge_idx & stats::runif(length(dist)) < drop
    keep <- !drop_mask

    coords[keep, , drop = FALSE]
  }
}


# ---------------------------------------------------------------------------
# Searchlight core
#
# The iterators are lazy by design: a whole-brain radius-8 mm searchlight over a
# 290k-voxel mask holds ~257 voxels per centre, which is about 0.9 GB of
# coordinates -- 1.5 GB as ROIVolWindow objects -- if materialised at once. So
# the win is not in emitting everything up front, it is in making the per-element
# call cheap: hoist everything invariant out of the closure and leave one
# compiled call inside it.
# ---------------------------------------------------------------------------

#' Invariant parts of a spherical searchlight
#'
#' Bundles the offset template, the volume dimensions, the mask-membership
#' vector and the linear-index strides so that an iterator closure recomputes
#' none of them. `keep` is `logical(0)` when `nonzero = FALSE`, which the
#' compiled core reads as "no mask filtering".
#'
#' @keywords internal
#' @noRd
.searchlight_plan <- function(mask, radius, nonzero) {
  vspacing <- spacing(mask)
  # The single-ROI builders reject this via make_spherical_grid(); the lazy
  # iterators must too, or they silently return degenerate one-voxel windows.
  if (radius < min(vspacing)) {
    stop("'radius' is too small; must be greater than at least one voxel dimension in image")
  }

  vdim <- as.integer(dim(mask)[1:3])
  # The volume is flattened once so that per-centre value lookup and mask
  # filtering are plain pointer reads in the compiled core rather than an S4 `[`
  # dispatch per ROI. One buffer serves both, so there is no second copy and no
  # second place for the `nonzero` rule to be defined.
  list(
    off      = .sphere_offsets(radius, vspacing),
    vdim     = vdim,
    vals     = as.numeric(as.vector(as.array(mask))),
    use_mask = isTRUE(nonzero),
    space    = space(mask)
  )
}

#' Coordinates of one searchlight, using a prepared plan
#'
#' @keywords internal
#' @noRd
.searchlight_coords_at <- function(plan, centroid) {
  sphere_coords_cpp(plan$off, as.integer(centroid[1:3]), plan$vdim,
                    plan$vals, plan$use_mask)
}

#' A ROIVolWindow for one searchlight, using a prepared plan
#'
#' Values are sampled from the mask, matching `spherical_roi(mask, ...)` with no
#' `fill`: with `nonzero = FALSE` the ROI therefore carries the mask's zeros for
#' out-of-mask voxels, not an indicator of 1s. Coordinates, values, the centre
#' row and the parent index all come from one compiled pass.
#'
#' @keywords internal
#' @noRd
.searchlight_roi_at <- function(plan, centroid) {
  parts <- sphere_roi_at_cpp(plan$off, as.integer(centroid[1:3]), plan$vdim,
                             plan$vals, plan$use_mask)
  .new_roi_vol_window(parts$values, plan$space, parts$coords,
                      parts$center_row, parts$parent_index)
}

#' Internal helper for parallel searchlight evaluation
#'
#' @noRd
.future_lapply_with_cores <- function(X, FUN, cores) {
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = cores)
  future.apply::future_lapply(X, FUN, future.seed = TRUE,
                              future.packages = "neuroim2")
}

#' Create an exhaustive searchlight iterator for voxel coordinates using spherical_roi
#'
#' @name searchlight_coords
#' @description
#' This function generates an exhaustive searchlight iterator that returns voxel
#' coordinates for each searchlight sphere within the provided mask, using
#' `spherical_roi` for neighborhood computation. The iterator
#' visits every non-zero voxel in the mask as a potential center voxel.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object representing the brain mask.
#' @param radius A numeric value specifying the radius (in mm) of the spherical searchlight.
#' @param nonzero A logical value indicating whether each searchlight should be
#'   restricted to voxels with nonzero values in the supplied mask. Default is
#'   FALSE. It does not affect which voxels are used as centres: every nonzero
#'   voxel of the mask is a centre, as in \code{\link{searchlight}}.
#' @param cores An integer specifying the number of cores to use for parallel
#'   computation. Default is 0, which uses a single core.
#'
#' @return A \code{deferred_list} object containing matrices of integer-valued
#'   voxel coordinates, each representing a searchlight region. Its length is the
#'   number of nonzero voxels in \code{mask}, matching \code{\link{searchlight}}
#'   called with the same arguments.
#'
#' @examples
#' # Load an example brain mask
#' mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Generate an exhaustive searchlight iterator with a radius of 6 mm
#'
#' searchlights <- searchlight_coords(mask, radius = 6)
#' 
#'
#' @export
searchlight_coords <- function(mask, radius, nonzero=FALSE, cores=0) {
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (radius <= 0) {
    cli::cli_abort("{.arg radius} must be positive, not {.val {radius}}.")
  }
  if (!is.logical(nonzero) || length(nonzero) != 1) {
    cli::cli_abort("{.arg nonzero} must be TRUE or FALSE.")
  }
  if (cores < 0) {
    cli::cli_abort("{.arg cores} must be non-negative, not {.val {cores}}.")
  }

  # Every voxel the mask admits is a centre -- the same rule searchlight(),
  # random_searchlight(), resampled_searchlight() and clustered_searchlight()
  # use, and the one this function has always documented. It used to centre on
  # every voxel in the grid unless `nonzero = TRUE`, so on an ordinary brain
  # mask it produced ~3x as many searchlights as its siblings, most of them
  # outside the brain. `nonzero` now only decides what each searchlight
  # *contains*, exactly as it does in searchlight().
  mask.idx <- which(mask != 0)

  # Convert voxel indices to coordinates
  grid <- index_to_grid(mask, mask.idx) # Nx3 integer voxel coords
  storage.mode(grid) <- "integer"

  # Everything invariant across centres is computed once here; the closure is
  # then a single compiled call. Building a full ROIVolWindow per centre and
  # discarding all but its coords, as this used to, cost ~25x more.
  # Built in its own environment so the closure retains only what it uses --
  # not `mask`, `mask.idx`, `cores` and friends from this frame.
  f_env <- new.env(parent = environment(.searchlight_coords_at))
  f_env$plan <- .searchlight_plan(mask, radius, nonzero)
  f_env$g <- grid
  f <- eval(quote(function(i) .searchlight_coords_at(plan, g[i, ])), f_env)

  if (cores > 1) {
    .future_lapply_with_cores(seq_len(length(mask.idx)), f, cores)
  } else {
    # Create a deferred_list for lazy evaluation
    deflist::deflist(f, length(mask.idx))
  }
}


#' Compile spherical searchlights to full-volume linear indices
#'
#' @description
#' Returns the geometry of every spherical searchlight centred on a nonzero
#' voxel of \code{mask}, without constructing ROI objects, extracting analysis
#' data, or changing parallel execution state. Neighborhoods are compiled
#' sequentially by the same cached-offset and compiled clipping machinery used
#' by \code{\link{searchlight_coords}}.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object defining the searchlight
#'   centres and, when \code{nonzero = TRUE}, the allowed neighborhood members.
#' @param radius A positive numeric scalar giving the spherical radius in
#'   millimetres.
#' @param nonzero A single logical value. If \code{TRUE} (the default), each
#'   neighborhood is restricted to finite, nonzero voxels of \code{mask}. It
#'   never changes the centres: every nonzero mask voxel is a centre.
#'
#' @return A list-like object of class \code{searchlight_indices} with one
#'   integer vector per centre. Every value is a stable, 1-based full-volume
#'   linear index using R's column-major array order. Centre order is
#'   \code{which(mask != 0)}. The result carries the following documented
#'   attributes: \code{center_indices}, \code{space}, \code{radius}, and
#'   \code{nonzero}. The object is eagerly compiled but contains indices only.
#'
#' @details
#' The full-volume index contract means an input whose first three dimensions
#' contain more than \code{.Machine$integer.max} voxels is rejected. The
#' function has no \code{cores} argument and never inspects or modifies
#' \code{future::plan()}.
#'
#' @examples
#' mask_data <- array(FALSE, c(7, 7, 7))
#' mask_data[2:6, 2:6, 2:6] <- TRUE
#' mask <- LogicalNeuroVol(mask_data, NeuroSpace(c(7, 7, 7)))
#'
#' neighborhoods <- searchlight_indices(mask, radius = 2)
#' length(neighborhoods)
#' attr(neighborhoods, "center_indices")
#' index_to_grid(mask, neighborhoods[[1]])
#'
#' @export
searchlight_indices <- function(mask, radius, nonzero = TRUE) {
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (!is.numeric(radius) || length(radius) != 1L || is.na(radius) ||
      !is.finite(radius) || radius <= 0) {
    cli::cli_abort("{.arg radius} must be a single positive finite number.")
  }
  if (!is.logical(nonzero) || length(nonzero) != 1L || is.na(nonzero)) {
    cli::cli_abort("{.arg nonzero} must be TRUE or FALSE.")
  }

  center_indices <- which(mask != 0)
  centers <- index_to_grid(mask, center_indices)
  storage.mode(centers) <- "integer"
  plan <- .searchlight_plan(mask, radius, nonzero)

  out <- sphere_indices_batch_cpp(
    plan$off,
    centers,
    plan$vdim,
    plan$vals,
    plan$use_mask
  )

  structure(
    out,
    class = c("searchlight_indices", "list"),
    center_indices = center_indices,
    space = space(mask),
    radius = as.numeric(radius),
    nonzero = nonzero
  )
}


#' @method print searchlight_indices
#' @export
print.searchlight_indices <- function(x, ...) {
  cat("<searchlight_indices>\n")
  cat("  Centres:", length(x), "\n")
  cat("  Radius:", format(attr(x, "radius")), "mm\n")
  cat("  Members:", sum(lengths(x)), "\n")
  invisible(x)
}


#' Create an exhaustive searchlight iterator
#'
#' @description
#' This function generates an exhaustive searchlight iterator that returns either
#' voxel coordinates or ROIVolWindow objects for each searchlight sphere within
#' the provided mask. The iterator visits every non-zero voxel in the mask as a
#' potential center voxel.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object representing the brain mask.
#' @param radius A numeric value specifying the radius (in mm) of the spherical searchlight.
#' @param eager A logical value specifying whether to eagerly compute the
#'   searchlight ROIs. Default is FALSE, which uses lazy evaluation.
#' @param nonzero A logical value indicating whether to include only coordinates
#'   with nonzero values in the supplied mask. Default is FALSE.
#' @param cores An integer specifying the number of cores to use for parallel
#'   computation. Default is 0, which uses a single core.
#'
#' @return A \code{deferred_list} object containing either matrices of integer-valued
#'   voxel coordinates or \code{\linkS4class{ROIVolWindow}} objects, each representing
#'   a searchlight region.
#'
#' @examples
#' # Load an example brain mask
#' mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Generate an exhaustive searchlight iterator with a radius of 6 mm
#' 
#' searchlights <- searchlight(mask, radius = 6, eager = FALSE)
#' 
#'
#' @export
#' @rdname searchlight
searchlight <- function(mask, radius, eager=FALSE, nonzero=FALSE, cores=0) {
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (radius <= 0) {
    cli::cli_abort("{.arg radius} must be positive, not {.val {radius}}.")
  }
  if (!is.logical(eager)) {
    cli::cli_abort("{.arg eager} must be TRUE or FALSE.")
  }
  if (!is.logical(nonzero)) {
    cli::cli_abort("{.arg nonzero} must be TRUE or FALSE.")
  }
  if (cores < 0) {
    cli::cli_abort("{.arg cores} must be non-negative, not {.val {cores}}.")
  }

  mask.idx <- which(mask != 0)
  grid <- index_to_grid(mask, mask.idx)
  storage.mode(grid) <- "integer"

  f_env <- new.env(parent = environment(.searchlight_roi_at))
  f_env$plan <- .searchlight_plan(mask, radius, nonzero)
  f_env$g <- grid
  f <- eval(quote(
    function(i) {
      roi <- .searchlight_roi_at(plan, g[i, ])
      attr(roi, "mask_index") <- as.integer(i)
      roi
    }
  ), f_env)

  if (!eager) {
    if (cores > 1) {
      return(.future_lapply_with_cores(seq_len(nrow(grid)), f, cores))
    }
    deflist::deflist(f, nrow(grid))
  } else {
    if (cores > 1) {
      result_list <- .future_lapply_with_cores(seq_len(nrow(grid)), f, cores)
    } else {
      # Eager by contract, so expand every centre in one compiled pass.
      result_list <- spherical_roi_set(
        bvol = mask,
        centroids = grid,
        radius = radius,
        nonzero = nonzero
      )

      n_res <- length(result_list)
      use_pb <- interactive() && n_res >= 100
      if (use_pb) {
        cli::cli_progress_bar("Searchlight (eager)", total = n_res,
                              .auto_close = TRUE, .envir = environment())
      }
      for (i in seq_along(result_list)) {
        attr(result_list[[i]], "mask_index") <- as.integer(i)
        if (use_pb && i %% 100 == 0) {
          cli::cli_progress_update(set = i, .envir = environment())
        }
      }
    }

    result_list
  }
}


#' Create a clustered searchlight iterator
#'
#' @description
#' This function generates a searchlight iterator that iterates over successive
#' spatial clusters in an image volume. It allows for the exploration of spatially
#' clustered regions within the provided mask by using either a pre-defined
#' clustered volume or performing k-means clustering to generate the clusters.
#'
#' @param mask A \code{\linkS4class{NeuroVol}} object representing the brain mask.
#' @param cvol An optional \code{ClusteredNeuroVol} instance representing pre-defined
#'   clusters within the mask. If provided, the 'csize' parameter is ignored.
#' @param csize An optional integer specifying the number of clusters to be
#'   generated using k-means clustering (ignored if \code{cvol} is provided).
#'
#' @return A \code{deferred_list} object containing \code{ROIVol} objects, each
#'   representing a clustered region within the image volume.
#'
#' @examples
#' # Load an example brain mask
#' mask <- read_vol(system.file("extdata", "global_mask_v4.nii", package="neuroim2"))
#'
#' # Generate a clustered searchlight iterator with 5 clusters
#' clust_searchlight <- clustered_searchlight(mask, csize = 5)
#' 
#'
#' @rdname clustered_searchlight
#' @export
clustered_searchlight <- function(mask, cvol=NULL, csize=NULL) {
  if (is.null(csize) && is.null(cvol)) {
    cli::cli_abort("Must provide either {.arg cvol} or {.arg csize} argument.")
  }
  if (!inherits(mask, "NeuroVol")) {
    cli::cli_abort("{.arg mask} must be a {.cls NeuroVol} object.")
  }
  if (!is.null(csize) && csize <= 0) {
    cli::cli_abort("{.arg csize} must be positive, not {.val {csize}}.")
  }

  mask.idx <- which(mask != 0)
  grid <- index_to_coord(mask, mask.idx)

  if (is.null(cvol)) {
    kres <- kmeans(grid, centers=csize, iter.max=500)
    cvol <- ClusteredNeuroVol(mask, clusters=kres$cluster)
  }

  index_list <- as.list(cvol@cluster_map)
  csize <- num_clusters(cvol)

  sp <- space(mask)
  f <- function(i) {
    ind <- index_list[[as.character(i)]]
    ROIVol(sp, index_to_grid(sp,ind), data=rep(1, length(ind)))
  }


  deflist::deflist(f, csize)

}

#' Cluster-centroid searchlight over cluster time-series
#'
#' @description
#' Iterate over clusters by their centroids and, for each seed cluster, return the
#' time-series of the K nearest clusters (or those within a radius). This enables
#' searchlight analysis at the cluster level rather than individual voxels.
#'
#' @param x A `ClusteredNeuroVec` object or a `NeuroVec` plus `cvol`
#' @param cvol A `ClusteredNeuroVol` (required if `x` is a `NeuroVec`)
#' @param k Integer, number of nearest clusters including the seed (default: 10).
#'   Will be capped at the total number of clusters if specified value exceeds it.
#' @param radius Numeric distance in mm. If given, use all clusters within this radius
#'   (inclusive, with a relative tolerance of 1e-6 for the rounding of the affine)
#'   instead of k-nearest neighbors. Cannot be used together with \code{k}.
#' @param label Optional character label for the returned windows
#'
#' @return A list of \code{ROIVec} objects, one per cluster, where each ROIVec contains:
#' \describe{
#'   \item{values}{A TxN matrix where T is the number of timepoints and N is the number
#'     of neighboring clusters (including the seed itself)}
#'   \item{coords}{The centroid coordinates of the neighboring clusters, in
#'     voxel (grid) units}
#' }
#' The seed cluster's time-series is always the first column in each ROIVec,
#' and the other clusters follow in order of increasing distance.
#'
#' @details
#' The function creates a searchlight around each cluster's centroid, selecting either:
#' \itemize{
#'   \item The k nearest clusters (when \code{k} is specified)
#'   \item All clusters within a given radius (when \code{radius} is specified)
#' }
#' Distances are measured between cluster centroids in mm, through the affine of
#' the cluster volume's space, so voxel size and anisotropy are taken into
#' account.
#' 
#' This is particularly useful for cluster-level connectivity analyses or when
#' working with parcellated data where voxel-level searchlights would be redundant.
#'
#' @seealso 
#' \code{\link{ClusteredNeuroVec}} for creating clustered neuroimaging vectors,
#' \code{\link{searchlight}} for voxel-level searchlight analysis,
#' \code{\link{ROIVec}} for the structure of returned windows
#'
#' @importFrom stats dist
#' @export
#' @examples
#' # Create synthetic 4D data (8x8x8 volume, 10 timepoints)
#' sp4 <- NeuroSpace(c(8,8,8,10), c(1,1,1))
#' arr <- array(rnorm(8*8*8*10), dim=c(8,8,8,10))
#' vec <- NeuroVec(arr, sp4)
#' 
#' # Create a mask covering most of the volume
#' sp3 <- NeuroSpace(c(8,8,8), c(1,1,1))
#' mask_arr <- array(FALSE, dim=c(8,8,8))
#' mask_arr[2:7, 2:7, 2:7] <- TRUE
#' mask <- LogicalNeuroVol(mask_arr, sp3)
#' 
#' # Assign voxels to 10 clusters
#' n_voxels <- sum(mask_arr)
#' clusters <- sample(1:10, n_voxels, replace=TRUE)
#' cvol <- ClusteredNeuroVol(mask, clusters)
#' 
#' # Create clustered representation
#' cv <- ClusteredNeuroVec(vec, cvol)
#' 
#' # Get cluster searchlight with 3 nearest neighbors
#' windows <- cluster_searchlight_series(cv, k = 3)
#' length(windows)  # 10 windows (one per cluster)
#' 
#' # Check first window
#' roi1 <- windows[[1]]
#' dim(values(roi1))  # 10 x 3 (timepoints x neighbors)
#' 
#' # Use radius-based neighborhoods (5mm radius)
#' windows_radius <- cluster_searchlight_series(cv, radius = 5)
#' # Each window may have different number of neighbors
cluster_searchlight_series <- function(x, cvol = NULL, k = 10L, radius = NULL, label = "") {
  if (inherits(x, "NeuroVec")) {
    stopifnot(!is.null(cvol), inherits(cvol, "ClusteredNeuroVol"))
    x <- ClusteredNeuroVec(x, cvol, label = label)
  } else {
    stopifnot(inherits(x, "ClusteredNeuroVec"))
    cvol <- x@cvol
  }
  
  # Get cluster centroids
  ctr <- centroids(cvol)  # K x 3 matrix
  K <- nrow(ctr)
  
  # Default to k=10 if neither k nor radius specified
  if (is.null(k) && is.null(radius)) {
    k <- min(10L, K)
  }
  
  # Get time-series matrix and add column names
  TS <- x@ts  # T x K
  # The columns of TS are the clusters in increasing id order; name each after
  # its own id. Taking names(label_map) in list order mislabelled them when
  # label_map was not sorted by id.
  lm <- cvol@label_map
  ids <- sort(unique(cvol@clusters))
  pos <- if (length(lm)) match(ids, unlist(lm, use.names = FALSE)) else NA
  colnames(TS) <- if (length(lm) == ncol(TS) && !anyNA(pos) && !is.null(names(lm))) {
    names(lm)[pos]
  } else {
    paste0("Cluster_", seq_len(ncol(TS)))
  }
  
  # Pairwise distances between centroids in mm. `ctr` is in grid units, so
  # map it through the linear part of the affine first; distances in voxels
  # disagreed with the documented mm `radius` on any non-1 mm or anisotropic
  # grid (audit VOL-6).
  lin <- trans(space(cvol))[1:3, 1:3, drop = FALSE]
  ctr_mm <- ctr %*% t(lin)
  dmat <- as.matrix(stats::dist(ctr_mm))  # K x K

  # Function to create one ROIVec window
  make_one <- function(seed) {
    # Neighbours by increasing distance, the seed always first.
    by_dist <- order(dmat[seed, ])
    by_dist <- c(seed, by_dist[by_dist != seed])
    neigh <- if (!is.null(radius)) {
      # Inclusive, with room for the rounding of a stored affine (a rotated
      # 1 mm grid has steps of 1.00000003 mm).
      by_dist[dmat[seed, by_dist] <= radius * (1 + 1e-6)]
    } else {
      head(by_dist, k)
    }
    
    # ROIVec expects: coords = N x 3, data = T x N
    coords <- ctr[neigh, , drop = FALSE]  # N x 3
    mat <- TS[, neigh, drop = FALSE]      # T x N
    
    # Create ROIVec using constructor function
    sp4 <- space(x)
    ROIVec(sp4, coords, mat)
  }
  
  # Create list of ROIVec windows
  out <- lapply(seq_len(K), make_one)
  names(out) <- colnames(TS)
  
  # Return as regular list (deflist can be added later if needed)
  out
}
