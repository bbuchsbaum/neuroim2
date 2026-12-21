#' Normalize a mask to a logical array
#'
#' Coerces various mask representations into a logical 3D array of the
#' requested dimensions. Accepts: logical arrays, integer index vectors,
#' \code{LogicalNeuroVol}, numeric \code{NeuroVol} (thresholded > 0),
#' logical vectors, or \code{NULL} (all \code{TRUE}).
#'
#' @param mask The mask input (see description).
#' @param target_dim Integer vector of length 3 giving the target dimensions.
#' @return A logical array of dimension \code{target_dim}.
#' @keywords internal
normalize_mask <- function(mask, target_dim) {
  D <- as.integer(target_dim)

  if (is.null(mask)) {
    return(array(TRUE, D))
  }

  # Already a LogicalNeuroVol — extract the array

  if (inherits(mask, "LogicalNeuroVol")) {
    if (!identical(dim(mask)[1:3], D)) {
      stop(sprintf("mask dimensions [%s] do not match target [%s]",
                   paste(dim(mask), collapse = "x"), paste(D, collapse = "x")))
    }
    return(as.array(mask))
  }

  # Numeric NeuroVol — threshold > 0
  if (inherits(mask, "NeuroVol")) {
    if (!identical(dim(mask)[1:3], D)) {
      stop(sprintf("mask dimensions [%s] do not match target [%s]",
                   paste(dim(mask), collapse = "x"), paste(D, collapse = "x")))
    }
    return(as.array(mask) > 0)
  }

  # Short numeric vector — treat as 1D indices into the volume
  if (is.vector(mask) && is.numeric(mask) && !is.logical(mask) && length(mask) < prod(D)) {
    m <- array(FALSE, D)
    m[mask] <- TRUE
    return(m)
  }

  # Array with matching dims
  if (is.array(mask) && identical(dim(mask), D)) {
    return(array(as.logical(mask), D))
  }

  # Flat vector of length prod(D)
  if (is.vector(mask) && length(mask) == prod(D)) {
    return(array(as.logical(mask), D))
  }

  stop(sprintf("Cannot coerce mask of class '%s' (length %d) to logical array [%s]",
               class(mask)[1], length(mask), paste(D, collapse = "x")))
}

#' @keywords internal
#' @noRd
.same_spatial_space <- function(x, y) {
  identical(as.integer(dim(x)), as.integer(dim(y))) &&
    isTRUE(all.equal(as.numeric(spacing(x)),
                     as.numeric(spacing(y)),
                     check.attributes = FALSE)) &&
    isTRUE(all.equal(as.numeric(origin(x)),
                     as.numeric(origin(y)),
                     check.attributes = FALSE)) &&
    isTRUE(all.equal(unname(as.matrix(trans(x))),
                     unname(as.matrix(trans(y))),
                     check.attributes = FALSE))
}

#' @keywords internal
#' @noRd
.coerce_spatial_mask <- function(mask, target_space) {
  if (!inherits(target_space, "NeuroSpace") || ndim(target_space) != 3L) {
    cli::cli_abort("{.arg target_space} must be a 3D {.cls NeuroSpace}.")
  }

  if (inherits(mask, "NeuroVol")) {
    if (!.same_spatial_space(space(mask), target_space)) {
      cli::cli_abort("Spatial geometry of {.arg mask} must match the target image space.")
    }
  }

  LogicalNeuroVol(normalize_mask(mask, dim(target_space)), target_space)
}

#' @keywords internal
#' @noRd
.representative_volume_from_matrix <- function(mat, dims3, representative = c("median", "mean_abs")) {
  representative <- match.arg(representative)
  vals <- representative_volume_cpp(unname(as.matrix(mat)), representative)

  array(as.numeric(vals), dim = as.integer(dims3))
}

#' @keywords internal
#' @noRd
.afni_clip_level_numeric <- function(x, mfrac = 0.5, nhist = 10000L) {
  vals <- as.numeric(x)
  vals <- vals[is.finite(vals) & vals > 0]

  if (length(vals) <= 222L) {
    return(0)
  }

  if (!is.finite(mfrac) || mfrac <= 0 || mfrac >= 0.99) {
    mfrac <- 0.5
  }

  vmax <- max(vals)
  if (!is.finite(vmax) || vmax < 1e-100) {
    return(0)
  }

  is_integerish <- all(abs(vals - round(vals)) < 1e-8)
  use_integer_hist <- is_integerish && vmax <= 32767

  if (use_integer_hist) {
    nhist_eff <- if (vmax <= 255) 255L else 32767L
    sfac <- 1
    bins <- as.integer(round(vals))
    bins <- bins[bins >= 0L & bins <= nhist_eff]
  } else {
    nhist_eff <- as.integer(nhist)
    sfac <- nhist_eff / vmax
    bins <- as.integer(floor(sfac * vals + 0.499))
    bins <- bins[bins >= 0L & bins <= nhist_eff]
  }

  if (length(bins) <= 222L) {
    return(0)
  }

  hist <- tabulate(bins + 1L, nbins = nhist_eff + 1L)
  npos <- sum(hist)
  dsum <- sum(as.double(bins) * as.double(bins))

  qq <- as.integer(0.65 * npos)
  ib <- as.integer(round(0.5 * sqrt(dsum / npos)))
  acc <- 0L
  ii <- nhist_eff - 1L

  while (ii >= ib && acc < qq) {
    acc <- acc + hist[ii + 1L]
    ii <- ii - 1L
  }

  ncut <- max(ii, 0L)
  iter <- 0L

  repeat {
    start <- max(ncut, 0L) + 1L
    npos_cut <- if (start <= nhist_eff) sum(hist[start:nhist_eff]) else 0L
    nhalf <- npos_cut %/% 2L

    acc <- 0L
    ii <- max(ncut, 0L)
    while (ii < nhist_eff && acc < nhalf) {
      acc <- acc + hist[ii + 1L]
      ii <- ii + 1L
    }

    nold <- ncut
    ncut <- as.integer(mfrac * ii)
    iter <- iter + 1L

    if (iter >= 66L || ncut == nold) {
      break
    }
  }

  out <- as.numeric(ncut) / sfac
  min(out, 1e38)
}

#' @keywords internal
#' @noRd
.cmass_3d_zero_based <- function(arr) {
  dims <- dim(arr)
  w <- as.numeric(arr)
  w[!is.finite(w) | w < 0] <- 0

  if (!any(w > 0)) {
    return((as.numeric(dims) - 1) / 2)
  }

  idx <- arrayInd(seq_along(w), dims)
  c(
    stats::weighted.mean(idx[, 1] - 1, w),
    stats::weighted.mean(idx[, 2] - 1, w),
    stats::weighted.mean(idx[, 3] - 1, w)
  )
}

#' @keywords internal
#' @noRd
.afni_gradual_clip_array <- function(arr, mfrac = 0.5) {
  dims <- as.integer(dim(arr))
  stopifnot(length(dims) == 3L)

  nx <- dims[1]
  ny <- dims[2]
  nz <- dims[3]

  cm <- .cmass_3d_zero_based(arr)
  ic <- min(max(as.integer(round(cm[1])), 0L), nx - 1L)
  jc <- min(max(as.integer(round(cm[2])), 0L), ny - 1L)
  kc <- min(max(as.integer(round(cm[3])), 0L), nz - 1L)

  it <- nx - 1L
  jt <- ny - 1L
  kt <- nz - 1L

  val_floor <- 0.333 * .afni_clip_level_numeric(arr, mfrac)

  ox <- max(1L, as.integer(round(0.01 * nx)))
  oy <- max(1L, as.integer(round(0.01 * ny)))
  oz <- max(1L, as.integer(round(0.01 * nz)))

  icm <- max(ic - ox, 0L)
  icp <- min(ic + ox, it)
  jcm <- max(jc - oy, 0L)
  jcp <- min(jc + oy, jt)
  kcm <- max(kc - oz, 0L)
  kcp <- min(kc + oz, kt)

  octclip <- function(xa, xb, ya, yb, za, zb) {
    max(
      .afni_clip_level_numeric(
        arr[(xa + 1L):(xb + 1L), (ya + 1L):(yb + 1L), (za + 1L):(zb + 1L)],
        mfrac = mfrac
      ),
      val_floor
    )
  }

  c000 <- octclip(0L,  icp, 0L,  jcp, 0L,  kcp)
  c100 <- octclip(icm, it,  0L,  jcp, 0L,  kcp)
  c010 <- octclip(0L,  icp, jcm, jt,  0L,  kcp)
  c110 <- octclip(icm, it,  jcm, jt,  0L,  kcp)
  c001 <- octclip(0L,  icp, 0L,  jcp, kcm, kt)
  c101 <- octclip(icm, it,  0L,  jcp, kcm, kt)
  c011 <- octclip(0L,  icp, jcm, jt,  kcm, kt)
  c111 <- octclip(icm, it,  jcm, jt,  kcm, kt)

  x0 <- 0.5 * ic
  x1 <- 0.5 * (ic + it)
  y0 <- 0.5 * jc
  y1 <- 0.5 * (jc + jt)
  z0 <- 0.5 * kc
  z1 <- 0.5 * (kc + kt)

  dxi <- if (x1 > x0) 1 / (x1 - x0) else 0
  dyi <- if (y1 > y0) 1 / (y1 - y0) else 0
  dzi <- if (z1 > z0) 1 / (z1 - z0) else 0

  xw1 <- pmin(1, pmax(0, ((0:(nx - 1L)) - x0) * dxi))
  yw1 <- pmin(1, pmax(0, ((0:(ny - 1L)) - y0) * dyi))
  zw1 <- pmin(1, pmax(0, ((0:(nz - 1L)) - z0) * dzi))
  xw0 <- 1 - xw1
  yw0 <- 1 - yw1
  zw0 <- 1 - zw1

  outer3 <- function(x, y, z) {
    xy <- outer(x, y)
    array(rep(as.vector(xy), times = length(z)), dim = c(length(x), length(y), length(z))) *
      array(rep(z, each = length(x) * length(y)), dim = c(length(x), length(y), length(z)))
  }

  c000 * outer3(xw0, yw0, zw0) +
    c100 * outer3(xw1, yw0, zw0) +
    c010 * outer3(xw0, yw1, zw0) +
    c110 * outer3(xw1, yw1, zw0) +
    c001 * outer3(xw0, yw0, zw1) +
    c101 * outer3(xw1, yw0, zw1) +
    c011 * outer3(xw0, yw1, zw1) +
    c111 * outer3(xw1, yw1, zw1)
}

#' @keywords internal
#' @noRd
.shift_array_clamp <- function(arr, dx = 0L, dy = 0L, dz = 0L) {
  dims <- dim(arr)
  ix <- pmin(pmax(seq_len(dims[1]) + dx, 1L), dims[1])
  iy <- pmin(pmax(seq_len(dims[2]) + dy, 1L), dims[2])
  iz <- pmin(pmax(seq_len(dims[3]) + dz, 1L), dims[3])
  arr[ix, iy, iz, drop = FALSE]
}

#' @keywords internal
#' @noRd
.neighbor_count_18 <- function(mask) {
  offsets <- as.matrix(expand.grid(dx = -1:1, dy = -1:1, dz = -1:1))
  shell <- rowSums(abs(offsets))
  offsets <- offsets[shell > 0 & shell <= 2, , drop = FALSE]

  counts <- array(0L, dim(mask))
  for (ii in seq_len(nrow(offsets))) {
    counts <- counts + .shift_array_clamp(mask, offsets[ii, 1], offsets[ii, 2], offsets[ii, 3])
  }
  counts
}

#' @keywords internal
#' @noRd
.largest_component_mask <- function(mask, connect = c("26-connect", "18-connect", "6-connect")) {
  connect <- match.arg(connect)
  if (!any(mask)) {
    return(array(FALSE, dim(mask)))
  }

  cc <- conn_comp_3D(mask, connect = connect)
  labs <- cc$index
  ids <- labs[labs > 0]

  if (length(ids) == 0L) {
    return(array(FALSE, dim(mask)))
  }

  keep <- which.max(tabulate(ids))
  array(labs == keep, dim = dim(mask))
}

#' @keywords internal
#' @noRd
.fill_holes_mask <- function(mask) {
  if (!any(mask)) {
    return(mask)
  }

  outside <- !mask
  if (!any(outside)) {
    return(mask)
  }

  cc <- conn_comp_3D(outside, connect = "6-connect")
  labs <- cc$index
  dims <- dim(mask)
  edge_ids <- unique(c(
    labs[1, , ], labs[dims[1], , ],
    labs[, 1, ], labs[, dims[2], ],
    labs[, , 1], labs[, , dims[3]]
  ))
  edge_ids <- edge_ids[edge_ids > 0]

  outside_keep <- array(labs %in% edge_ids, dim = dim(mask))
  array(!outside_keep, dim = dim(mask))
}

#' @keywords internal
#' @noRd
.peel_restore_mask <- function(mask, peels = 1L, peel_threshold = 17L) {
  peels <- as.integer(peels)
  peel_threshold <- as.integer(peel_threshold)

  if (peels < 1L || !any(mask)) {
    return(mask)
  }

  real_peel_threshold <- min(18L, max(1L, peel_threshold))
  marks <- array(0L, dim(mask))
  out <- mask

  for (pp in seq_len(peels)) {
    counts <- .neighbor_count_18(out)
    to_erode <- out & (counts < real_peel_threshold)
    marks[to_erode] <- pp
    out[to_erode] <- FALSE
  }

  for (pp in seq.int(peels, 1L)) {
    counts <- .neighbor_count_18(out)
    bth <- if (pp == peels) 0L else 1L
    to_restore <- (marks >= pp) & !out & (counts > bth)
    out[to_restore] <- TRUE
  }

  out
}

#' @keywords internal
#' @noRd
.automask_array <- function(arr,
                            mfrac = 0.5,
                            gradual = TRUE,
                            peels = 1L,
                            peel_threshold = 17L,
                            connect = c("26-connect", "18-connect", "6-connect")) {
  connect <- match.arg(connect)
  arr <- as.array(arr)
  dims <- dim(arr)

  if (length(dims) != 3L) {
    cli::cli_abort("{.arg arr} must be a 3D array.")
  }

  clip <- .afni_clip_level_numeric(arr, mfrac = mfrac)
  if (!is.finite(clip) || clip <= 0) {
    return(array(FALSE, dims))
  }

  thr <- if (isTRUE(gradual)) .afni_gradual_clip_array(arr, mfrac = mfrac) else array(clip, dims)
  mask <- arr >= thr

  if (!any(mask)) {
    return(mask)
  }

  mask <- .largest_component_mask(mask, connect = connect)

  if (peels > 0L && any(mask)) {
    mask <- .peel_restore_mask(mask, peels = peels, peel_threshold = peel_threshold)
    if (any(mask)) {
      mask <- .largest_component_mask(mask, connect = connect)
    }
  }

  if (any(mask)) {
    mask <- .fill_holes_mask(mask)
    mask <- .largest_component_mask(mask, connect = connect)
  }

  mask
}


#' @export
#' @rdname read_columns-methods
setMethod(f="read_columns", signature=c(x="ColumnReader", column_indices="integer"),
          def=function(x, column_indices) {
            x@reader(column_indices)
          })


#' @export
#' @rdname split_reduce-methods
setMethod(f="split_reduce", signature=signature(x = "matrix", fac="integer", FUN="function"),
          def=function(x, fac, FUN) {
            callGeneric(x,as.factor(fac), FUN)
          })


#' @export
#' @rdname split_reduce-methods
setMethod(f="split_reduce", signature=signature(x = "matrix", fac="factor", FUN="missing"),
          def=function(x, fac) {
            if (length(fac) != nrow(x)) {
              stop(paste("x must be same length as split variable"))
            }
            # Only real-valued data can take the double-precision route below;
            # mean() keeps the imaginary part of complex values.
            if (!is.numeric(x) && !is.logical(x)) {
              return(callGeneric(x, fac, mean))
            }
            # Group means as group sums over group sizes: the same values as
            # apply(x[group, ], 2, mean) (NA, NaN and Inf propagate alike, an
            # empty level gives NaN, NA factor entries are dropped) without a
            # function call per column.
            keep <- !is.na(fac)
            g <- as.integer(fac)[keep]
            xk <- if (all(keep)) x else x[keep, , drop = FALSE]
            if (!is.double(xk)) storage.mode(xk) <- "double"
            nlev <- nlevels(fac)
            sums <- matrix(0, nlev, ncol(x))
            if (length(g)) {
              s <- rowsum(xk, g, reorder = TRUE)
              sums[as.integer(rownames(s)), ] <- s
            }
            out <- sums / tabulate(g, nbins = nlev)
            dimnames(out) <- list(levels(fac), colnames(x))
            out
          })


#' @export
#' @rdname split_reduce-methods
setMethod(f="split_reduce", signature=signature(x = "matrix", fac="factor", FUN="function"),
          def=function(x, fac, FUN) {
            if (length(fac) != nrow(x)) {
              stop(paste("x must be same length as split variable"))
            }

            ind <- split(seq_along(fac), fac)
            out <- do.call(rbind, lapply(names(ind), function(lev) {
              future.apply::future_apply(x[ind[[lev]],,drop=FALSE], 2, FUN)
            }))

            row.names(out) <- levels(fac)
            out
          })


#' @keywords internal
#' @noRd
.split_reduce_by_voxel <- function(x, fac) {
  nvox <- prod(dim(x)[1:3])
  ntime <- dim(x)[4]
  if (length(fac) == nvox) {
    if (nvox == ntime) {
      cli::cli_warn(c(
        "{.arg fac} has length {length(fac)}, which is both the number of voxels and the number of volumes; this is ambiguous.",
        "i" = "Grouping by voxel, which takes precedence."
      ))
    }
    TRUE
  } else if (length(fac) == ntime) {
    FALSE
  } else {
    stop("length of 'fac' must be equal to number of voxels or to number of volumes")
  }
}

#' @export
#' @rdname split_reduce-methods
setMethod(f="split_reduce", signature=signature(x = "NeuroVec", fac="factor", FUN="function"),
          def=function(x, fac, FUN) {
            split_by_voxel <- .split_reduce_by_voxel(x, fac)

            if (split_by_voxel) {
              ind <- split(seq_along(fac), fac)
              out <- do.call(rbind, lapply(names(ind), function(lev) {
                # drop = FALSE: a level with one voxel is still time x 1
                mat <- series(x, ind[[lev]], drop = FALSE)
                apply(mat, 1, FUN)
              }))

              row.names(out) <- levels(fac)
              out
            } else {
              # as.matrix() is voxels x time; the matrix method splits rows,
              # so hand it time x voxels.
              m <- t(as.matrix(x))
              callGeneric(m, fac, FUN)
            }
          })


#' @export
#' @rdname split_reduce-methods
setMethod(f="split_reduce", signature=signature(x = "NeuroVec", fac="factor", FUN="missing"),
          def=function(x, fac, FUN) {
            split_by_voxel <- .split_reduce_by_voxel(x, fac)

            if (split_by_voxel) {
              ind <- split(seq_along(fac), fac)
              out <- do.call(rbind, lapply(names(ind), function(lev) {
                rowMeans(series(x, ind[[lev]], drop = FALSE))
              }))

              row.names(out) <- levels(fac)
              out
            } else {
              m <- t(as.matrix(x))
              callGeneric(m, fac)
            }
          })




#' @export
#' @rdname split_scale-methods
setMethod(f="split_scale", signature=signature(x = "matrix", f="factor", center="logical", scale="logical"),
          def=function(x, f, center=TRUE, scale=TRUE) {
            if (length(f) != nrow(x)) {
              stop(paste("x must be same length as split variable"))
            }

            out <- matrix(0, nrow(x), ncol(x))
            ind <- split(seq_along(f), f)

            for (lev in names(ind)) {
              keep <- ind[[lev]]
              xs <- base::scale(x[keep,,drop=FALSE], center=center, scale=scale)
              out[keep,] <- xs
            }

            out
          })



#' @export
#' @rdname split_scale-methods
setMethod(f="split_scale", signature=signature(x = "matrix", f="factor", center="missing", scale="missing"),
          def=function(x, f) {
            callGeneric(x,f, TRUE, TRUE)
          })


#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="NeuroVec", center="logical", scale="missing"),
          def=function(x, center, scale) {
            callGeneric(x, center, TRUE)
          })


#' @export
#' @rdname split_scale-methods
setMethod(f="split_scale", signature=signature(x = "DenseNeuroVec", f="factor", center="missing", scale="missing"),
          def=function(x, f) {
            callGeneric(x, f, TRUE, TRUE)

          })


#' @export
#' @rdname split_scale-methods
setMethod(f="split_scale", signature=signature(x = "DenseNeuroVec", f="factor", center="logical", scale="missing"),
          def=function(x, f, center) {
            callGeneric(x, f, center, TRUE)

          })


#' @export
#' @rdname split_scale-methods
setMethod(f="split_scale", signature=signature(x = "DenseNeuroVec", f="factor", center="logical", scale="logical"),
          def=function(x, f, center, scale) {
            M <- as.matrix(x)                  # voxels x time
            if (length(f) != ncol(M)) {
              stop(paste("x must be same length as split variable"))
            }
            # The arithmetic of base::scale() per level, done row-wise on the
            # voxels x time view: statistics over the non-missing values,
            # centre before scale, root-mean-square when not centred, and
            # x / 0 for a constant voxel. Transposing to time x voxels and
            # calling base::scale() (apply() over every voxel) took 12x as
            # long (audit 2026-12-20, PERF-4).
            out <- matrix(0, nrow(M), ncol(M))
            for (keep in split(seq_along(f), f)) {
              if (length(keep) == 0L) next
              X <- M[, keep, drop = FALSE]
              if (center) X <- X - rowMeans(X, na.rm = TRUE)
              if (scale) {
                n <- if (anyNA(X)) rowSums(!is.na(X)) else length(keep)
                X <- X / sqrt(rowSums(X * X, na.rm = TRUE) / pmax(1L, n - 1L))
              }
              out[, keep] <- X
            }
            # Hand the constructor voxels x time: it only transposes when it
            # can tell from the shape, so a square matrix (as many voxels as
            # volumes) came back transposed.
            NeuroVec(out, space(x))
          })



#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="DenseNeuroVec", center="logical", scale="logical"),
          def=function(x, center, scale) {
            d <- dim(x)
            nv <- prod(d[1:3])
            nt <- d[4]
            # Reshape directly to voxels x time -- no transpose, and no copy:
            # setting `dim` on the data part is free, and R duplicates on the
            # first write below rather than here.
            M <- x@.Data
            dim(M) <- c(nv, nt)
            if (center) {
              M <- M - rowMeans(M)
            }
            if (scale) {
              # One volume has no variance (n - 1 = 0): use 1, as the
              # sparse method does, rather than dividing by 0 into NaN.
              rsd <- if (nt <= 1L) rep(1, nv) else sqrt(rowSums(M * M) / (nt - 1L))
              rsd[!is.finite(rsd) | rsd == 0] <- 1
              M <- M / rsd
            }
            dim(M) <- d
            new("DenseNeuroVec", .Data = M, space = space(x),
                label = x@label, volume_labels = volume_labels(x))
          })

#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="SparseNeuroVec", center="logical", scale="logical"),
          def=function(x, center, scale) {
            # x@data is T x K (time x masked_voxels)
            M <- x@data
            if (center) {
              means <- colMeans(M)
              M <- sweep(M, 2, means, "-")
            }
            if (scale) {
              if (nrow(M) <= 1L) {
                sds <- rep(1, ncol(M))
              } else if (center) {
                sds <- sqrt(colSums(M * M) / (nrow(M) - 1L))
              } else {
                means <- colMeans(M)
                centered <- M - rep(means, each = nrow(M))
                sds <- sqrt(colSums(centered * centered) / (nrow(M) - 1L))
              }
              sds[!is.finite(sds) | sds == 0] <- 1
              M <- sweep(M, 2, sds, "/")
            }
            M <- unname(as.matrix(M))
            SparseNeuroVec(M, space(x), mask(x), orientation = "time_x_voxels")
          })

#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="NeuroVec", center="logical", scale="logical"),
          def=function(x, center, scale) {
            # Materialise as a DenseNeuroVec and use its method. Building the
            # result from a time x voxel matrix left the orientation to the
            # constructor's guess, which transposed it whenever there were as
            # many voxels as volumes; and base::scale() turned constant voxels
            # into NaN where the dense method returns 0.
            dense <- DenseNeuroVec(as.matrix(x), space(x), label = x@label,
                                   volume_labels = volume_labels(x))
            scale_series(dense, center, scale)
          })


#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="NeuroVec", center="missing", scale="logical"),
          def=function(x, center, scale) {
            callGeneric(x, TRUE, scale)
          })



#' @export
#' @rdname scale_series-methods
setMethod(f="scale_series", signature=signature(x="NeuroVec", center="missing", scale="missing"),
          def=function(x, center, scale) {
            callGeneric(x, TRUE, TRUE)
          })


#' .isExtension
#' @keywords internal
#' @noRd
.isExtension <- function(fname, extension) {
  last <- substr(fname, nchar(fname)+1 - nchar(extension), nchar(fname))
  return(last==extension)
}

#' Check that images share one voxel grid before they are concatenated
#'
#' Same spatial dimensions, voxel spacing and voxel-to-world affine as the
#' first object. Concatenating images on different grids gives a vector whose
#' volumes do not line up.
#' @keywords internal
#' @noRd
.check_same_grid <- function(objs, what = "concatenate") {
  ref <- objs[[1L]]
  D <- dim(ref)[1:3]
  sp <- spacing(space(ref))[1:3]
  tr <- trans(space(ref))
  for (n in seq_along(objs)[-1L]) {
    z <- objs[[n]]
    dz <- dim(z)
    if (length(dz) < 3L || !identical(as.integer(dz[1:3]), as.integer(D))) {
      cli::cli_abort(c("Cannot {what} images with different spatial dimensions.",
                       "i" = "Argument 1 is {.val {D}}; argument {n} is {.val {dz[seq_len(min(3L, length(dz)))]}}."))
    }
    if (!isTRUE(all.equal(spacing(space(z))[1:3], sp, tolerance = 1e-6)) ||
        !isTRUE(all.equal(trans(space(z)), tr, tolerance = 1e-6, check.attributes = FALSE))) {
      cli::cli_abort(c("Cannot {what} images on different voxel grids.",
                       "i" = "Argument {n} differs from argument 1 in voxel spacing, origin or orientation."))
    }
  }
  invisible(TRUE)
}

#' .concat4D
#' @keywords internal
#' @noRd
.concat4D <- function(x, y, ...) {
  rest <- list(...)
  objs <- c(list(x, y), rest)
  .check_same_grid(objs)

  D <- dim(x)[1:3]

  rvols <- lapply(rest, function(z) as(z, "matrix"))

  clist <- if (length(rvols) > 0) {
    c(list(as(x, "matrix"), as(y, "matrix")), rvols)
  } else {
    list(as(x, "matrix"), as(y, "matrix"))
  }


  out <- do.call(cbind, clist)

  nvols <- ncol(out)
  new.dim <- c(D, nvols)

  nspace <-
    NeuroSpace(
      new.dim,
      origin = origin(x@space),
      spacing = spacing(x@space),
      axes = axes(x@space),
      trans = trans(x@space)
    )

  volume_labels <- {
    labs <- unlist(lapply(objs, function(obj) {
      if (inherits(obj, "NeuroVec")) {
        cur <- volume_labels(obj)
        if (length(cur) == 0L) rep("", dim(obj)[4]) else cur
      } else if (inherits(obj, "NeuroVol")) {
        ""
      } else {
        character()
      }
    }), use.names = FALSE)

    if (any(nzchar(labs))) labs else character()
  }

  res <- DenseNeuroVec(out, nspace, volume_labels = volume_labels)
  # like sub_vector() and [[, keep the header of the (first) source so TR,
  # units and sform_code reach a later write
  res@header <- .source_nifti_header(x)
  res

}




#' .gridToIndex3D
#' @keywords internal
#' @noRd
.gridToIndex3D <- function(dimensions, voxmat, world = NULL, outside = c("error", "na")) {
  outside <- match.arg(outside)
  if (length(dimensions) != 3) {
    cli::cli_abort("{.arg dimensions} must have length 3, not {length(dimensions)}.")
  }
  if (is.vector(voxmat)) {
    if (length(voxmat) != 3) {
      cli::cli_abort("{.arg voxmat} vector must have length 3, not {length(voxmat)}.")
    }
    voxmat <- matrix(voxmat, 1,3)
  }

  if (ncol(voxmat) != 3) {
    cli::cli_abort("{.arg voxmat} matrix must have 3 columns, not {ncol(voxmat)}.")
  }

  # The C++ path truncates, and NeuroSpace stores affines to 7 significant
  # figures, so a coordinate that is arithmetically an exact voxel centre can
  # arrive as 2.9999985 and truncate to the voxel below. The size of that error
  # grows with the magnitude of the world coordinates -- on the shipped EPI mask
  # (origin 112mm, 3.5mm voxels) it reaches 1.6e-6 grid units -- so the
  # tolerance has to sit above the affine's own precision.
  #
  # 1e-4 of a voxel is four orders of magnitude finer than any spatial intent a
  # caller could have, so genuinely fractional input (2.6) is untouched and
  # still truncates, matching R's own array-indexing behaviour.
  # The snap itself is done in the compiled pass (gridToIndex3DCpp); it is
  # repeated here only on the error path, so the report judges the same
  # coordinates.
  snap <- function(v) {
    # which(): an NA coordinate is left for the range check to report
    near <- which(abs(v - round(v)) < 1e-4)
    v[near] <- round(v[near])
    v
  }

  if (prod(dimensions) > .Machine$integer.max) {
    cli::cli_abort("A grid of {.val {dimensions}} voxels is too large for integer linear indices.")
  }

  # The compiled pass truncates each coordinate toward zero, as R's array
  # indexing does, and returns NA for a row that is not a voxel of the grid.
  # Such a row used to be turned into a linear index all the same: x = dim + 1
  # became x = 1 of the next row, and points further out gave 0, a negative
  # number or an index past the end.
  out <- gridToIndex3DCpp(as.integer(dimensions), voxmat)
  if (anyNA(out) && outside == "error") {
    .abort_grid_outside(snap(voxmat), dimensions, world = world)
  }
  out
}

#' Report grid coordinates that are not voxels of the grid
#'
#' @param vmat one point per row, 1-based grid coordinates
#' @param dimensions the grid dimensions, one per column of \code{vmat}
#' @param world optional matrix of the world coordinates the caller was
#'   given, row for row, so that the message can quote the point as supplied
#' @keywords internal
#' @noRd
.abort_grid_outside <- function(vmat, dimensions, world = NULL) {
  dims <- as.numeric(dimensions)
  upper <- rep(dims + 1, each = nrow(vmat))
  ok <- !is.na(vmat) & vmat >= 1 & vmat < upper
  bad <- which(rowSums(ok) < ncol(vmat))
  first <- bad[1L]
  shown <- if (is.null(world)) vmat else world
  point <- paste(format(as.numeric(shown[first, ]), trim = TRUE), collapse = ", ")
  what <- if (is.null(world)) "Grid coordinates" else "Coordinates"
  cli::cli_abort(c(
    "{what} fall outside the image.",
    "x" = "{length(bad)} of {nrow(vmat)} point{?s} {?is/are} outside; the first is row {first}: ({point}).",
    "i" = "The grid is {paste(dimensions, collapse = ' x ')} voxels."
  ))
}

#' Check that every grid coordinate names a voxel of the grid
#'
#' Coordinates are judged after truncation toward zero, the rule R's own
#' array indexing follows: 7.9 on a 7-voxel axis is voxel 7, 0.5 is not a
#' voxel.
#'
#' @keywords internal
#' @noRd
.check_grid_inside <- function(vmat, dimensions) {
  for (d in seq_along(dimensions)) {
    col <- vmat[, d]
    if (length(col) == 0L) {
      next
    }
    # one range() pass per column rather than a logical matrix
    rng <- if (anyNA(col)) c(NA_real_, NA_real_) else range(col)
    if (is.na(rng[1L]) || rng[1L] < 1 || rng[2L] >= dimensions[d] + 1) {
      .abort_grid_outside(vmat, dimensions)
    }
  }
  invisible(vmat)
}

#' .gridToIndex
#' @keywords internal
#' @noRd
.gridToIndex <- function(dimensions, vmat) {
  vmat <- as.matrix(vmat)
  if (length(dimensions) != ncol(vmat)) {
    cli::cli_abort("length(dimensions) not equal to ncol(vmat): {length(dimensions)} != {ncol(vmat)}.")
  }
  # gridToIndexCpp() does no range check of its own
  .check_grid_inside(vmat, dimensions)

  gridToIndexCpp(as.integer(dimensions), vmat)
}

#' .indexToGrid
#' @keywords internal
#' @noRd
.indexToGrid <- function(idx, array.dim) {
  # min()/max() instead of three full-length logical vectors; with an NA the
  # original expression is kept, so the error is unchanged.
  inside <- if (anyNA(idx) || !is.numeric(idx)) {
    all(idx > 0 & idx <= prod(array.dim))
  } else {
    length(idx) == 0L || (min(idx) > 0 && max(idx) <= prod(array.dim))
  }
  if (!inside) {
    cli::cli_abort("{.arg idx} contains out-of-bounds values (must be in [1, {prod(array.dim)}]).")
  }
  if (length(array.dim) > 5) {
    cli::cli_abort("{.arg array.dim} must have length <= 5, not {length(array.dim)}.")
  }
  indexToGridCpp(idx, array.dim)

}



#' .getRStorage
#' @keywords internal
#' @noRd
.getRStorage <- function(data_type) {
  dtype_upper <- toupper(data_type)
  if (any(dtype_upper == c("BINARY", "BYTE", "UBYTE", "SHORT", "USHORT",
                           "INTEGER", "INT", "UINT", "LONG", "ULONG"))) {
    "integer"
  } else if (any(dtype_upper == c("FLOAT", "DOUBLE"))) {
    "double"
  } else {
	  stop(paste("unrecognized data type", data_type))
  }
}


#' @noRd
.isSigned <- function(data_type) {
  !(toupper(data_type) %in% c("UBYTE", "USHORT", "UINT", "ULONG"))
}



## -------------------------------------------------------------------------
## Optional dependencies
##
## mmap, bigstatsr, RNiftyReg and patchwork are in Suggests so that neuroim2
## installs and loads where they are unavailable (webR, for one, has no
## binaries for mmap or for bigstatsr's rmio/ff dependencies). Every code path
## that needs one calls the matching .require_*() helper first, which stops
## with an install message before any work is done.
## -------------------------------------------------------------------------

#' Is an optional package installed and loadable?
#'
#' The single point that the optional-dependency checks consult, so tests can
#' simulate a missing package by mocking it.
#' @param pkg Package name.
#' @keywords internal
#' @noRd
.pkg_available <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

#' Stop unless an optional package is available
#'
#' @param pkg Package name.
#' @param purpose What the package is needed for, completing "is required
#'   for ...". May contain cli markup; it becomes part of the message template.
#' @param hint Optional further advice (an alternative that works without it).
#' @return \code{TRUE}, invisibly, when the package is available.
#' @keywords internal
#' @noRd
.require_pkg <- function(pkg, purpose, hint = NULL) {
  if (.pkg_available(pkg)) return(invisible(TRUE))
  cli::cli_abort(
    c(paste0("Package {.pkg ", pkg, "} is required for ", purpose, "."),
      "i" = "Install it with {.code install.packages(\"{pkg}\")}.",
      if (!is.null(hint)) c("i" = hint)),
    class = "neuroim2_missing_package",
    call = NULL
  )
}

#' @keywords internal
#' @noRd
.require_mmap <- function() {
  .require_pkg("mmap", "memory-mapped file access",
               "{.fn read_vec} with {.code mode = \"normal\"} (the default) or
                {.code mode = \"filebacked\"} reads the same file without it.")
}

#' @keywords internal
#' @noRd
.require_bigstatsr <- function() {
  .require_pkg("bigstatsr", "file-backed {.cls BigNeuroVec} storage",
               "{.fn read_vec} with {.code mode = \"filebacked\"} reads a file
                on demand without it.")
}

#' @keywords internal
#' @noRd
.require_rniftyreg <- function() {
  .require_pkg("RNiftyReg",
               "resampling an image to another grid ({.fn resample},
                {.fn resample_to}, {.fn deoblique} on an image)")
}

#' @keywords internal
#' @noRd
.require_patchwork <- function(hint = paste(
                                 "Pass {.code assemble = FALSE} to get the",
                                 "panels as a list of ggplot objects instead.")) {
  .require_pkg("patchwork", "assembling a multi-panel figure", hint)
}

#' @keywords internal
#' @noRd
.getMMapMode <- function(code) {
  code <- toupper(code)
  .require_mmap()
  switch(code,
    BYTE   = mmap::int8(),
    UBYTE  = mmap::uint8(),
    SHORT  = mmap::int16(),
    USHORT = mmap::uint16(),
    INT    = mmap::int32(),
    FLOAT  = mmap::real32(),
    DOUBLE = mmap::real64(),
    # `mmap` has no vector type for the remaining widths, so memory mapping is
    # simply unavailable for them; the compiled reader handles them all.
    cli::cli_abort(c(
      "Memory mapping is not available for {.val {code}} data.",
      "i" = "Read the image normally instead (drop {.code mode = \"mmap\"});
             every NIfTI data type is supported on that path."
    ))
  )
}

#' Can this image be memory mapped at all?
#' @keywords internal
#' @noRd
.can_mmap <- function(meta) {
  is.null(.mmap_unavailable_reason(meta))
}


# ---- Data-type lookup tables ------------------------------------------------

#' Named vectors mapping between NIfTI data-type codes, names, and byte sizes.
#'
#' Every fixed-width real datatype in the NIfTI-1/2 standard is here. The names
#' are neuroim2's own labels, not the NIfTI macro names: the historical spellings
#' \code{BYTE}/\code{UBYTE}/\code{SHORT}/\code{INT}/\code{LONG} are signed,
#' unsigned, 16-, 32- and 64-bit respectively, and the \code{U}-prefixed forms
#' are their unsigned counterparts.
#' @keywords internal
#' @noRd
.DATA_CODE_TO_STORAGE <- c(
  "0"    = "UNKNOWN", "1"    = "BINARY", "2"   = "UBYTE",
  "4"    = "SHORT",   "8"    = "INT",    "16"  = "FLOAT",
  "64"   = "DOUBLE",  "256"  = "BYTE",   "512" = "USHORT",
  "768"  = "UINT",    "1024" = "LONG",   "1280" = "ULONG"
)

# BINARY (code 1) is deliberately absent: 1-bit packed data is not read, so
# offering it as an output type would produce files this package cannot open.
.DATA_STORAGE_TO_CODE <- c(
  UNKNOWN = 0L,   UBYTE = 2L,   SHORT  = 4L,
  INT     = 8L,   FLOAT = 16L,  DOUBLE = 64L, BYTE = 256L,
  USHORT  = 512L, UINT  = 768L, LONG   = 1024L, ULONG = 1280L
)

.DATA_TYPE_SIZE <- c(
  BINARY = 1L, BYTE = 1L, UBYTE = 1L, SHORT = 2L, USHORT = 2L,
  INTEGER = 4L, INT = 4L, UINT = 4L, FLOAT = 4L, DOUBLE = 8L,
  LONG = 8L, ULONG = 8L
)

#' Datatype codes the standard defines but neuroim2 deliberately does not read.
#'
#' A \code{NeuroVol} is an array of doubles, so there is nowhere to put a complex
#' or a multi-channel voxel without changing what the class means. Erroring with
#' the reason is better than inventing a projection (a modulus, a luminance) that
#' the caller did not ask for.
#' @keywords internal
#' @noRd
.DATA_CODE_UNSUPPORTED <- c(
  "32"   = "complex-valued (DT_COMPLEX64, two float32 per voxel)",
  "1792" = "complex-valued (DT_COMPLEX128, two float64 per voxel)",
  "2048" = "complex-valued (DT_COMPLEX256, two float128 per voxel)",
  "128"  = "three-channel colour (DT_RGB24)",
  "2304" = "four-channel colour (DT_RGBA32)",
  "1536" = "128-bit floating point (DT_FLOAT128)",
  "1"    = "1-bit packed (DT_BINARY)"
)

#' .getDataStorage
#' @keywords internal
#' @noRd
.getDataStorage <- function(code) {
  key <- as.character(code)
  reason <- .DATA_CODE_UNSUPPORTED[key]
  if (!is.na(reason)) {
    cli::cli_abort(c(
      "NIfTI data-type code {.val {code}} is {unname(reason)}.",
      "x" = "neuroim2 images hold real-valued voxels, so there is no faithful
             representation for this type.",
      "i" = "Convert the file first, e.g. with {.code nibabel} or
             {.code 3dcalc}, and read the result."
    ))
  }
  res <- .DATA_CODE_TO_STORAGE[key]
  if (is.na(res)) {
    cli::cli_abort("Unsupported NIfTI data-type code: {.val {code}}.")
  }
  unname(res)
}

#' .getDataCode
#' @keywords internal
#' @noRd
.getDataCode <- function(data_type) {
  res <- .DATA_STORAGE_TO_CODE[toupper(data_type)]
  if (is.na(res)) {
    cli::cli_abort(c(
      "Unsupported data type: {.val {data_type}}.",
      "i" = "Supported types are
             {.val {setdiff(names(.DATA_STORAGE_TO_CODE), 'UNKNOWN')}}."
    ))
  }
  unname(res)
}

#' .getDataSize
#' @keywords internal
#' @noRd
.getDataSize <- function(data_type) {
  res <- .DATA_TYPE_SIZE[data_type]
  if (is.na(res)) {
    cli::cli_abort("Unrecognized data type: {.val {data_type}}.")
  }
  unname(res)
}

#' .getEndian
#' @keywords internal
#' @noRd
.getEndian <- function(conn) {
  #try little endian
  endian <- "little"

  hsize <- readBin(conn, integer(), 1, endian=endian)
  if (hsize != 348) {
    # might be bigendian
    endian <- "big"
    seek(conn, 0)
    hsize <- readBin(conn, integer(), 1, endian=endian)
    if (hsize != 348) {
      stop("nifti(getEndian): header size is not 348, invalid header.")
    }
  }

  return(endian)
}



#' @keywords internal
#' @noRd
.niftiExt <- function(filetype) {

  extensions <- list()

  if (filetype == "nifti-single") {
    extensions[["header"]]  <- "nii"
    extensions[["data"]] <- "nii"
  }
  else if (filetype == "nifti-pair") {
    extensions[["header"]]  <- "hdr"
    extensions[["data"]] <- "img"
  }
  else if (filetype == "nifti-gz") {
    extensions[["header"]]  <- "nii.gz"
    extensions[["data"]] <- "nii.gz"
  } else {
    stop(paste("unsupported filetype: ", filetype))
  }

  return(extensions)
}

#' Convert a Transformation Matrix to a Quaternion Representation
#'
#' @description
#' Extracts the rotation and scaling components from a 3x3 (or 4x4) transformation
#' matrix, normalizes them, and computes the corresponding quaternion parameters
#' and a sign factor (`qfac`) indicating whether the determinant is negative.
#'
#' @details
#' This function first checks and corrects for zero-length axes in the upper-left
#' corner of the matrix, then normalizes each column to extract the pure rotation.
#' If the determinant of the rotation submatrix is negative, the \code{qfac} is set
#' to \code{-1}, and the third column is negated. Finally, the quaternion parameters
#' (\eqn{a, b, c, d}) are computed following standard NIfTI-1 conventions for
#' representing the rotation in 3D.
#'
#' @param mat A numeric matrix with at least the top-left 3x3 portion containing
#'   rotation/scaling. Often a 4x4 affine transform, but only the 3x3 top-left
#'   submatrix is used in practice.
#'
#' @return A named \code{list} with two elements:
#'   \describe{
#'     \item{\code{quaternion}}{A numeric vector of length 3, \eqn{(b, c, d)},
#'       which—together with \eqn{a} derived internally—represents the rotation.}
#'     \item{\code{qfac}}{Either \code{+1} or \code{-1}, indicating whether the
#'       determinant of the rotation submatrix is positive or negative, respectively.}
#'   }
#'
#' @seealso
#' \code{\link{quaternToMatrix}} for the inverse operation, converting
#' quaternion parameters back to a transform matrix.
#'
#' @references
#' - Cox RW. *Analysis of Functional NeuroImages* (AFNI) and NIfTI-1 quaternion
#'   conventions. \url{https://afni.nimh.nih.gov}
#'
#' @export
matrixToQuatern <- function(mat) {
  xd <- sqrt(drop(crossprod(mat[1:3,1])))
  yd <- sqrt(drop(crossprod(mat[1:3,2])))
  zd <- sqrt(drop(crossprod(mat[1:3,3])))

  if (xd == 0) { mat[1,1] = 1; mat[2:3,1] = 0; xd = 1; }
  if (yd == 0) { mat[2,2] = 1; mat[c(1,3),2] = 0; yd = 1; }
  if (zd == 0) { mat[3,3] = 1; mat[1:2,3] = 0; zd = 1; }

  rmat = mat[1:3, 1:3]
  rmat[,1] = rmat[,1]/xd
  rmat[,2] = rmat[,2]/yd
  rmat[,3] = rmat[,3]/zd

  ####### skipping orthogonalization of columns

  #################################################

  zd = det(rmat)
  qfac = 1

  if (zd > 0) {
    qfac = 1
  } else {
    qfac = -1
    rmat[1:3,3] = -rmat[1:3,3]
  }

  # compute quaternion parameters

  a = rmat[1,1] + rmat[2,2] + rmat[3,3] + 1

  if (a > .5) {
    a = .5 * sqrt(a)
    b = 0.25 * (rmat[3,2]-rmat[2,3]) / a
    c = 0.25 * (rmat[1,3]-rmat[3,1]) / a
    d = 0.25 * (rmat[2,1]-rmat[1,2]) / a
   } else {
     xd = 1.0 + rmat[1,1] - (rmat[2,2]+rmat[3,3])
     yd = 1.0 + rmat[2,2] - (rmat[1,1]+rmat[3,3])
     zd = 1.0 + rmat[3,3] - (rmat[1,1]+rmat[2,2])
     if( xd > 1.0 ){
       b = 0.5 * sqrt(xd)
       c = 0.25* (rmat[1,2]+rmat[2,1]) / b
       d = 0.25* (rmat[1,3]+rmat[3,1]) / b
       a = 0.25* (rmat[3,2]-rmat[2,3]) / b
     } else if( yd > 1.0 ){
       c = 0.5 * sqrt(yd) ;
       b = 0.25* (rmat[1,2]+rmat[2,1]) / c
       d = 0.25* (rmat[2,3]+rmat[3,2]) / c
       a = 0.25* (rmat[1,3]-rmat[3,1]) / c
     } else {
       d = 0.5 * sqrt(zd) ;
       b = 0.25* (rmat[1,3]+rmat[3,1]) / d
       c = 0.25* (rmat[2,3]+rmat[3,2]) / d
       a = 0.25* (rmat[2,1]-rmat[1,2]) / d
     }
     if( a < 0.0 ){ b=-b ; c=-c ; d=-d; a=-a; }
   }

  return(list(quaternion=c(b,c,d), qfac=qfac))

}


#' Convert Quaternion Parameters to a Transformation Matrix
#'
#' @description
#' Given a quaternion \code{(b, c, d)}, a scalar offset (origin), voxel step sizes,
#' and the \code{qfac} sign, reconstructs a 4x4 affine matrix representing rotation,
#' scaling, and translation as used in NIfTI-1.
#'
#' @details
#' This function uses the quaternion formalism common in neuroimaging, adding the
#' offset (translation) into the 4th column, and applying the voxel sizes along
#' each axis. If \code{qfac} is \code{-1}, the \eqn{z} scale is negated. The
#' resulting 4x4 matrix is typically used as an affine transform for voxel-to-world
#' coordinate mapping.
#'
#' @param quat A numeric vector of length 3 containing the quaternion parameters
#'   \eqn{(b, c, d)}. The scalar part \eqn{a} is computed internally.
#' @param origin A numeric vector of length 3 specifying the translation components
#'   (often the real-space origin or offset).
#' @param stepSize A numeric vector of length 3 giving the voxel dimensions along
#'   each axis (e.g., \code{(dx, dy, dz)}).
#' @param qfac Either \code{+1} or \code{-1}, indicating the sign from the
#'   determinant check in \code{\link{matrixToQuatern}}.
#'
#' @return A 4x4 numeric affine transformation matrix. The top-left 3x3 submatrix
#'   encodes rotation and scaling, and the 4th column encodes translation.
#'
#' @seealso
#' \code{\link{matrixToQuatern}} for converting a matrix back to quaternion form.
#'
#' @export
quaternToMatrix <- function(quat, origin, stepSize, qfac) {
  mat <- matrix(0, 4,4)
  mat[4,] <- c(0,0,0,1)

  a <- 1 - sum(quat^2)
  if (a < 1e-07) {
    a <- 1 /(sqrt(sum(quat^2)))
    quat <- quat*a
    a <- 0
  } else {
    a <- sqrt(a)
  }

  stepSize <- ifelse(stepSize > 0, stepSize, 1)
  xd <- stepSize[1]
  yd <- stepSize[2]
  zd <- stepSize[3]

  if (qfac < 0) {
    zd <- -zd
  }

  b <- quat[1]
  c <- quat[2]
  d <- quat[3]


  mat[1,1] <- (a*a+b*b-c*c-d*d) * xd
  mat[1,2] <- 2 * (b*c-a*d)     * yd
  mat[1,3] <- 2 * (b*d+a*c)     * zd
  mat[2,1] <- 2 * (b*c+a*d)     * xd
  mat[2,2] <- (a*a+c*c-b*b-d*d) * yd
  mat[2,3] <- 2 * (c*d-a*b)     * zd
  mat[3,1] <- 2 * (b*d-a*c)     * xd
  mat[3,2] <- 2 * (c*d+a*b)     * yd
  mat[3,3] <- (a*a+d*d-c*c-b*b) * zd

  mat[1:3,4] <- origin

  return(mat)
}
