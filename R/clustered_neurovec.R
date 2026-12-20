#' ClusteredNeuroVec: Cluster-aware 4D neuroimaging data
#'
#' @description
#' `ClusteredNeuroVec` creates a 4D array-like object where voxels are grouped into clusters,
#' with one time-series per cluster. All voxels within a cluster share the same time-series,
#' making it ideal for parcellated analyses (e.g., Schaefer-Yeo parcellations).
#'
#' @param x Either a `NeuroVec` object to be reduced by clusters, or a pre-computed 
#'   numeric matrix of cluster time-series (T x K, where T=time points, K=clusters)
#' @param cvol A `ClusteredNeuroVol` object defining the cluster assignments
#' @param FUN Reduction function to aggregate voxels within clusters (default: mean).
#'   Common choices include \code{mean}, \code{median}, or custom functions.
#' @param weights Optional numeric vector of per-voxel weights for weighted aggregation.
#'   Must have length equal to the number of non-zero voxels in the mask.
#' @param label Optional character label for the object (default: "")
#'
#' @return A \code{ClusteredNeuroVec} object containing:
#' \describe{
#'   \item{cvol}{The input ClusteredNeuroVol defining cluster structure}
#'   \item{ts}{A TxK matrix of cluster time-series (T=timepoints, K=clusters)}
#'   \item{cl_map}{Integer vector giving, for each voxel, the column of \code{ts}
#'     that holds its cluster (0 outside the mask). Columns are the clusters in
#'     increasing id order.}
#'   \item{label}{Character label for the object}
#' }
#'
#' @details
#' This class implements array-like 4D access while storing data efficiently as a TxK matrix
#' instead of the full voxel x time representation. Each cluster's time-series is computed by
#' applying the aggregation function (\code{FUN}) to all voxels within that cluster.
#' 
#' The object supports standard NeuroVec operations:
#' \itemize{
#'   \item Indexing: \code{x[,,,t]} to extract 3D volumes at time t
#'   \item Series extraction: \code{series(x, i, j, k)} for time-series at voxel (i,j,k)
#'   \item Matrix conversion: \code{as.matrix(x)} to get the TxK cluster matrix
#' }
#' 
#' Single-voxel clusters are handled efficiently without aggregation overhead.
#'
#' @seealso 
#' \code{\link{ClusteredNeuroVol}} for creating cluster assignments,
#' \code{\link{cluster_searchlight_series}} for cluster-based searchlight analysis,
#' \code{\link{series}} for extracting time-series
#'
#' @export
#' @examples
#' # Create synthetic 4D data (10x10x10 volume, 20 timepoints)
#' sp4 <- NeuroSpace(c(10,10,10,20), c(1,1,1))
#' arr <- array(rnorm(10*10*10*20), dim=c(10,10,10,20))
#' vec <- NeuroVec(arr, sp4)
#' 
#' # Create a mask covering the central region
#' sp3 <- NeuroSpace(c(10,10,10), c(1,1,1))
#' mask_arr <- array(FALSE, dim=c(10,10,10))
#' mask_arr[3:8, 3:8, 3:8] <- TRUE
#' mask <- LogicalNeuroVol(mask_arr, sp3)
#' 
#' # Assign voxels to 5 random clusters
#' n_voxels <- sum(mask_arr)
#' clusters <- sample(1:5, n_voxels, replace=TRUE)
#' cvol <- ClusteredNeuroVol(mask, clusters)
#' 
#' # Create clustered representation
#' cv <- ClusteredNeuroVec(vec, cvol)
#' 
#' # Access like a regular NeuroVec
#' vol_t1 <- cv[,,,1]  # 3D volume at time 1
#' ts <- series(cv, 5, 5, 5)  # time-series at voxel (5,5,5)
#' 
#' # Get cluster time-series matrix
#' cluster_matrix <- as.matrix(cv)  # T x K matrix
#' dim(cluster_matrix)  # 20 x 5
ClusteredNeuroVec <- function(x, cvol, FUN = mean, weights = NULL, label = "") {
  stopifnot(inherits(cvol, "ClusteredNeuroVol"))
  
  # Get 3D space from mask
  sp3 <- space(cvol)
  
  if (inherits(x, "NeuroVec")) {
    # Map every voxel to the column of `ts` that holds its cluster
    cl_map <- .cluster_column_map(cvol)

    # Special handling for single-voxel clusters
    # Get unique cluster IDs
    unique_clusters <- sort(unique(cvol@clusters))
    K <- length(unique_clusters)
    T <- dim(x)[4]
    
    # Initialize result matrix
    ts <- matrix(NA_real_, T, K)
    
    # Process each cluster
    for (k in seq_along(unique_clusters)) {
      voxel_indices <- which(cl_map == k)
      
      if (length(voxel_indices) == 1) {
        # Single voxel - extract directly
        ts[, k] <- series(x, voxel_indices)
      } else if (length(voxel_indices) > 1) {
        # Multiple voxels - use FUN to aggregate
        voxel_series <- series(x, voxel_indices, drop = FALSE)
        ts[, k] <- apply(voxel_series, 1, FUN)
      }
    }
    
  } else if (is.matrix(x)) {
    # Pre-computed matrix provided
    stopifnot(is.numeric(x))
    ts <- x

    K <- length(unique(cvol@clusters))
    if (ncol(ts) != K) {
      cli::cli_abort(c(
        "{.arg x} must have one column per cluster.",
        i = "{.arg cvol} has {K} cluster{?s}; {.arg x} has {ncol(ts)} column{?s}."
      ))
    }

    # Map every voxel to the column of `ts` that holds its cluster
    cl_map <- .cluster_column_map(cvol)

  } else {
    stop("x must be a NeuroVec or numeric matrix")
  }
  
  # Create a 4D space with time dimension
  # Use the 3D space from cvol and add the time dimension
  dims_3d <- dim(sp3)
  dims_4d <- c(dims_3d, nrow(ts))
  
  # Create a 4D NeuroSpace with the same spatial properties as sp3
  space_4d <- NeuroSpace(dims_4d, 
                        spacing = spacing(sp3),
                        origin = origin(sp3),
                        axes = sp3@axes,
                        trans = sp3@trans)
  
  new("ClusteredNeuroVec",
      cvol = cvol,
      ts = ts,
      cl_map = as.integer(cl_map),
      label = as.character(label),
      space = space_4d)
}

# Voxel -> column of the cluster time-series matrix (0 outside the mask).
#
# The matrix has one column per cluster in increasing id order, so the map
# holds each voxel's position in that order, not its cluster id. The two
# coincide only when the ids are exactly 1..K; atlas labels, a parcellation
# cut down by a mask, and the output of sub_clusters() are not.
#' @keywords internal
#' @noRd
.cluster_column_map <- function(cvol) {
  cl_map <- integer(prod(dim(space(cvol))))
  nz <- which(values(cvol@mask) != 0L)
  cl_map[nz] <- match(cvol@clusters, sort(unique(cvol@clusters)))
  cl_map
}

#' @rdname series-methods
#' @export
setMethod("series", 
          signature(x="ClusteredNeuroVec", i="numeric"),
          function(x, i, j, k, ...) {
            sp3 <- space(x@cvol)
            dims <- dim(sp3)

            # Same rule as the `[` method below: truncate toward zero, then
            # require a voxel of the grid. Without the check the arithmetic
            # wraps, and i = dim + 1 reads the first voxel of the next row.
            i <- as.integer(i); j <- as.integer(j); k <- as.integer(k)
            if (anyNA(i) || anyNA(j) || anyNA(k) ||
                any(i < 1L | i > dims[1]) || any(j < 1L | j > dims[2]) ||
                any(k < 1L | k > dims[3])) {
              cli::cli_abort(c(
                "Voxel coordinates fall outside the volume.",
                i = "The volume is {.val {dims}}."
              ))
            }

            # Convert grid coordinates to linear index
            idx <- ((k-1) * dims[1] * dims[2]) + ((j-1) * dims[1]) + i
            
            # Column(s) of the cluster matrix; 0 for a voxel in no cluster
            cid <- x@cl_map[idx]
            
            if (any(cid == 0L)) {
              # Outside mask - return NA time-series
              out <- matrix(NA_real_, nrow(x@ts), length(cid))
              if (any(cid > 0L)) {
                out[, cid > 0L] <- x@ts[, cid[cid > 0L], drop = FALSE]
              }
              return(drop(out))
            }
            
            x@ts[, cid, drop = TRUE]
          })

#' @rdname space-methods
#' @export
setMethod("space", "ClusteredNeuroVec", function(x) {
  # The constructor stores the 4-D space with the parcellation's origin and
  # affine; rebuilding one from dims and spacing here discarded both.
  x@space
})

#' @rdname dim-methods
#' @export
setMethod("dim", "ClusteredNeuroVec", function(x) {
  c(dim(space(x@cvol)), nrow(x@ts))
})

#' @rdname ndim-methods
#' @export
setMethod("ndim", "ClusteredNeuroVec", function(x) 4L)

#' @rdname length-methods
#' @export
setMethod("length", signature(x = "ClusteredNeuroVec"), function(x) {
  nrow(x@ts)
})

#' Get Labels from ClusteredNeuroVec
#' 
#' @param object A ClusteredNeuroVec object
#' @rdname labels-methods
#' @export
setMethod("labels", "ClusteredNeuroVec", function(object) object@label)

#' @rdname num_clusters-methods
#' @export
setMethod("num_clusters", "ClusteredNeuroVec", function(x) ncol(x@ts))

#' @rdname mean-methods
#' @details For a \code{ClusteredNeuroVec}, the mean volume holds each
#'   cluster's mean over time in every voxel of that cluster and \code{NA}
#'   outside the clusters, as \code{x[,,,t]} does. It used to return
#'   \code{NA} with a warning, while the other 4-D classes returned the mean
#'   volume.
#' @export
setMethod("mean", signature(x = "ClusteredNeuroVec"), function(x, ..., na.rm = FALSE) {
  sp3 <- space(x@cvol)
  out <- array(NA_real_, dim = dim(sp3))
  nz <- which(x@cl_map > 0)
  out[nz] <- colMeans(x@ts, na.rm = na.rm)[x@cl_map[nz]]
  DenseNeuroVol(out, sp3)
})

#' @rdname as.matrix-methods
#' @param by For ClusteredNeuroVec: controls the conversion target.
#' Defaults to "cluster" to return a TxK matrix of cluster time-series.
#' "voxel" is reserved for future use.
#' @export
setMethod("as.matrix", signature(x = "ClusteredNeuroVec"),
          function(x, by = c("cluster", "voxel")) {
            by <- match.arg(by)
            if (by == "cluster") {
              # Return T x K matrix with cluster labels as column names
              m <- x@ts
              lm <- x@cvol@label_map
              # Columns are the clusters in increasing id order; name each
              # after its own id, not after the position in label_map.
              ids <- sort(unique(x@cvol@clusters))
              pos <- if (length(lm)) match(ids, unlist(lm, use.names = FALSE)) else NA
              if (length(lm) == ncol(m) && !anyNA(pos) && !is.null(names(lm))) {
                colnames(m) <- names(lm)[pos]
              } else {
                colnames(m) <- paste0("Cluster_", seq_len(ncol(m)))
              }
              m
            } else {
              stop("by='voxel' not yet implemented for ClusteredNeuroVec")
            }
          })

#' @rdname centroids-methods
#' @export
setMethod("centroids", "ClusteredNeuroVec", 
          function(x, type = c("center_of_mass", "medoid")) {
            centroids(x@cvol, type = type)
          })

#' @rdname values-methods
#' @export
setMethod("values", "ClusteredNeuroVec", function(x) {
  x@ts
})

#' @description For a \code{ClusteredNeuroVec}, \code{x[,,,t]} with one time
#'   point returns the volume (a \code{NeuroVol}) in which every voxel holds
#'   its cluster's value at \code{t} and voxels outside the clusters are
#'   \code{NA}; with several time points (or \code{drop = FALSE}) it returns
#'   a 4D array, and \code{x[]} returns the whole 4D array.
#' @rdname extractor4d
#' @export
setMethod("[", signature(x = "ClusteredNeuroVec", i = "missing", j = "missing"),
          function(x, i, j, k, m, ..., drop = TRUE) {
            # One definition (HEALTH-11): an older copy in array_like.R, shadowed
            # by this one through the Collate order, took several time points
            # and a missing m; this one returned a NeuroVol for one time point.
            if (!missing(k)) {
              cli::cli_abort("{.code x[, , k, t]} is not supported for a {.cls ClusteredNeuroVec}; use {.code x[, , , t]}.")
            }
            nt <- nrow(x@ts)
            if (missing(m)) m <- seq_len(nt)
            if (!is.numeric(m) || anyNA(m) || any(m < 1 | m >= nt + 1)) {
              cli::cli_abort("{.arg m} must index time points 1 to {nt}.")
            }
            m <- as.integer(m)

            sp3 <- space(x@cvol)
            d3 <- dim(sp3)
            nz <- which(x@cl_map > 0)
            cid <- x@cl_map[nz]

            if (length(m) == 1L && drop) {
              vol_data <- array(NA_real_, dim = d3)
              vol_data[nz] <- x@ts[m, cid]
              return(NeuroVol(vol_data, sp3))
            }
            nsp <- prod(d3)
            out <- array(NA_real_, dim = c(d3, length(m)))
            for (t in seq_along(m)) {
              out[nz + (t - 1) * nsp] <- x@ts[m[t], cid]
            }
            out
          })

#' @rdname extractor4d
#' @export
setMethod("[", signature(x = "ClusteredNeuroVec", i = "numeric", j = "numeric"),
          function(x, i, j, k, m, ..., drop = TRUE) {
            # Extract specific voxel time-series value(s)
            stopifnot(length(i) == length(j), length(i) == length(k))
            
            sp3 <- space(x@cvol)
            dims <- dim(sp3)
            
            # Truncate toward zero first, as R's own array indexing does, so
            # that a fractional coordinate is handled the same way wherever it
            # lands: 2.7 and 6.5 both name voxel 2 and 6, and only the truncated
            # value is bounds-checked. Checking before truncating would have
            # accepted 2.7 and rejected 6.5 on a 6-voxel axis.
            i <- as.integer(i); j <- as.integer(j); k <- as.integer(k)
            if (anyNA(i) || anyNA(j) || anyNA(k) ||
                any(i < 1L | i > dims[1]) || any(j < 1L | j > dims[2]) ||
                any(k < 1L | k > dims[3])) {
              cli::cli_abort(c(
                "Voxel coordinates fall outside the volume.",
                i = "The volume is {.val {dims}}."
              ))
            }
            # A negative or zero `m` would be read as R's drop-these-rows
            # indexing by the matrix subset below, where the scalar loop it
            # replaced would have errored.
            if (length(m) && (anyNA(m) || any(m < 1) || any(m > nrow(x@ts)))) {
              cli::cli_abort(c(
                "{.arg m} must index timepoints of the series.",
                i = "There {?is/are} {nrow(x@ts)} timepoint{?s}."
              ))
            }

            # Convert grid coordinates to linear indices
            idx <- ((k-1) * dims[1] * dims[2]) + ((j-1) * dims[1]) + i

            # Get cluster IDs
            cids <- x@cl_map[idx]

            # One matrix subset rather than a scalar loop over timepoints x
            # voxels. Voxels belonging to no cluster (id 0) keep their NA
            # column; `m` and `cids` may each contain repeats, which matrix
            # indexing handles directly.
            result <- matrix(NA_real_, length(m), length(idx))
            in_cluster <- which(cids > 0)
            if (length(in_cluster)) {
              result[, in_cluster] <- x@ts[m, cids[in_cluster], drop = FALSE]
            }
            
            if (drop) {
              drop(result)
            } else {
              result
            }
          })

#' @export
#' @importFrom stats median
#' @rdname show-methods
setMethod("show", "ClusteredNeuroVec", function(object) {
  d <- dim(object@cvol)
  nc <- num_clusters(object@cvol)
  nt <- nrow(object@ts)
  show_header("ClusteredNeuroVec", paste(nc, "clusters x", nt, "timepoints"))
  show_rule("Spatial")
  show_field("Dimensions", paste(d, collapse = " x "))
  show_field("Spacing", paste(round(spacing(object@cvol), 3), collapse = " x "), " mm")
  show_rule("Cluster Data")
  show_field("Clusters", nc)
  show_field("Time Points", nt)
  sizes <- table(object@cvol@clusters)
  show_field("Cluster Sizes", sprintf("min=%d, median=%d, max=%d",
             min(sizes), as.integer(median(sizes)), max(sizes)))
  show_field("Size", format_mem(object))
})


# ---- sub_clusters for ClusteredNeuroVec ------------------------------------

#' @rdname sub_clusters
#' @export
setMethod("sub_clusters", signature(x = "ClusteredNeuroVec", ids = "integer"),
          function(x, ids, ...) {
            new_cvol <- sub_clusters(x@cvol, ids)

            # Map selected IDs to their old column positions in x@ts
            old_ids <- sort(unique(x@cvol@clusters))
            col_indices <- match(sort(unique(ids)), old_ids)
            new_ts <- x@ts[, col_indices, drop = FALSE]

            # Renumber the kept columns 1:K_new. `cl_map` holds column
            # positions, not cluster ids, so it is matched against the old
            # positions; comparing it with the ids unmapped every voxel as
            # soon as the two differed (any second call).
            new_cl_map <- match(x@cl_map, col_indices, nomatch = 0L)

            new("ClusteredNeuroVec",
                cvol = new_cvol,
                ts = new_ts,
                cl_map = new_cl_map,
                label = x@label,
                space = x@space)
          })

#' @rdname sub_clusters
#' @export
setMethod("sub_clusters", signature(x = "ClusteredNeuroVec", ids = "numeric"),
          function(x, ids, ...) sub_clusters(x, as.integer(ids)))

#' @rdname sub_clusters
#' @export
setMethod("sub_clusters", signature(x = "ClusteredNeuroVec", ids = "character"),
          function(x, ids, ...) {
            lm <- x@cvol@label_map
            found <- ids %in% names(lm)
            if (!all(found)) {
              stop("cluster names not found: ", paste(ids[!found], collapse = ", "))
            }
            int_ids <- as.integer(unlist(lm[ids]))
            sub_clusters(x, int_ids)
          })
