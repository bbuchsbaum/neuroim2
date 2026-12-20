#' @include all_class.R
NULL

#' Downsampling Methods for Neuroimaging Objects
#'
#' @name neuro-downsample
#' @description Methods for downsampling neuroimaging objects to lower spatial resolution
NULL

#' Calculate new dimensions for downsampling
#' @keywords internal
#' @noRd
calculate_downsample_dims <- function(current_dims, current_spacing, 
                                     spacing = NULL, factor = NULL, outdim = NULL) {
  
  # current_dims should be 4D (x, y, z, t)
  spatial_dims <- current_dims[1:3]
  time_dim <- current_dims[4]
  
  if (!is.null(spacing)) {
    # Validate spacing values
    if (length(spacing) != 3) {
      stop("spacing must be a numeric vector of length 3")
    }
    if (any(spacing <= 0)) {
      stop("spacing values must be positive")
    }
    
    # Downsample to achieve target spacing
    # New dims = old dims * (old spacing / new spacing)
    new_spatial_dims <- round(spatial_dims * (current_spacing[1:3] / spacing))
    new_spatial_dims <- pmax(new_spatial_dims, 1) # Ensure at least 1 voxel
    
  } else if (!is.null(factor)) {
    # Downsample by factor
    if (length(factor) == 1) {
      factor <- rep(factor, 3)
    }
    if (any(factor <= 0) || any(factor > 1)) {
      stop("factor must be between 0 (exclusive) and 1 (inclusive)")
    }
    new_spatial_dims <- round(spatial_dims * factor)
    new_spatial_dims <- pmax(new_spatial_dims, 1)
    
  } else if (!is.null(outdim)) {
    # Check aspect ratio preservation
    if (length(outdim) != 3) {
      stop("outdim must have exactly 3 values for spatial dimensions")
    }
    
    # Calculate the implied factors
    factors <- outdim / spatial_dims
    
    # Check if aspect ratios are preserved (within tolerance)
    factor_range <- range(factors)
    mean_factor <- mean(factors)
    
    # Check for zero mean (which would happen if outdim has zeros)
    if (mean_factor == 0) {
      stop("Output dimensions cannot be zero")
    }
    
    if ((factor_range[2] - factor_range[1]) / mean_factor > 0.01) {
      warning("Output dimensions do not preserve aspect ratios. Using uniform scaling based on smallest dimension.")
      # Use the smallest factor to preserve aspect ratio
      uniform_factor <- min(factors)
      new_spatial_dims <- round(spatial_dims * uniform_factor)
    } else {
      new_spatial_dims <- outdim
    }
    new_spatial_dims <- pmax(new_spatial_dims, 1)
    
  } else {
    stop("Must specify one of: spacing, factor, or outdim")
  }
  
  # Return 4D dimensions with preserved time
  c(new_spatial_dims, time_dim)
}

#' Affine of a box-downsampled grid
#'
#' Output voxel \code{k} (0-based) is the mean of the input interval
#' \code{[k * f, (k + 1) * f)} along each axis, in units where input voxel
#' \code{j} occupies \code{[j, j + 1)} and \code{f = old_n / new_n}. The
#' centre of that block is input voxel coordinate \code{k * f + (f - 1) / 2},
#' so the output affine is the input affine composed with that scaling and
#' shift. The outer faces of the field of view stay where they were.
#'
#' @keywords internal
#' @noRd
.downsample_affine <- function(trans, old_dims, new_dims) {
  f <- old_dims[1:3] / new_dims[1:3]
  block <- diag(4)
  diag(block)[1:3] <- f
  block[1:3, 4] <- (f - 1) / 2
  trans %*% block
}

#' NeuroSpace of a box-downsampled image
#' @keywords internal
#' @noRd
.downsample_space <- function(current_space, new_dims) {
  current_dims <- dim(current_space)
  current_spacing <- current_space@spacing
  new_spacing <- current_spacing[1:3] * (current_dims[1:3] / new_dims[1:3])
  new_trans <- .downsample_affine(current_space@trans, current_dims, new_dims)

  # keep the spacing of any trailing (time) axis
  if (length(current_spacing) > 3) {
    new_spacing <- c(new_spacing, current_spacing[-(1:3)])
  }

  NeuroSpace(
    dim = new_dims,
    spacing = new_spacing,
    origin = new_trans[1:3, 4],
    axes = current_space@axes,
    trans = new_trans
  )
}

#' Overlap of each input voxel with each output block along one axis
#'
#' Returns, for every input voxel that overlaps an output block, the block and
#' the length of the overlap, with the same block edges as the compiled dense
#' kernel (\code{downsample_3d_cpp}): block \code{k} covers
#' \code{[(k - 1) * f, k * f)}.
#'
#' @keywords internal
#' @noRd
.downsample_axis_overlap <- function(old_n, new_n) {
  f <- old_n / new_n
  hi <- seq_len(new_n) * f
  lo <- hi - f
  w <- outer(seq_len(old_n), hi, pmin) - outer(seq_len(old_n) - 1, lo, pmax)
  # A block edge that should fall on a voxel edge can miss it by rounding;
  # such slivers must not pull a neighbouring voxel into the block.
  w[w < 1e-9] <- 0
  ij <- which(w > 0, arr.ind = TRUE)
  ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
  list(
    block = unname(ij[, 2]),
    weight = w[ij],
    first = match(seq_len(old_n), ij[, 1]),
    count = tabulate(ij[, 1], nbins = old_n)
  )
}

#' @keywords internal
#' @noRd
.downsample_sparse_neurovec <- function(x, new_dims) {
  current_dims <- dim(x)
  spatial_dims <- current_dims[1:3]
  nt <- current_dims[4]
  input_idx <- indices(x)
  input_coords <- arrayInd(input_idx, .dim = spatial_dims)

  if (nrow(input_coords) == 0L) {
    stop("Cannot downsample a SparseNeuroVec with an empty mask.")
  }

  # Each in-mask voxel contributes to every output block it overlaps, weighted
  # by the overlap volume: the same fractional box as the dense kernel, taken
  # over in-mask voxels only.
  voxel <- seq_len(nrow(input_coords))
  weight <- rep(1, length(voxel))
  block <- matrix(0L, nrow = length(voxel), ncol = 3L)
  for (ax in 1:3) {
    ov <- .downsample_axis_overlap(spatial_dims[ax], new_dims[ax])
    coord <- input_coords[voxel, ax]
    n_rep <- ov$count[coord]
    expand <- rep(seq_along(voxel), n_rep)
    pos <- ov$first[coord][expand] + sequence(n_rep) - 1L
    voxel <- voxel[expand]
    weight <- weight[expand] * ov$weight[pos]
    block <- block[expand, , drop = FALSE]
    block[, ax] <- ov$block[pos]
  }

  linear_idx <- 1 +
    (block[, 1] - 1) +
    (block[, 2] - 1) * new_dims[1] +
    (block[, 3] - 1) * new_dims[1] * new_dims[2]
  kept_linear_idx <- sort(unique(linear_idx))

  overlap <- Matrix::sparseMatrix(
    i = voxel,
    j = match(linear_idx, kept_linear_idx),
    x = weight,
    dims = c(nrow(input_coords), length(kept_linear_idx))
  )
  out_data <- as.matrix(x@data %*% overlap)
  out_data <- out_data / rep(Matrix::colSums(overlap), each = nt)
  dimnames(out_data) <- NULL

  out_mask <- array(FALSE, dim = new_dims[1:3])
  out_mask[kept_linear_idx] <- TRUE

  new_space <- .downsample_space(space(x), new_dims)

  SparseNeuroVec(out_data, new_space, out_mask, label = x@label,
                 orientation = "time_x_voxels")
}

#' Downsample a DenseNeuroVec
#'
#' @rdname downsample-methods
#' @param x A DenseNeuroVec object to downsample
#' @param spacing Target voxel spacing (numeric vector of length 3)
#' @param factor Downsampling factor (single value or vector of length 3, between 0 and 1)
#' @param outdim Target output dimensions (numeric vector of length 3)
#' @param method Downsampling method (currently only "box" for box averaging)
#'
#' @examples
#' # Create a sample 4D image
#' data <- array(rnorm(64*64*32*10), dim = c(64, 64, 32, 10))
#' space <- NeuroSpace(dim = c(64, 64, 32, 10), 
#'                     origin = c(0, 0, 0),
#'                     spacing = c(2, 2, 2))
#' nvec <- DenseNeuroVec(data, space)
#'
#' # Downsample by factor
#' nvec_down1 <- downsample(nvec, factor = 0.5)
#' 
#' # Downsample to target spacing
#' nvec_down2 <- downsample(nvec, spacing = c(4, 4, 4))
#' 
#' # Downsample to target dimensions
#' nvec_down3 <- downsample(nvec, outdim = c(32, 32, 16))
#'
#' @export
setMethod(f="downsample", signature=signature("DenseNeuroVec"),
          def=function(x, spacing=NULL, factor=NULL, outdim=NULL, method="box") {
            
            # Validate method parameter
            if (method != "box") {
              stop("Only 'box' method is currently supported")
            }
            
            # Validate input is 4D
            if (length(dim(x)) != 4) {
              stop("Input must be a 4D DenseNeuroVec object")
            }
            
            if (sum(!is.null(spacing), !is.null(factor), !is.null(outdim)) != 1) {
              stop("Exactly one of 'spacing', 'factor', or 'outdim' must be specified")
            }
            
            # Get current dimensions and spacing
            current_dims <- dim(x)
            current_space <- space(x)
            current_spacing <- current_space@spacing
            
            # Calculate new dimensions
            new_dims <- calculate_downsample_dims(current_dims, current_spacing,
                                                 spacing, factor, outdim)
            
            # Perform downsampling using C++ function
            downsampled_data <- downsample_4d_cpp(as.array(x), 
                                                 as.integer(new_dims),
                                                 as.integer(current_dims))
            
            # New grid: voxel sizes scale with the block size and the origin
            # moves to the centre of the first block
            new_space <- .downsample_space(current_space, new_dims)
            
            # Return new DenseNeuroVec
            DenseNeuroVec(downsampled_data, new_space, label=x@label)
          })

#' Downsample a SparseNeuroVec
#'
#' @rdname downsample-methods
#' @export
setMethod(f = "downsample", signature = signature(x = "SparseNeuroVec"),
          def = function(x, spacing = NULL, factor = NULL, outdim = NULL, method = "box") {
            if (method != "box") {
              stop("Only 'box' method is currently supported")
            }

            if (length(dim(x)) != 4) {
              stop("Input must be a 4D SparseNeuroVec object")
            }

            if (sum(!is.null(spacing), !is.null(factor), !is.null(outdim)) != 1) {
              stop("Exactly one of 'spacing', 'factor', or 'outdim' must be specified")
            }

            current_dims <- dim(x)
            current_spacing <- space(x)@spacing
            new_dims <- calculate_downsample_dims(
              current_dims,
              current_spacing,
              spacing,
              factor,
              outdim
            )

            .downsample_sparse_neurovec(x, new_dims)
          })

#' Downsample a NeuroVec
#'
#' @rdname downsample-methods
#' @export
setMethod(f="downsample", signature=signature("NeuroVec"),
          def=function(x, spacing=NULL, factor=NULL, outdim=NULL, method="box") {
            # Memory-mapped, file-backed, big and sequence vectors: read the
            # data into a DenseNeuroVec and downsample that. Calling the
            # generic on `x` itself re-entered this method until the C stack
            # ran out. (SparseNeuroVec has its own method.)
            callGeneric(as.dense(x), spacing, factor, outdim, method)
          })

#' Calculate new dimensions for 3D downsampling
#' @keywords internal
#' @noRd
calculate_downsample_dims_3d <- function(current_dims, current_spacing, 
                                        spacing = NULL, factor = NULL, outdim = NULL) {
  
  # current_dims should be 3D (x, y, z)
  spatial_dims <- current_dims
  
  if (!is.null(spacing)) {
    # Validate spacing values
    if (length(spacing) != 3) {
      stop("spacing must be a numeric vector of length 3")
    }
    if (any(spacing <= 0)) {
      stop("spacing values must be positive")
    }
    
    # Downsample to achieve target spacing
    # New dims = old dims * (old spacing / new spacing)
    new_spatial_dims <- round(spatial_dims * (current_spacing[1:3] / spacing))
    new_spatial_dims <- pmax(new_spatial_dims, 1) # Ensure at least 1 voxel
    
  } else if (!is.null(factor)) {
    # Downsample by factor
    if (length(factor) == 1) {
      factor <- rep(factor, 3)
    }
    if (any(factor <= 0) || any(factor > 1)) {
      stop("factor must be between 0 (exclusive) and 1 (inclusive)")
    }
    new_spatial_dims <- round(spatial_dims * factor)
    new_spatial_dims <- pmax(new_spatial_dims, 1)
    
  } else if (!is.null(outdim)) {
    # Check aspect ratio preservation
    if (length(outdim) != 3) {
      stop("outdim must have exactly 3 values for spatial dimensions")
    }
    
    # Calculate the implied factors
    factors <- outdim / spatial_dims
    
    # Check if aspect ratios are preserved (within tolerance)
    factor_range <- range(factors)
    mean_factor <- mean(factors)
    
    # Check for zero mean (which would happen if outdim has zeros)
    if (mean_factor == 0) {
      stop("Output dimensions cannot be zero")
    }
    
    if ((factor_range[2] - factor_range[1]) / mean_factor > 0.01) {
      warning("Output dimensions do not preserve aspect ratios. Using uniform scaling based on smallest dimension.")
      # Use the smallest factor to preserve aspect ratio
      uniform_factor <- min(factors)
      new_spatial_dims <- round(spatial_dims * uniform_factor)
    } else {
      new_spatial_dims <- outdim
    }
    new_spatial_dims <- pmax(new_spatial_dims, 1)
    
  } else {
    stop("Must specify one of: spacing, factor, or outdim")
  }
  
  # Return 3D dimensions
  new_spatial_dims
}

#' Downsample a DenseNeuroVol
#'
#' @rdname downsample-methods
#' @param x A DenseNeuroVol object to downsample
#' @param spacing Target voxel spacing (numeric vector of length 3)
#' @param factor Downsampling factor (single value or vector of length 3, between 0 and 1)
#' @param outdim Target output dimensions (numeric vector of length 3)
#' @param method Downsampling method (currently only "box" for box averaging)
#'
#' @examples
#' # Create a sample 3D volume
#' data <- array(rnorm(64*64*32), dim = c(64, 64, 32))
#' space <- NeuroSpace(dim = c(64, 64, 32), 
#'                     origin = c(0, 0, 0),
#'                     spacing = c(2, 2, 2))
#' vol <- DenseNeuroVol(data, space)
#'
#' # Downsample by factor
#' vol_down1 <- downsample(vol, factor = 0.5)
#' 
#' # Downsample to target spacing
#' vol_down2 <- downsample(vol, spacing = c(4, 4, 4))
#' 
#' # Downsample to target dimensions
#' vol_down3 <- downsample(vol, outdim = c(32, 32, 16))
#'
#' @export
setMethod(f="downsample", signature=signature("DenseNeuroVol"),
          def=function(x, spacing=NULL, factor=NULL, outdim=NULL, method="box") {
            
            # Validate method parameter
            if (method != "box") {
              stop("Only 'box' method is currently supported")
            }
            
            # Validate input is 3D
            if (length(dim(x)) != 3) {
              stop("Input must be a 3D DenseNeuroVol object")
            }
            
            if (sum(!is.null(spacing), !is.null(factor), !is.null(outdim)) != 1) {
              stop("Exactly one of 'spacing', 'factor', or 'outdim' must be specified")
            }
            
            # Get current dimensions and spacing
            current_dims <- dim(x)
            current_space <- space(x)
            current_spacing <- current_space@spacing[1:3]  # Take only spatial spacing
            
            # Calculate new dimensions
            new_dims <- calculate_downsample_dims_3d(current_dims, current_spacing,
                                                    spacing, factor, outdim)
            
            # Perform downsampling using C++ function
            downsampled_data <- downsample_3d_cpp(as.array(x), 
                                                 as.integer(new_dims),
                                                 as.integer(current_dims))
            
            # New grid: voxel sizes scale with the block size and the origin
            # moves to the centre of the first block
            new_space <- .downsample_space(current_space, new_dims)
            
            # Return new DenseNeuroVol
            DenseNeuroVol(downsampled_data, new_space, label=x@label)
          })

#' Downsample a NeuroVol
#'
#' @rdname downsample-methods
#' @export
setMethod(f="downsample", signature=signature("NeuroVol"),
          def=function(x, spacing=NULL, factor=NULL, outdim=NULL, method="box") {
            # Any other volume class (sparse, clustered, ROI): downsample its
            # dense form. Calling the generic on `x` itself recursed forever.
            dense <- as.dense(x)
            if (!is(dense, "DenseNeuroVol")) {
              stop("downsample() needs a volume that can be converted with as.dense().")
            }
            callGeneric(dense, spacing, factor, outdim, method)
          })
