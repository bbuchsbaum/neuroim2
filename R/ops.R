#' @include all_class.R
NULL
#' @include all_generic.R
NULL

#' Arithmetic and Comparison Operations for Neuroimaging Objects
#'
#' @name neuro-ops
#' @description Methods for performing arithmetic and comparison operations on neuroimaging objects
NULL

#' @keywords internal
#' @noRd
checkDim <- function(e1,e2) {
  d1 <- dim(e1)
  d2 <- dim(e2)
  if (length(d1) != length(d2) || !all(d1 == d2)) {
    cli::cli_abort("Dimensions of operands must match: {.val {dim(e1)}} vs {.val {dim(e2)}}.")
  }
  s1 <- spacing(e1)
  s2 <- spacing(e2)
  if (length(s1) != length(s2) || !all(s1 == s2)) {
    cli::cli_abort("Spacing of operands must match.")
  }

}

#' @keywords internal
#' @noRd
.sparse_summary <- function(values, total_length, generic, ..., na.rm = FALSE) {
  structural_zero <- total_length > length(values)
  if (generic == "prod" && structural_zero) {
    # The product contains a zero. Multiplying the stored values first can
    # overflow to Inf, and Inf * 0 is NaN; the dense array gives 0 unless a
    # stored value is itself NA, NaN or infinite.
    kept <- if (na.rm) values[!is.na(values)] else values
    if (all(is.finite(kept))) return(0)
  }
  if (generic %in% c("min", "max", "range", "prod", "any", "all") &&
      structural_zero) {
    values <- c(values, 0)
  }
  switch(generic,
         sum = sum(values, ..., na.rm = na.rm),
         min = min(values, ..., na.rm = na.rm),
         max = max(values, ..., na.rm = na.rm),
         range = range(values, ..., na.rm = na.rm),
         prod = prod(values, ..., na.rm = na.rm),
         any = any(values, ..., na.rm = na.rm),
         all = all(values, ..., na.rm = na.rm),
         cli::cli_abort("Unsupported summary operation {.val {generic}}."))
}

#' Comparison Operations
#'
#' @name Compare-methods
#' @aliases Compare,DenseNeuroVol,DenseNeuroVol-method
#'          Compare,DenseNeuroVol,numeric-method
#'          Compare,numeric,DenseNeuroVol-method
#'          Compare,SparseNeuroVol,numeric-method
#'          Compare,numeric,SparseNeuroVol-method
#'          Compare,NeuroVec,NeuroVec-method
#' @description Methods for comparing neuroimaging objects.
#'   All volume comparisons return \code{\linkS4class{LogicalNeuroVol}} objects
#'   that preserve spatial metadata.
#'
#' @param e1,e2 Neuroimaging objects or numeric values.
#' @return A \code{\linkS4class{LogicalNeuroVol}} for volume comparisons.
#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="DenseNeuroVol", e2="DenseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(e1@.Data, e2@.Data)
            LogicalNeuroVol(ret, space(e1))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="DenseNeuroVol", e2="numeric"),
          def=function(e1, e2) {
            ret <- callGeneric(e1@.Data, e2)
            LogicalNeuroVol(ret, space(e1))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="numeric", e2="DenseNeuroVol"),
          def=function(e1, e2) {
            ret <- callGeneric(e1, e2@.Data)
            LogicalNeuroVol(ret, space(e2))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="SparseNeuroVol", e2="numeric"),
          def=function(e1, e2) {
            ret <- callGeneric(as.vector(e1@data), e2)
            LogicalNeuroVol(array(ret, dim(e1)), space(e1))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="numeric", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            ret <- callGeneric(e1, as.vector(e2@data))
            LogicalNeuroVol(array(ret, dim(e2)), space(e2))
          })


#' Arithmetic Operations
#'
#' @name Arith-methods
#' @aliases Arith,SparseNeuroVol,SparseNeuroVol-method
#'          Arith,DenseNeuroVec,DenseNeuroVec-method
#'          Arith,SparseNeuroVol,NeuroVol-method
#'          Arith,NeuroVol,SparseNeuroVol-method
#' @description Methods for performing arithmetic operations on neuroimaging objects
#'
#' @param e1,e2 Neuroimaging operands or numeric values.
#' @return A SparseNeuroVol object representing the result of the arithmetic operation.
#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="SparseNeuroVol", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1,e2)
            ret <- callGeneric(e1@data,e2@data)
            if (is.numeric(ret)) {
              # An operator with 0 op 0 != 0 (/, ^, %%, %/%) gives a full-length
              # vector: keep every voxel that is not zero, NaN and NA included.
              nz <- which(ret != 0 | is.na(ret))
              SparseNeuroVol(ret[nz], space(e1), indices=nz)
            } else {
              SparseNeuroVol(ret@x, space(e1), indices=ret@i)
            }

          })


#' @details
#' \strong{ROIVol contract:} element-wise arithmetic requires the same spatial
#' support. Both operands must share the same \code{NeuroSpace} and the same set
#' of voxel coordinates (order may differ). Missing voxels are not treated as
#' zero, and the result does not grow to the union of the two ROIs. Values are
#' aligned by linear voxel index before the operation.
#'
#' @return For the \code{ROIVol} method, an \code{ROIVol} with the same
#'   coordinates as \code{e1}, containing the element-wise result.
#'
#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="ROIVol", e2="ROIVol"),
          def=function(e1, e2) {
            if (!identical(dim(e1@space), dim(e2@space)) ||
                !identical(spacing(e1@space), spacing(e2@space))) {
              cli::cli_abort(
                "{.cls ROIVol} operands must share the same spatial dimensions and spacing."
              )
            }

            idx1 <- as.integer(grid_to_index(e1@space, e1@coords))
            idx2 <- as.integer(grid_to_index(e2@space, e2@coords))
            if (length(idx1) != length(idx2) ||
                !setequal(idx1, idx2)) {
              cli::cli_abort(
                c(
                  "{.cls ROIVol} arithmetic requires the same voxel set in both operands.",
                  "i" = "Got {length(idx1)} and {length(idx2)} voxels; missing voxels are not treated as 0."
                )
              )
            }

            # Align e2 to e1's coordinate order (order-independent same support).
            v2 <- e2@.Data[match(idx1, idx2)]
            res <- callGeneric(e1@.Data, v2)
            ROIVol(space(e1), coords = e1@coords, data = res)
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="DenseNeuroVol", e2="DenseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1,e2)
            ret <- callGeneric(e1@.Data,e2@.Data)
            bv <- DenseNeuroVol(ret, space(e1))
            bv
          })


#' @export
#' @rdname Arith-methods
#' @return A DenseNeuroVec object representing the result of the arithmetic operation.
#' @description Perform an arithmetic operation between two DenseNeuroVec objects.
#' The input DenseNeuroVec objects must have the same dimensions and NeuroSpace objects.
#' The method computes the elementwise arithmetic operation
#' and returns a new DenseNeuroVec object.
setMethod(f="Arith", signature=signature(e1="DenseNeuroVec", e2="DenseNeuroVec"),
          def=function(e1, e2) {

            checkDim(e1,e2)
			      ret <- callGeneric(e1@.Data,e2@.Data)
            DenseNeuroVec(ret, space(e1))
          })




#' @export
#' @rdname Arith-methods
#' @return A DenseNeuroVol object representing the result of the arithmetic operation.
#' @description Perform an arithmetic operation between a SparseNeuroVol object and a NeuroVol object.
#' The input SparseNeuroVol and NeuroVol objects must have the same dimensions.
#' The method performs the arithmetic operation on the non-zero values of the SparseNeuroVol
#' and the corresponding values of the NeuroVol. The result is returned as a new DenseNeuroVol object.
setMethod(f="Arith", signature=signature(e1="SparseNeuroVol", e2="NeuroVol"),
          def=function(e1, e2) {
            checkDim(e1,e2)
            ret <- callGeneric(as.vector(e1@data), as.vector(e2@.Data))
            DenseNeuroVol(ret, space(e1))
          })




#' @export
#' @rdname Arith-methods
#' @return A DenseNeuroVol object representing the result of the arithmetic operation.
#' @description Perform an arithmetic operation between a NeuroVol object and a SparseNeuroVol object.
#' The input NeuroVol and SparseNeuroVol objects must have the same dimensions.
#' The method performs the arithmetic operation on the values of the NeuroVol and the non-zero values
#' of the SparseNeuroVol. The result is returned as a new DenseNeuroVol object.
setMethod(f="Arith", signature=signature(e1="NeuroVol", e2="SparseNeuroVol"),
            def=function(e1, e2) {
              checkDim(e1,e2)
              ret <- callGeneric(as.vector(e1@.Data), as.vector(e2@data))
              DenseNeuroVol(ret, space(e1))
      })




#' @export
#' @rdname Arith-methods
setMethod(f="Arith", signature=signature(e1="SparseNeuroVec", e2="SparseNeuroVec"),
          def=function(e1, e2) {
            checkDim(e1, e2)

            # Global voxel indices for each sparse vector
            idx1 <- indices(e1)
            idx2 <- indices(e2)
            union_idx <- sort(unique(c(idx1, idx2)))

            if (length(union_idx) == 0) {
              stop("Resulting SparseNeuroVec has no non-zero elements.")
            }

            # Allocate result-aligned matrices (rows=time, cols=union voxels)
            n_time <- nrow(e1@data)
            res1 <- matrix(0, nrow = n_time, ncol = length(union_idx))
            res2 <- matrix(0, nrow = n_time, ncol = length(union_idx))

            res1[, match(idx1, union_idx)] <- e1@data
            res2[, match(idx2, union_idx)] <- e2@data

            ret <- callGeneric(res1, res2)

            # The result's support is the union of the two masks. Pruning
            # columns that are zero at every time point used to drop any voxel
            # with an NA (colSums() of it is NA), zeroing its finite values,
            # and made x - x an error.
            mask_dims <- space(e1)@dim[1:3]
            new_mask <- array(FALSE, mask_dims)
            new_mask[union_idx] <- TRUE

            SparseNeuroVec(data = ret,
                           space = space(e1),
                           mask = new_mask,
                           orientation = "time_x_voxels")
          })


#' @export
#' @rdname Arith-methods
#' @return A DenseNeuroVec object representing the result of the arithmetic operation.
#' @description Perform an arithmetic operation between two NeuroVec objects.
#' The input NeuroVec objects must have the same dimensions.
#' The method performs the arithmetic operation on the elements of the NeuroVec objects.
#' The result is returned as a new DenseNeuroVec object.
setMethod(f="Arith", signature=signature(e1="NeuroVec", e2="NeuroVec"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(as.matrix(e1), as.matrix(e2))
            DenseNeuroVec(ret, space(e1))

          })

#' Arithmetic Operations for NeuroVec and NeuroVol
#'
#' This function performs arithmetic operations on a NeuroVec object and a
#' NeuroVol object.
#'
#' @return A DenseNeuroVec object resulting from the arithmetic operation.
#'
#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="NeuroVec", e2="NeuroVol"),
		  def=function(e1, e2) {
			  if (!all(dim(e1)[1:3] == dim(e2))) {
				  stop("cannot perform arithmetic operation on arguments with different
               spatial dimensions")
			  }

			  ret <- callGeneric(as.matrix(e1), as.vector(as.dense(e2)@.Data))
			  DenseNeuroVec(ret, space(e1))


		  })

#' Arithmetic Operations for NeuroVol and NeuroVec
#'
#' This function performs arithmetic operations on a NeuroVol object and a
#' NeuroVec object.
#'
#' @return A DenseNeuroVec object resulting from the arithmetic operation.
#'
#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="NeuroVol", e2="NeuroVec"),
          def=function(e1, e2) {
            if (!all(dim(e1) == dim(e2)[1:3])) {
              stop("cannot perform arithmetic operation on arguments with
                    different spatial dimensions")
            }

            ret <- callGeneric(as.vector(as.dense(e1)@.Data), as.matrix(e2))
            DenseNeuroVec(ret, space(e2))
          })



#' Summary Methods for Neuroimaging Objects
#'
#' Methods for the \code{Summary} group generic (e.g., \code{sum}, \code{min},
#' \code{max}, \code{range}, \code{prod}, \code{any}, \code{all}) applied to
#' neuroimaging data objects.
#'
#' @name Summary-methods
#' @aliases Summary,SparseNeuroVec-method Summary,SparseNeuroVol-method
#'   Summary,DenseNeuroVol-method
#' @param x A neuroimaging object (SparseNeuroVec, SparseNeuroVol, or DenseNeuroVol)
#' @param ... Additional arguments passed to methods
#' @param na.rm Logical indicating whether to remove NA values before computation
#' @return The result of the summary operation
#'
#' @examples
#' # Create a simple volume
#' vol <- DenseNeuroVol(array(1:27, c(3,3,3)),
#'                      NeuroSpace(c(3L,3L,3L), c(1,1,1)))
#' sum(vol)
#' range(vol)
#'
#' @export
#' @rdname Summary-methods
setMethod(f="Summary", signature=signature(x="SparseNeuroVec"),
		def=function(x, ..., na.rm = FALSE) {
			.sparse_summary(as.vector(x@data), prod(dim(x)), .Generic, ..., na.rm = na.rm)
		})

#' @export
#' @rdname Summary-methods
setMethod(f="Summary", signature=signature(x="SparseNeuroVol"),
    def=function(x, ..., na.rm = FALSE) {
      .sparse_summary(x@data@x, prod(dim(x)), .Generic, ..., na.rm = na.rm)
    })

#' @export
#' @rdname Summary-methods
setMethod(f="Summary", signature=signature(x="DenseNeuroVol"),
    def=function(x, ..., na.rm = FALSE) {
      callGeneric(x@.Data, ..., na.rm = na.rm)
    })

# ---- Temporal Mean for NeuroVec types ----------------------------------------

#' Temporal Mean of a NeuroVec
#'
#' Computes the voxel-wise mean across the 4th dimension (time), returning
#' a 3D \code{\linkS4class{DenseNeuroVol}} or \code{\linkS4class{SparseNeuroVol}}.
#'
#' @param x A \code{\linkS4class{NeuroVec}} object.
#' @param ... Additional arguments (currently unused).
#' @param na.rm Logical; if \code{TRUE}, missing values are omitted before
#'   computing the temporal mean at each voxel.
#' @return A \code{\linkS4class{NeuroVol}} containing the temporal mean at
#'   each voxel.
#'
#' @examples
#' bspace <- NeuroSpace(c(10, 10, 10, 20), c(1, 1, 1))
#' dat <- array(rnorm(10 * 10 * 10 * 20), c(10, 10, 10, 20))
#' vec <- DenseNeuroVec(dat, bspace)
#' mean_vol <- mean(vec)
#' dim(mean_vol)  # 10 10 10
#'
#' @name mean-methods
#' @rdname mean-methods
#' @aliases mean,DenseNeuroVec-method mean,SparseNeuroVec-method
#'   mean,NeuroVec-method
#' @export
setMethod("mean", signature(x = "DenseNeuroVec"), function(x, ..., na.rm = FALSE) {
  d <- dim(x)
  # .rowMeans takes the dimensions as arguments, so nothing is reshaped and
  # nothing is copied; matrix() duplicated the entire payload first.
  DenseNeuroVol(.rowMeans(x@.Data, prod(d[1:3]), d[4], na.rm = na.rm),
                drop_dim(space(x)))
})

#' @rdname mean-methods
#' @export
setMethod("mean", signature(x = "SparseNeuroVec"), function(x, ..., na.rm = FALSE) {
  vals <- colMeans(x@data, na.rm = na.rm)
  idx  <- indices(x)
  SparseNeuroVol(vals, drop_dim(space(x)), indices = idx)
})

#' @rdname mean-methods
#' @export
setMethod("mean", signature(x = "NeuroVec"), function(x, ..., na.rm = FALSE) {
  d <- dim(x)
  M <- as.matrix(x)  # voxels x time
  DenseNeuroVol(rowMeans(M, na.rm = na.rm), drop_dim(space(x)))
})


#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="NeuroVec", e2="NeuroVec"),
          def=function(e1, e2) {
            checkDim(e1,e2)
            ret <- if (inherits(e1, "DenseNeuroVec") && inherits(e2, "DenseNeuroVec")) {
              callGeneric(e1@.Data, e2@.Data)
            } else {
              out <- callGeneric(as.matrix(e1), as.matrix(e2))
              dim(out) <- dim(e1)
              out
            }
            .as_vec_result(e1, ret)
          })


# ---- Scalar Arith for DenseNeuroVol ----------------------------------------

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="DenseNeuroVol", e2="numeric"),
          def=function(e1, e2) {
            ret <- callGeneric(e1@.Data, e2)
            DenseNeuroVol(ret, space(e1))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="DenseNeuroVol"),
          def=function(e1, e2) {
            ret <- callGeneric(e1, e2@.Data)
            DenseNeuroVol(ret, space(e2))
          })


# ---- Scalar Arith for SparseNeuroVol ---------------------------------------

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="SparseNeuroVol", e2="numeric"),
          def=function(e1, e2) {
            ret <- callGeneric(as.vector(e1@data), e2)
            DenseNeuroVol(ret, space(e1))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            ret <- callGeneric(e1, as.vector(e2@data))
            DenseNeuroVol(ret, space(e2))
          })


# ---- ClusteredNeuroVol Arith (warns about cluster loss) --------------------

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="ClusteredNeuroVol", e2="ClusteredNeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="ClusteredNeuroVol", e2="numeric"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), e2)
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="ClusteredNeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(e1, as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="ClusteredNeuroVol", e2="NeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="NeuroVol", e2="ClusteredNeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), as.dense(e2))
          })


# ---- Logic Operations (& and |) for NeuroVol types -------------------------

#' Logic Operations for Neuroimaging Volumes
#'
#' @name Logic-methods
#' @aliases Logic,DenseNeuroVol,DenseNeuroVol-method
#'          Logic,SparseNeuroVol,SparseNeuroVol-method
#'          Logic,SparseNeuroVol,NeuroVol-method
#'          Logic,NeuroVol,SparseNeuroVol-method
#'          Logic,NeuroVol,logical-method
#'          Logic,logical,NeuroVol-method
#' @description Methods for performing logical operations (\code{&} and
#'   \code{|}) on neuroimaging volume objects. Results are always returned as
#'   \code{\linkS4class{LogicalNeuroVol}} objects that preserve spatial metadata.
#'
#' @param e1,e2 Neuroimaging volume objects or logical values.
#' @return A \code{\linkS4class{LogicalNeuroVol}}.
#'
#' @examples
#' sp <- NeuroSpace(c(5L, 5L, 5L), c(1, 1, 1))
#' v1 <- DenseNeuroVol(array(sample(0:1, 125, replace = TRUE), c(5, 5, 5)), sp)
#' v2 <- DenseNeuroVol(array(sample(0:1, 125, replace = TRUE), c(5, 5, 5)), sp)
#' intersection <- v1 & v2
#' union_mask  <- v1 | v2
#'
#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="DenseNeuroVol", e2="DenseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(e1@.Data, e2@.Data)
            LogicalNeuroVol(ret, space(e1))
          })

#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="SparseNeuroVol", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(as.vector(e1@data), as.vector(e2@data))
            LogicalNeuroVol(array(ret, dim(e1)), space(e1))
          })

#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="SparseNeuroVol", e2="NeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(as.vector(e1@data), as.vector(as.dense(e2)@.Data))
            LogicalNeuroVol(array(ret, dim(e1)), space(e1))
          })

#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="NeuroVol", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            ret <- callGeneric(as.vector(as.dense(e1)@.Data), as.vector(e2@data))
            LogicalNeuroVol(array(ret, dim(e1)), space(e1))
          })

#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="NeuroVol", e2="logical"),
          def=function(e1, e2) {
            ret <- callGeneric(as.dense(e1)@.Data, e2)
            LogicalNeuroVol(ret, space(e1))
          })

#' @rdname Logic-methods
#' @export
setMethod(f="Logic", signature=signature(e1="logical", e2="NeuroVol"),
          def=function(e1, e2) {
            ret <- callGeneric(e1, as.dense(e2)@.Data)
            LogicalNeuroVol(ret, space(e2))
          })


# ---- Logical NOT (!) for NeuroVol types ------------------------------------

#' Logical Negation for Neuroimaging Volumes
#'
#' @name not-methods
#' @aliases !,DenseNeuroVol-method !,SparseNeuroVol-method
#' @description Logical negation (\code{!}) for neuroimaging volumes. Returns a
#'   \code{\linkS4class{LogicalNeuroVol}} where non-zero voxels become
#'   \code{FALSE} and zero voxels become \code{TRUE}.
#'
#' @param x A neuroimaging volume object.
#' @return A \code{\linkS4class{LogicalNeuroVol}}.
#'
#' @examples
#' sp <- NeuroSpace(c(5L, 5L, 5L), c(1, 1, 1))
#' mask <- LogicalNeuroVol(array(sample(c(TRUE, FALSE), 125, replace = TRUE),
#'                               c(5, 5, 5)), sp)
#' inv <- !mask
#'
#' @rdname not-methods
#' @export
setMethod(f="!", signature=signature(x="DenseNeuroVol"),
          def=function(x) {
            LogicalNeuroVol(!x@.Data, space(x))
          })

#' @rdname not-methods
#' @export
setMethod(f="!", signature=signature(x="SparseNeuroVol"),
          def=function(x) {
            LogicalNeuroVol(array(!as.vector(x@data), dim(x)), space(x))
          })


# ---- NeuroVec with a scalar, unary operators, Math, Summary ------------------
#
# Rule for every NeuroVec class: the result is a NeuroVec on the same space.
# A DenseNeuroVec stays dense. A SparseNeuroVec stays sparse (same mask) when
# the operation maps 0 to 0, so the values outside the mask are unchanged;
# otherwise, and for every other class (memory-mapped, file-backed, big,
# sequence, clustered), the data are read into a DenseNeuroVec. Comparisons
# return a DenseNeuroVec holding logical values.

#' @keywords internal
#' @noRd
.as_vec_result <- function(x, data) {
  DenseNeuroVec(data, space(x), label = x@label, volume_labels = x@volume_labels)
}

#' @keywords internal
#' @noRd
.maps_zero_to_zero <- function(z) {
  length(z) == 1L && !is.na(z) && z == 0
}

#' @details
#' \strong{NeuroVec with a number:} \code{vec op x} and \code{x op vec}
#' return a \code{NeuroVec} on the same space for every \code{NeuroVec}
#' class. A \code{DenseNeuroVec} stays dense; a \code{SparseNeuroVec} stays
#' sparse, with the same mask, when \code{0 op x} is \code{0} (as for
#' \code{vec * 2}), and is returned as a \code{DenseNeuroVec} otherwise
#' (as for \code{vec + 1}); every other class is read into a
#' \code{DenseNeuroVec}. Unary \code{-} and \code{+} follow the same rule.
#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="DenseNeuroVec", e2="numeric"),
          def=function(e1, e2) {
            .as_vec_result(e1, callGeneric(e1@.Data, e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="DenseNeuroVec"),
          def=function(e1, e2) {
            .as_vec_result(e2, callGeneric(e1, e2@.Data))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="SparseNeuroVec", e2="numeric"),
          def=function(e1, e2) {
            if (.maps_zero_to_zero(callGeneric(0, e2))) {
              e1@data <- callGeneric(e1@data, e2)
              return(e1)
            }
            callGeneric(as.dense(e1), e2)
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="SparseNeuroVec"),
          def=function(e1, e2) {
            if (.maps_zero_to_zero(callGeneric(e1, 0))) {
              e2@data <- callGeneric(e1, e2@data)
              return(e2)
            }
            callGeneric(e1, as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="NeuroVec", e2="numeric"),
          def=function(e1, e2) {
            callGeneric(as.dense(e1), e2)
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="numeric", e2="NeuroVec"),
          def=function(e1, e2) {
            callGeneric(e1, as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="NeuroVec", e2="missing"),
          def=function(e1, e2) {
            # unary minus or plus: 0L - x and 0L + x, so integer storage stays
            # integer as it does for -<integer array> (a double stays double)
            callGeneric(0L, e1)
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="SparseNeuroVol", e2="missing"),
          def=function(e1, e2) {
            if (.Generic == "-") {
              e1@data@x <- -e1@data@x
            }
            e1
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="SparseNeuroVol", e2="ClusteredNeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), as.dense(e2))
          })

#' @rdname Arith-methods
#' @export
setMethod(f="Arith", signature=signature(e1="ClusteredNeuroVol", e2="SparseNeuroVol"),
          def=function(e1, e2) {
            warning("Arithmetic on ClusteredNeuroVol: cluster structure is not preserved")
            callGeneric(as.dense(e1), as.dense(e2))
          })

#' @details
#' \strong{NeuroVec comparisons} (with a number or with another
#' \code{NeuroVec}) return a \code{DenseNeuroVec} holding logical values, on
#' the space of the first image operand.
#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="DenseNeuroVec", e2="numeric"),
          def=function(e1, e2) {
            .as_vec_result(e1, callGeneric(e1@.Data, e2))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="numeric", e2="DenseNeuroVec"),
          def=function(e1, e2) {
            .as_vec_result(e2, callGeneric(e1, e2@.Data))
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="NeuroVec", e2="numeric"),
          def=function(e1, e2) {
            callGeneric(as.dense(e1), e2)
          })

#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="numeric", e2="NeuroVec"),
          def=function(e1, e2) {
            callGeneric(e1, as.dense(e2))
          })

#' @details
#' \strong{Volumes of different classes} (sparse with dense, sparse with
#' sparse, clustered) are compared through their dense form and return a
#' \code{LogicalNeuroVol}.
#' @rdname Compare-methods
#' @export
setMethod(f="Compare", signature=signature(e1="NeuroVol", e2="NeuroVol"),
          def=function(e1, e2) {
            checkDim(e1, e2)
            callGeneric(as.dense(e1), as.dense(e2))
          })


#' Mathematical functions on neuroimaging objects
#'
#' Methods for the \code{Math} and \code{Math2} group generics
#' (\code{abs}, \code{sqrt}, \code{exp}, \code{log}, \code{round},
#' \code{signif}, ...).
#'
#' The result is an image on the same space. A dense image stays dense. A
#' sparse image (\code{SparseNeuroVec}, \code{SparseNeuroVol}) stays sparse
#' when the function maps 0 to 0 (\code{abs}, \code{sqrt}, \code{round}) and
#' is returned dense otherwise (\code{exp}, \code{cos}). Memory-mapped,
#' file-backed, big and sequence vectors are read into a
#' \code{DenseNeuroVec}. The cumulative functions (\code{cumsum},
#' \code{cumprod}, \code{cummax}, \code{cummin}) return a plain vector in
#' array order, as they do for a base array.
#'
#' @param x A \code{NeuroVec} or \code{SparseNeuroVol}.
#' @param digits Number of digits for \code{round} and \code{signif}.
#' @return An image of the same space (see Details), or a plain vector for the
#'   cumulative functions.
#' @name Math-methods
#' @aliases Math,NeuroVec-method Math,SparseNeuroVec-method
#'   Math,SparseNeuroVol-method Math2,NeuroVec-method
#'   Math2,SparseNeuroVec-method Math2,SparseNeuroVol-method
#' @examples
#' sp <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
#' vec <- DenseNeuroVec(array(-11:12, c(2, 2, 2, 3)), sp)
#' abs(vec)
#' round(vec / 3, 1)
#' @rdname Math-methods
#' @export
setMethod(f="Math", signature=signature(x="NeuroVec"),
          def=function(x) {
            if (startsWith(.Generic, "cum")) {
              return(callGeneric(as.vector(x)))
            }
            .as_vec_result(x, callGeneric(as.array(x)))
          })

#' @rdname Math-methods
#' @export
setMethod(f="Math", signature=signature(x="SparseNeuroVec"),
          def=function(x) {
            if (!startsWith(.Generic, "cum") && .maps_zero_to_zero(callGeneric(0))) {
              x@data <- callGeneric(x@data)
              return(x)
            }
            callGeneric(as.dense(x))
          })

#' @rdname Math-methods
#' @export
setMethod(f="Math", signature=signature(x="SparseNeuroVol"),
          def=function(x) {
            if (startsWith(.Generic, "cum")) {
              return(callGeneric(as.vector(x)))
            }
            if (.maps_zero_to_zero(callGeneric(0))) {
              x@data@x <- callGeneric(x@data@x)
              return(x)
            }
            DenseNeuroVol(callGeneric(as.array(x)), space(x))
          })

#' @rdname Math-methods
#' @export
setMethod(f="Math2", signature=signature(x="NeuroVec"),
          def=function(x, digits) {
            .as_vec_result(x, callGeneric(as.array(x), digits))
          })

#' @rdname Math-methods
#' @export
setMethod(f="Math2", signature=signature(x="SparseNeuroVec"),
          def=function(x, digits) {
            x@data <- callGeneric(x@data, digits)
            x
          })

#' @rdname Math-methods
#' @export
setMethod(f="Math2", signature=signature(x="SparseNeuroVol"),
          def=function(x, digits) {
            x@data@x <- callGeneric(x@data@x, digits)
            x
          })

#' @details \code{Summary} on any other \code{NeuroVec} (memory-mapped,
#'   file-backed, big, sequence) works on all voxel values, zero outside any
#'   mask, as on the dense array.
#' @rdname Summary-methods
#' @export
setMethod(f="Summary", signature=signature(x="NeuroVec"),
          def=function(x, ..., na.rm = FALSE) {
            callGeneric(as.vector(x), ..., na.rm = na.rm)
          })

#' @rdname Summary-methods
#' @export
setMethod(f="Summary", signature=signature(x="DenseNeuroVec"),
          def=function(x, ..., na.rm = FALSE) {
            callGeneric(x@.Data, ..., na.rm = na.rm)
          })

#' @details \code{!} on a \code{NeuroVec} returns a \code{DenseNeuroVec}
#'   holding logical values.
#' @rdname not-methods
#' @export
setMethod(f="!", signature=signature(x="NeuroVec"),
          def=function(x) {
            .as_vec_result(x, !as.array(x))
          })

#' Missing values in neuroimaging objects
#'
#' \code{is.na()} on any \code{NeuroVec} or \code{SparseNeuroVol} returns a
#' plain logical array of the image's dimensions, as it does for a
#' \code{DenseNeuroVol}.
#'
#' @param x A \code{NeuroVec} or \code{SparseNeuroVol}.
#' @return A logical array with \code{dim(x)}.
#' @name is.na-methods
#' @aliases is.na,NeuroVec-method is.na,SparseNeuroVol-method
#' @rdname is.na-methods
#' @export
setMethod(f="is.na", signature=signature(x="NeuroVec"),
          def=function(x) is.na(as.array(x)))

#' @rdname is.na-methods
#' @export
setMethod(f="is.na", signature=signature(x="SparseNeuroVol"),
          def=function(x) is.na(as.array(x)))

#' @details \code{mean()} on a \code{SparseNeuroVol} is the mean over all
#'   voxels of the grid, zero outside the stored voxels, as for the dense
#'   volume.
#' @rdname mean-methods
#' @export
setMethod("mean", signature(x = "SparseNeuroVol"), function(x, ..., na.rm = FALSE) {
  mean(as.vector(x), na.rm = na.rm)
})

#' Number of voxels in a SparseNeuroVol
#'
#' @param x A \code{SparseNeuroVol}.
#' @return \code{prod(dim(x))}, as \code{length()} of the dense volume.
#' @rdname length-methods
#' @export
setMethod("length", signature(x = "SparseNeuroVol"), function(x) {
  as.integer(prod(dim(x)))
})
