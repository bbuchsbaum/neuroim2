#' @param space A \code{\linkS4class{NeuroSpace}} defining the spatial grid.
#' @param indices One-based linear indices of the voxels to include in the mask.
#'   The constructor sorts the indices and removes duplicates.
#' @return An \code{IndexLookupVol} object.
#' @examples
#' x <- IndexLookupVol(NeuroSpace(c(4, 4, 1)), c(16, 7, 7))
#' indices(x)                # 7, 16
#' lookup(x, c(1, 7, 16))    # 0, 1, 2
#' coords(x, c(1, 7, 16))    # (3, 2, 1) and (4, 4, 1)
#'
#' @importFrom methods new
#'
#' @export
#' @rdname IndexLookupVol-class
IndexLookupVol <- function(space, indices) {
  if (!inherits(space, "NeuroSpace")) {
    cli::cli_abort("{.arg space} must be a {.cls NeuroSpace} object.")
  }
  if (!is.numeric(indices) || !all(is.finite(indices))) {
    cli::cli_abort("{.arg indices} must be a vector of finite numeric values.")
  }

  # Convert to integer and validate range
  indices <- as.integer(indices)
  nels <- prod(dim(space)[1:3])
  if (!all(indices >= 1) || !all(indices <= nels)) {
    cli::cli_abort("{.arg indices} must be within the range of the space dimensions [1, {nels}].")
  }

  new("IndexLookupVol", space = space, indices = indices)
}

#' Initialize an IndexLookupVol Object
#'
#' @description
#' Internal method to initialize an IndexLookupVol object with proper validation
#' and mapping setup.
#'
#' @param .Object The IndexLookupVol object to initialize
#' @param space A \code{\linkS4class{NeuroSpace}} object
#' @param indices An integer vector of indices
#'
#' @return An initialized IndexLookupVol object
#'
#' @keywords internal
#' @noRd
setMethod(f = "initialize",
          signature = signature("IndexLookupVol"),
          def = function(.Object, space, indices) {
            # Ensure indices are unique and sorted
            indices <- sort(unique(as.integer(indices)))

            .Object@space <- space
            .Object@indices <- indices

            # Create reverse mapping
            nels <- prod(dim(space)[1:3])
            map <- integer(nels)
            map[indices] <- seq_along(indices)
            .Object@map <- map

            .Object
          })

#' @export
#' @rdname indices-methods
setMethod(f = "indices",
          signature = signature(x = "IndexLookupVol"),
          def = function(x) {
            x@indices
          })

#' @export
#' @rdname lookup
setMethod(f = "lookup",
          signature = signature(x = "IndexLookupVol", i = "numeric"),
          def = function(x, i) {
            if (!is.numeric(i)) {
              cli::cli_abort("{.arg i} must be a vector of finite numeric values.")
            }
            if (anyNA(i)) {
              cli::cli_abort("{.arg i} must be a vector of finite numeric values.")
            }

            i <- as.integer(i)
            # as.integer() maps non-finite values (Inf/NaN) to NA.
            if (anyNA(i)) {
              cli::cli_abort("{.arg i} must be a vector of finite numeric values.")
            }

            nels <- prod(dim(x@space)[1:3])
            if (length(i) > 0L) {
              rng <- range(i)
              if (rng[1L] < 1L || rng[2L] > nels) {
                cli::cli_abort("{.arg i} must be within the range of the space dimensions [1, {nels}].")
              }
            }

            x@map[i]
          })

#' Get Space from an IndexLookupVol Object
#'
#' @description
#' Retrieves the NeuroSpace object associated with an IndexLookupVol object.
#'
#' @param x An \code{\linkS4class{IndexLookupVol}} object
#'
#'
#' @examples
#' space <- NeuroSpace(c(64, 64, 64), c(1, 1, 1), c(0, 0, 0))
#' ilv <- IndexLookupVol(space, c(1:100))
#' space(ilv)  # Get the associated NeuroSpace object
#'
#'
#' @export
#' @rdname space-methods
setMethod(f = "space",
          signature = signature(x = "IndexLookupVol"),
          def = function(x) {
            x@space
          })

#' @export
#' @rdname coords
setMethod(f = "coords",
          signature = signature(x = "IndexLookupVol"),
          def = function(x, i) {
            if (missing(i)) {
              i <- indices(x)
            } else {
              if (!is.numeric(i) || !all(is.finite(i))) {
                stop("'i' must be a vector of finite numeric values")
              }
              # lookup() validates the spatial range. Only use the mask
              # positions to filter the original full-grid indices.
              i <- as.integer(i)
              i <- i[lookup(x, i) != 0L]
            }

            # A mask is spatial even when its image has a time dimension.
            .indexToGrid(i, dim(x@space)[1:3])
          })


#' @export
#' @rdname show-methods
setMethod("show", "IndexLookupVol", function(object) {
  n <- length(object@indices)
  nz <- sum(object@indices != 0)
  show_header("IndexLookupVol", paste(nz, "/", n, "mapped"))
  show_field("Total Indices", format(n, big.mark = ","))
  show_field("Non-zero", paste0(format(nz, big.mark = ","),
             " (", round(100 * nz / max(n, 1), 1), "%)"))
  show_field("Map Entries", length(object@map))
})
