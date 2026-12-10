#' @param x A \code{CiftiImage} returned by \code{read_cifti()}.
#' @param maps Map, scalar, or series indices.  \code{NULL} selects all maps.
#' @param grayordinates One-based dense-grayordinate indices.  \code{NULL}
#'   selects all grayordinates in scope. If a structure is supplied, every
#'   explicit index must belong to it. Order and duplicates are preserved.
#' @param structure Optional CIFTI structure name, with or without the
#'   \code{CIFTI_STRUCTURE_} prefix.
#' @export
#' @rdname read_cifti
cifti_values <- function(x, maps = NULL, grayordinates = NULL, structure = NULL) {
  if (!methods::is(x, "CiftiImage")) {
    cli::cli_abort("{.arg x} must be a {.cls CiftiImage}.")
  }

  dims <- dim(x)
  header <- x@header
  maps <- .cifti_indices(maps, dims[1L], "maps")
  grays <- .cifti_indices(grayordinates, dims[2L], "grayordinates")
  if (!is.null(structure)) {
    keep <- .cifti_structure_indices(cifti_structures(x), structure)
    if (is.null(grayordinates)) {
      grays <- keep
    } else {
      outside <- grays[!grays %in% keep]
      if (length(outside)) {
        cli::cli_abort("Grayordinate {outside[1L]} is outside structure {.val {structure}}.")
      }
    }
  }

  bytes <- header$bitpix / 8
  expected <- header$vox_offset + prod(as.double(dims)) * bytes
  stat <- file.info(x@path, extra_cols = FALSE)
  if (is.na(stat$size) || stat$size < expected) {
    cli::cli_abort("CIFTI payload is truncated: {x@path} needs {expected - header$vox_offset} bytes starting at byte {header$vox_offset}. File size is {stat$size}.")
  }
  original <- header$source_stat
  if (!is.null(original) && (stat$size != original$size || stat$mtime != original$mtime)) {
    cli::cli_abort("CIFTI source has changed since opening. Reopen {.path {x@path}}.")
  }
  if (!length(maps) || !length(grays)) {
    return(matrix(numeric(), nrow = length(maps), ncol = length(grays)))
  }

  ordered_maps <- if (is.unsorted(maps, strictly = TRUE)) sort(unique(maps)) else maps
  ordered_grays <- if (is.unsorted(grays, strictly = TRUE)) sort(unique(grays)) else grays
  values <- .cifti_read_selected(x, ordered_maps, ordered_grays)
  axis <- x@axes$measurements
  if (axis$type == "label") {
    .cifti_validate_label_values(values, ordered_maps, axis$label_tables)
  }
  if (identical(maps, ordered_maps) && identical(grays, ordered_grays)) return(values)
  values[match(maps, ordered_maps), match(grays, ordered_grays), drop = FALSE]
}

.cifti_indices <- function(index, n, arg) {
  if (is.null(index)) return(seq_len(n))
  if (!is.numeric(index) || is.object(index) || !is.null(dim(index)) ||
      any(!is.finite(index)) || any(index != trunc(index))) {
    cli::cli_abort("{.arg {arg}} must contain finite one-based integer indices.")
  }
  if (any(index < 1L | index > n)) {
    cli::cli_abort("{.arg {arg}} contains indices outside 1..{n}.")
  }
  as.integer(index)
}

.cifti_structure_name <- function(structure) {
  if (!is.character(structure) || length(structure) != 1L || is.na(structure) || !nzchar(structure)) {
    cli::cli_abort("{.arg structure} must be one non-empty CIFTI structure name.")
  }
  name <- toupper(structure)
  if (!startsWith(name, "CIFTI_STRUCTURE_")) name <- paste0("CIFTI_STRUCTURE_", name)
  name
}

.cifti_structure_indices <- function(structures, structure) {
  name <- .cifti_structure_name(structure)
  hit <- which(toupper(structures$structure) == name)
  if (!length(hit)) cli::cli_abort("CIFTI structure {.val {structure}} is not present.")
  unlist(Map(function(offset, count) seq.int(as.integer(offset) + 1L,
                                             length.out = as.integer(count)),
             structures$offset[hit], structures$count[hit]), use.names = FALSE)
}

# Empty selections have already returned. Both selectors are sorted and unique.
# Physically, each column contains all positions on the fast file axis.
.cifti_read_selected <- function(x, maps, grays) {
  h <- x@header
  map_fast <- x@axes$brain_dimension == 1L
  fast <- if (map_fast) maps else grays
  slow <- if (map_fast) grays else maps
  n_fast <- as.double(h$dimensions[6L])
  capacity <- floor(.cifti_payload_block_bytes / (h$bitpix / 8))
  out <- matrix(NA_real_, length(maps), length(grays))
  con <- file(x@path, "rb")
  on.exit(close(con))

  # In standard layout a grayordinate range streams in full; in reversed
  # layout we can also batch complete neighboring maps when all grays are used.
  whole <- map_fast || length(fast) == n_fast
  if (whole && n_fast <= capacity) {
    batch <- floor(capacity / n_fast)
    for (run in .cifti_runs(slow)) {
      for (first in seq.int(run[1L], run[2L], by = batch)) {
        cols <- seq.int(first, min(run[2L], first + batch - 1))
        data <- .cifti_read_elements(con, h, (slow[first] - 1) * n_fast, length(cols) * n_fast)
        dim(data) <- c(n_fast, length(cols))
        selected <- data[fast, , drop = FALSE]
        if (map_fast) out[, cols] <- selected else out[cols, ] <- t(selected)
      }
    }
  } else {
    # Partial gray ranges in a brain-fast file, or one unusually long series
    # that itself exceeds the cap. Split even an individual column into blocks.
    ranges <- if (whole) list(c(1, n_fast)) else lapply(.cifti_runs(fast), function(r) fast[r])
    for (col in seq_along(slow)) {
      base <- (slow[col] - 1) * n_fast
      for (range in ranges) {
        for (start in seq.int(range[1L], range[2L], by = capacity)) {
          end <- min(range[2L], start + capacity - 1)
          data <- .cifti_read_elements(con, h, base + start - 1, end - start + 1)
          first <- findInterval(start - 1, fast) + 1
          last <- findInterval(end, fast)
          if (first > last) next
          rows <- seq.int(first, last)
          selected <- data[fast[rows] - start + 1]
          if (map_fast) out[rows, col] <- selected else out[col, rows] <- selected
        }
      }
    }
  }
  out
}

# Return pairs of positions delimiting consecutive values in a sorted selector.
.cifti_runs <- function(x) {
  breaks <- which(diff(x) != 1L)
  Map(c, c(1, breaks + 1), c(breaks, length(x)))
}

.cifti_payload_block_bytes <- 8L * 1024L * 1024L

.cifti_read_elements <- function(con, header, element_offset, n) {
  bytes <- as.integer(header$bitpix / 8L)
  seek(con, where = as.double(header$vox_offset) + as.double(element_offset) * bytes, origin = "start")
  code <- as.integer(header$datatype)
  if (code %in% c(8L, 768L)) {
    # R integer uses INT_MIN for NA and does not provide a correct uint32
    # representation.  Two unsigned 16-bit words remain exact in double.
    words <- readBin(con, integer(), n = 2L * n, size = 2L, signed = FALSE,
                     endian = header$endian)
    if (length(words) != 2L * n) cli::cli_abort("CIFTI payload ended while reading {n} values.")
    first <- as.double(words[seq.int(1L, 2L * n, by = 2L)])
    second <- as.double(words[seq.int(2L, 2L * n, by = 2L)])
    if (identical(header$endian, "big")) {
      high <- first
      low <- second
    } else {
      low <- first
      high <- second
    }
    ans <- low + 65536 * high
    if (code == 8L) ans[high >= 32768] <- ans[high >= 32768] - 4294967296
  } else {
    what <- if (code %in% c(16L, 64L)) double() else integer()
    signed <- !code %in% c(2L, 512L)
    ans <- readBin(con, what, n = n, size = bytes, signed = signed, endian = header$endian)
    if (length(ans) != n) cli::cli_abort("CIFTI payload ended while reading {n} values.")
  }
  ans <- as.double(ans)
  slope <- header$scl_slope
  if (!is.finite(slope) || slope == 0) return(ans)
  if (slope != 1) ans <- ans * slope
  intercept <- header$scl_intercept
  if (is.finite(intercept) && intercept != 0) ans <- ans + intercept
  ans
}

.cifti_validate_label_values <- function(values, maps, tables) {
  for (row in seq_along(maps)) {
    table <- tables[[maps[[row]]]]
    if (is.null(table) || !is.data.frame(table) || !"key" %in% names(table)) {
      cli::cli_abort("CIFTI label map {maps[[row]]} has no valid label table.")
    }
    observed <- values[row, ]
    if (any(!is.finite(observed)) || any(observed != trunc(observed))) {
      cli::cli_abort("CIFTI label map {maps[[row]]} contains a non-finite or non-integer label key.")
    }
    unknown <- setdiff(unique(observed), table$key)
    if (length(unknown)) {
      cli::cli_warn("CIFTI label map {maps[[row]]} contains keys absent from its label table: {.val {unknown}}.")
    }
  }
  invisible(NULL)
}
