# An independent, minimal NIfTI-1 writer for I/O regression tests.
#
# It shares no code with neuroim2, so a file it produces holds exactly the
# bytes a test asks for: any datatype, either byte order, any vox_offset, plain
# or gzipped. Adapted from the 2026-12-20 audit's io/helpers.R.

aw_types <- list(
  UBYTE = c(2, 8), SHORT = c(4, 16), INT = c(8, 32), FLOAT = c(16, 32),
  DOUBLE = c(64, 64), BYTE = c(256, 8), USHORT = c(512, 16),
  UINT = c(768, 32), LONG = c(1024, 64), ULONG = c(1280, 64)
)

# Encode a double vector as the raw bytes of `type`, exactly.
aw_encode <- function(x, type, endian = "little") {
  x <- as.numeric(x)
  le <- switch(type,
    UBYTE = as.raw(x),
    BYTE = as.raw(ifelse(x < 0, x + 256, x)),
    SHORT = writeBin(as.integer(x), raw(), size = 2, endian = "little"),
    USHORT = as.raw(as.vector(rbind(x %% 256, x %/% 256))),
    INT = ,
    UINT = {
      u <- ifelse(x < 0, x + 2^32, x)
      as.raw(as.vector(rbind(u %% 256, (u %/% 256) %% 256,
                             (u %/% 65536) %% 256, (u %/% 16777216) %% 256)))
    },
    LONG = ,
    ULONG = {
      # two's complement in exact double arithmetic: for x < 0 the bytes are
      # the complement of the bytes of (-x - 1)
      neg <- x < 0
      u <- ifelse(neg, -x - 1, x)
      # exact for the powers of two and |x| <= 2^53 the tests use; R warns
      # about %% above 2^53 regardless
      m <- matrix(0, 8, length(u))
      for (i in 1:8) {
        m[i, ] <- suppressWarnings(u %% 256)
        u <- suppressWarnings(u %/% 256)
      }
      m[, neg] <- 255 - m[, neg]
      as.raw(as.vector(m))
    },
    FLOAT = writeBin(x, raw(), size = 4, endian = "little"),
    DOUBLE = writeBin(x, raw(), size = 8, endian = "little"),
    stop("unknown type ", type)
  )
  w <- aw_types[[type]][2] / 8
  if (endian == "big" && w > 1) {
    m <- matrix(le, nrow = w)
    le <- as.vector(m[w:1, , drop = FALSE])
  }
  le
}

# 348 header bytes of a single-file NIfTI-1 image.
aw_header <- function(dims, type, endian = "little", vox_offset = 352,
                      slope = 0, inter = 0, pixdim = NULL, xyzt = 10,
                      sform_code = 1, descrip = "") {
  con <- rawConnection(raw(0), "wb")
  on.exit(close(con))
  d8 <- c(length(dims), dims, rep(1, 7 - length(dims)))
  if (is.null(pixdim)) pixdim <- c(1, 1, 1, 1, 1, 0, 0, 0)
  wI <- function(v, size) writeBin(as.integer(v), con, size = size, endian = endian)
  wF <- function(v) writeBin(as.double(v), con, size = 4, endian = endian)
  str <- function(s, n) {
    b <- charToRaw(s)
    writeBin(c(b, raw(n - length(b))), con)
  }
  wI(348L, 4); writeBin(raw(35), con); writeBin(as.raw(0), con)
  wI(d8, 2); wF(c(0, 0, 0)); wI(0, 2)
  wI(aw_types[[type]][1], 2); wI(aw_types[[type]][2], 2); wI(0, 2)
  wF(pixdim); wF(vox_offset); wF(slope); wF(inter)
  wI(0, 2); wI(0, 1); wI(xyzt, 1); wF(0); wF(0); wF(0); wF(0)
  wI(0, 4); wI(0, 4); str(descrip, 80); str("", 24)
  wI(0, 2); wI(sform_code, 2); wF(c(0, 0, 0)); wF(c(0, 0, 0))
  wF(c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0))
  str("", 16); str("n+1", 4)
  out <- rawConnectionValue(con)
  stopifnot(length(out) == 348)
  out
}

# Write `x` (an array of *stored* values) as a single-file NIfTI-1 image.
aw_write_nifti <- function(path, x, type, endian = "little", gz = FALSE,
                           vox_offset = 352, ...) {
  h <- aw_header(dim(x), type, endian = endian, vox_offset = vox_offset, ...)
  bytes <- c(h, raw(vox_offset - 348), aw_encode(as.vector(x), type, endian))
  con <- if (gz) gzfile(path, "wb") else file(path, "wb")
  writeBin(bytes, con)
  close(con)
  invisible(path)
}

# Number of file descriptors this R process holds, or NA where that cannot be
# counted (Windows).
aw_open_fds <- function() {
  d <- if (dir.exists("/proc/self/fd")) "/proc/self/fd" else "/dev/fd"
  if (.Platform$OS.type != "unix" || !dir.exists(d)) return(NA_integer_)
  length(list.files(d, all.files = TRUE, no.. = TRUE))
}
