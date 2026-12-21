// Compiled binary payload I/O for NIfTI (and other raw-block) images.
//
// R's readBin/writeBin go through the connection layer and convert one element
// at a time; measured on 7.2M int16 values that is roughly 9x the cost of the
// equivalent fread-and-convert loop. Everything here is a straight
// file -> double (or double -> file) pass with the element conversion inlined,
// which is what the read and write paths in R/binary_io.R now call.
//
// Reading always produces double. That is not only for speed: R's integer type
// reserves INT_MIN for NA, so an int32 voxel legitimately holding -2147483648
// becomes NA if it is routed through an R integer vector.

#include <Rcpp.h>
#include <Rinternals.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "ro_double.h"

using namespace Rcpp;

// NIfTI datatype codes we handle as a raw block of fixed-width elements.
static const int NI_UINT8 = 2;
static const int NI_INT16 = 4;
static const int NI_INT32 = 8;
static const int NI_FLOAT32 = 16;
static const int NI_FLOAT64 = 64;
static const int NI_INT8 = 256;
static const int NI_UINT16 = 512;
static const int NI_UINT32 = 768;
static const int NI_INT64 = 1024;
static const int NI_UINT64 = 1280;

static int dtype_width(int code) {
  switch (code) {
    case NI_UINT8:
    case NI_INT8:
      return 1;
    case NI_INT16:
    case NI_UINT16:
      return 2;
    case NI_INT32:
    case NI_UINT32:
    case NI_FLOAT32:
      return 4;
    case NI_FLOAT64:
    case NI_INT64:
    case NI_UINT64:
      return 8;
    default:
      return 0;
  }
}

static void swap_in_place(unsigned char* p, size_t n_elem, int width) {
  if (width < 2) return;
  for (size_t i = 0; i < n_elem; ++i) {
    unsigned char* e = p + (size_t) i * width;
    for (int a = 0, b = width - 1; a < b; ++a, --b) std::swap(e[a], e[b]);
  }
}

// Decode `n` elements of `code` from `src` into `dst`.
static void decode_block(const unsigned char* src, double* dst, size_t n, int code) {
  switch (code) {
    case NI_UINT8: {
      for (size_t i = 0; i < n; ++i) dst[i] = (double) src[i];
      break;
    }
    case NI_INT8: {
      const int8_t* p = reinterpret_cast<const int8_t*>(src);
      for (size_t i = 0; i < n; ++i) dst[i] = (double) p[i];
      break;
    }
    case NI_INT16: {
      int16_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 2 * i, 2); dst[i] = (double) v; }
      break;
    }
    case NI_UINT16: {
      uint16_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 2 * i, 2); dst[i] = (double) v; }
      break;
    }
    case NI_INT32: {
      int32_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 4 * i, 4); dst[i] = (double) v; }
      break;
    }
    case NI_UINT32: {
      uint32_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 4 * i, 4); dst[i] = (double) v; }
      break;
    }
    case NI_FLOAT32: {
      float v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 4 * i, 4); dst[i] = (double) v; }
      break;
    }
    case NI_FLOAT64: {
      double v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 8 * i, 8); dst[i] = v; }
      break;
    }
    case NI_INT64: {
      int64_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 8 * i, 8); dst[i] = (double) v; }
      break;
    }
    case NI_UINT64: {
      uint64_t v;
      for (size_t i = 0; i < n; ++i) { std::memcpy(&v, src + 8 * i, 8); dst[i] = (double) v; }
      break;
    }
    default:
      stop("decode_block: unhandled datatype code %d", code);
  }
}

// Encode `n` doubles into `dst` as `code`. Integer targets round half-to-even
// (matching R's round() and numpy's rint) and saturate at the type bounds;
// a non-finite value has no integer representation and is written as 0.
static void encode_block(const double* src, unsigned char* dst, size_t n, int code) {
  switch (code) {
    case NI_FLOAT64: {
      std::memcpy(dst, src, n * sizeof(double));
      break;
    }
    case NI_FLOAT32: {
      for (size_t i = 0; i < n; ++i) {
        float v = (float) src[i];
        std::memcpy(dst + 4 * i, &v, 4);
      }
      break;
    }
    default:
      break;
  }
  if (code == NI_FLOAT32 || code == NI_FLOAT64) return;

  double lo, hi;
  switch (code) {
    case NI_UINT8:  lo = 0;                     hi = 255;                  break;
    case NI_INT8:   lo = -128;                  hi = 127;                  break;
    case NI_INT16:  lo = -32768;                hi = 32767;                break;
    case NI_UINT16: lo = 0;                     hi = 65535;                break;
    case NI_INT32:  lo = -2147483648.0;         hi = 2147483647.0;         break;
    case NI_UINT32: lo = 0;                     hi = 4294967295.0;         break;
    // The exact bounds of int64/uint64 are not representable in double; use
    // the largest magnitudes that are, so the saturation itself is exact.
    case NI_INT64:  lo = -9223372036854775808.0; hi = 9223372036854774784.0; break;
    case NI_UINT64: lo = 0;                      hi = 18446744073709549568.0; break;
    default: stop("encode_block: unhandled datatype code %d", code);
  }

  for (size_t i = 0; i < n; ++i) {
    double x = src[i];
    double r;
    if (!R_FINITE(x)) {
      r = 0.0;
    } else {
      r = std::nearbyint(x);
      if (r < lo) r = lo;
      if (r > hi) r = hi;
    }
    switch (code) {
      case NI_UINT8:  { uint8_t  v = (uint8_t)  r; dst[i] = v; break; }
      case NI_INT8:   { int8_t   v = (int8_t)   r; std::memcpy(dst + i, &v, 1); break; }
      case NI_INT16:  { int16_t  v = (int16_t)  r; std::memcpy(dst + 2 * i, &v, 2); break; }
      case NI_UINT16: { uint16_t v = (uint16_t) r; std::memcpy(dst + 2 * i, &v, 2); break; }
      case NI_INT32:  { int32_t  v = (int32_t)  r; std::memcpy(dst + 4 * i, &v, 4); break; }
      case NI_UINT32: { uint32_t v = (uint32_t) r; std::memcpy(dst + 4 * i, &v, 4); break; }
      case NI_INT64:  { int64_t  v = (int64_t)  r; std::memcpy(dst + 8 * i, &v, 8); break; }
      case NI_UINT64: { uint64_t v = (uint64_t) r; std::memcpy(dst + 8 * i, &v, 8); break; }
    }
  }
}

// fopen()/gzopen() take a path literally; R and RNifti expand a leading "~".
// R_ExpandFileName() is what base R's file functions use.
static std::string expand_path(const std::string& path) {
  return std::string(R_ExpandFileName(path.c_str()));
}

// Absolute seeks that do not wrap past 2 GB. On Windows (mingw) off_t and
// z_off_t are 32-bit longs unless large-file support is switched on, so a
// cast would silently wrap a late volume's offset; use the 64-bit calls where
// they exist and refuse an offset the type cannot hold otherwise.
static bool file_seek_abs(FILE* f, double offset) {
#ifdef _WIN32
  if (offset > 9007199254740992.0) return false;
  return _fseeki64(f, (long long) offset, SEEK_SET) == 0;
#else
  if (offset > (double) std::numeric_limits<off_t>::max()) return false;
  return fseeko(f, (off_t) offset, SEEK_SET) == 0;
#endif
}

static bool gz_seek_abs(gzFile g, double offset) {
#if defined(_WIN32) && defined(_LARGEFILE64_SOURCE) && defined(ZLIB_VERNUM) && ZLIB_VERNUM >= 0x1240
  if (offset > 9007199254740992.0) return false;
  return gzseek64(g, (z_off64_t) offset, SEEK_SET) >= 0;
#else
  if (offset > (double) std::numeric_limits<z_off_t>::max()) return false;
  return gzseek(g, (z_off_t) offset, SEEK_SET) >= 0;
#endif
}

// A file handle that reads either a plain or a gzipped stream.
namespace {
struct InStream {
  FILE* raw = nullptr;
  gzFile gz = nullptr;

  bool open(const std::string& path, bool gzipped) {
    const std::string p = expand_path(path);
    if (gzipped) {
      gz = gzopen(p.c_str(), "rb");
      return gz != nullptr;
    }
    raw = fopen(p.c_str(), "rb");
    return raw != nullptr;
  }
  // Advance to a byte offset. gzseek decompresses up to that point, which is
  // unavoidable for a gzip stream and is what the R path did too.
  bool seek(double offset) {
    if (gz) return gz_seek_abs(gz, offset);
    return file_seek_abs(raw, offset);
  }
  size_t read(void* buf, size_t nbytes) {
    if (gz) {
      int got = gzread(gz, buf, (unsigned int) nbytes);
      return got < 0 ? 0 : (size_t) got;
    }
    return fread(buf, 1, nbytes, raw);
  }
  void close() {
    if (gz) { gzclose(gz); gz = nullptr; }
    if (raw) { fclose(raw); raw = nullptr; }
  }
  ~InStream() { close(); }
};
}  // namespace

//' Read a raw block of image data into a double vector
//'
//' @param path file to read from
//' @param offset byte offset of the first element
//' @param n number of elements to read
//' @param dtype_code NIfTI datatype code of the stored elements
//' @param swap TRUE when the file's byte order differs from the platform's
//' @param gzipped TRUE when the file is a gzip stream
//' @return a numeric vector of length \code{n}
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector nifti_read_data_cpp(std::string path, double offset, double n,
                                  int dtype_code, bool swap, bool gzipped) {
  if (!R_FINITE(n) || n < 0) stop("'n' must be a non-negative finite count");
  if (!R_FINITE(offset) || offset < 0) stop("'offset' must be a non-negative finite byte offset");
  int width = dtype_width(dtype_code);
  if (width == 0) stop("nifti_read_data_cpp: unhandled datatype code %d", dtype_code);
  if (n > (double) R_XLEN_T_MAX) stop("requested element count exceeds R's vector limit");

  R_xlen_t N = (R_xlen_t) n;
  NumericVector out(N);
  if (N == 0) return out;

  InStream in;
  if (!in.open(path, gzipped)) stop("cannot open '%s' for reading", path.c_str());
  if (!in.seek(offset))
    stop("cannot seek to byte %.0f in '%s'; the file is shorter than its header claims, or the offset is beyond what this build can seek to",
         offset, path.c_str());

  const size_t CHUNK = 1u << 20;  // elements
  std::vector<unsigned char> buf(CHUNK * (size_t) width);
  double* o = REAL(out);
  R_xlen_t done = 0;

  while (done < N) {
    size_t want = (size_t) std::min<R_xlen_t>((R_xlen_t) CHUNK, N - done);
    size_t want_bytes = want * (size_t) width;
    size_t got_bytes = 0;
    // A short read is normal for a gzip stream near an internal buffer edge,
    // so keep asking until the request is satisfied or the file really ends.
    while (got_bytes < want_bytes) {
      size_t r = in.read(buf.data() + got_bytes, want_bytes - got_bytes);
      if (r == 0) break;
      got_bytes += r;
    }
    if (got_bytes < want_bytes) {
      double have = (double) done + (double) (got_bytes / (size_t) width);
      in.close();
      stop("'%s' is truncated: the header describes %.0f elements of %d bytes "
           "beginning at byte %.0f (%.0f bytes of data), but the file supplies only %.0f",
           path.c_str(), n, width, offset, n * width, have);
    }
    if (swap) swap_in_place(buf.data(), want, width);
    decode_block(buf.data(), o + done, want, dtype_code);
    done += (R_xlen_t) want;
  }
  in.close();
  return out;
}

//' Write a header block followed by image data
//'
//' @param path file to create
//' @param header raw vector written verbatim before the data
//' @param data numeric values to encode
//' @param dtype_code NIfTI datatype code to encode as
//' @param slope,inter scaling to invert before encoding, i.e. the stored value
//'   is \code{(x - inter) / slope}
//' @param swap TRUE to write in the opposite byte order from the platform's
//' @param gzipped TRUE to gzip the output
//' @return the number of data elements written, invisibly
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
double nifti_write_data_cpp(std::string path, RawVector header, SEXP data,
                            int dtype_code, double slope, double inter,
                            bool swap, bool gzipped) {
  // `data` is taken as a plain SEXP and read through RoDoubles: an Rcpp
  // NumericVector parameter asks for a writable pointer, which duplicates the
  // whole payload when it arrives as an ALTREP wrapper such as `x@.Data`.
  if (TYPEOF(data) != REALSXP) stop("nifti_write_data_cpp: 'data' must be a double vector");
  int width = dtype_width(dtype_code);
  if (width == 0) stop("nifti_write_data_cpp: unhandled datatype code %d", dtype_code);
  if (!R_FINITE(slope) || slope == 0.0) slope = 1.0;
  if (!R_FINITE(inter)) inter = 0.0;

  FILE* raw = nullptr;
  gzFile gz = nullptr;
  const std::string target = expand_path(path);
  if (gzipped) {
    gz = gzopen(target.c_str(), "wb");
    if (!gz) stop("cannot open '%s' for writing", path.c_str());
  } else {
    raw = fopen(target.c_str(), "wb");
    if (!raw) stop("cannot open '%s' for writing", path.c_str());
  }

  struct Closer {
    FILE* raw; gzFile gz;
    ~Closer() { if (gz) gzclose(gz); if (raw) fclose(raw); }
  } closer{raw, gz};

  auto put = [&](const void* p, size_t nbytes) -> bool {
    if (nbytes == 0) return true;
    if (gz) return gzwrite(gz, p, (unsigned int) nbytes) == (int) nbytes;
    return fwrite(p, 1, nbytes, raw) == nbytes;
  };

  if (header.size() > 0) {
    if (!put(&header[0], (size_t) header.size()))
      stop("failed writing the header block of '%s'", path.c_str());
  }

  R_xlen_t N = Rf_xlength(data);
  const RoDoubles d(data);
  const bool rescale = (slope != 1.0 || inter != 0.0);
  const size_t CHUNK = 1u << 20;
  std::vector<unsigned char> buf(CHUNK * (size_t) width);
  std::vector<double> staged;
  if (rescale || !d.direct()) staged.resize((size_t) std::min<R_xlen_t>((R_xlen_t) CHUNK, N));

  R_xlen_t done = 0;
  while (done < N) {
    size_t take = (size_t) std::min<R_xlen_t>((R_xlen_t) CHUNK, N - done);
    const double* src = d.block(done, (R_xlen_t) take, staged.data());
    if (rescale) {
      for (size_t i = 0; i < take; ++i) staged[i] = (src[i] - inter) / slope;
      src = staged.data();
    }
    encode_block(src, buf.data(), take, dtype_code);
    if (swap) swap_in_place(buf.data(), take, width);
    if (!put(buf.data(), take * (size_t) width))
      stop("failed writing image data to '%s'; the device may be full", path.c_str());
    done += (R_xlen_t) take;
  }
  return (double) N;
}

//' Gather a set of volumes from a 4-D image file
//'
//' Reads whole volumes rather than an arbitrary index set, so a contiguous
//' request costs one sequential pass. Returns a
//' \code{prod(dim[1:3]) x length(vols)} matrix, which is the layout
//' \code{DenseNeuroVec} wants, so no transpose is needed on either side.
//'
//' @param path file to read from
//' @param offset byte offset of the first element of the first volume
//' @param nels voxels per volume
//' @param vols 1-based volume indices, in the order they should appear
//' @param dtype_code NIfTI datatype code of the stored elements
//' @param swap TRUE when the file's byte order differs from the platform's
//' @param gzipped TRUE when the file is a gzip stream
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericMatrix nifti_read_volumes_cpp(std::string path, double offset, double nels,
                                     NumericVector vols, int dtype_code,
                                     bool swap, bool gzipped) {
  int width = dtype_width(dtype_code);
  if (width == 0) stop("nifti_read_volumes_cpp: unhandled datatype code %d", dtype_code);
  if (!R_FINITE(nels) || nels < 0) stop("'nels' must be a non-negative finite count");
  R_xlen_t V = vols.size();
  R_xlen_t NE = (R_xlen_t) nels;
  if (V > 0 && nels > 0 && (double) R_XLEN_T_MAX / nels < (double) V)
    stop("requested volumes exceed R's vector limit");

  NumericMatrix out(NE, V);
  if (V == 0 || NE == 0) return out;

  InStream in;
  if (!in.open(path, gzipped)) stop("cannot open '%s' for reading", path.c_str());

  const size_t CHUNK = 1u << 20;
  std::vector<unsigned char> buf(CHUNK * (size_t) width);
  double* o = REAL(out);
  double expect_pos = -1.0;  // byte offset the stream is already at, if known

  for (R_xlen_t v = 0; v < V; ++v) {
    double idx = vols[v];
    if (!R_FINITE(idx) || idx < 1) stop("volume indices must be finite and >= 1");
    double vol_off = offset + (idx - 1.0) * nels * width;
    if (vol_off != expect_pos) {
      if (!in.seek(vol_off))
        stop("cannot seek to byte %.0f in '%s'; the file is shorter than its header claims, or the offset is beyond what this build can seek to",
             vol_off, path.c_str());
    }
    R_xlen_t done = 0;
    double* dst = o + (R_xlen_t) v * NE;
    while (done < NE) {
      size_t want = (size_t) std::min<R_xlen_t>((R_xlen_t) CHUNK, NE - done);
      size_t want_bytes = want * (size_t) width;
      size_t got_bytes = 0;
      while (got_bytes < want_bytes) {
        size_t r = in.read(buf.data() + got_bytes, want_bytes - got_bytes);
        if (r == 0) break;
        got_bytes += r;
      }
      if (got_bytes < want_bytes) {
        in.close();
        stop("'%s' is truncated: volume %.0f needs %.0f bytes beginning at byte %.0f, "
             "but the file supplies fewer", path.c_str(), idx, nels * width, vol_off);
      }
      if (swap) swap_in_place(buf.data(), want, width);
      decode_block(buf.data(), dst + done, want, dtype_code);
      done += (R_xlen_t) want;
    }
    expect_pos = vol_off + nels * width;
  }
  in.close();
  return out;
}

// Read exactly `want_bytes` into `buf`, looping over short gzip reads.
static size_t read_fully(InStream& in, unsigned char* buf, size_t want_bytes) {
  const size_t STEP = (size_t) 1 << 30;  // gzread takes an unsigned int
  size_t got = 0;
  while (got < want_bytes) {
    size_t r = in.read(buf + got, std::min(STEP, want_bytes - got));
    if (r == 0) break;
    got += r;
  }
  return got;
}

//' Gather masked voxels while streaming volumes
//'
//' Returns a \code{length(vols) x length(rows)} matrix: the time x voxel
//' layout \code{SparseNeuroVec} stores, so the caller neither transposes nor
//' re-gathers. Volumes are visited in file order (one forward pass, which is
//' what a gzip stream needs) and written to the output row of their position
//' in \code{vols}; unsorted and repeated indices are allowed. Only the element
//' span that contains the requested voxels is read from each volume.
//'
//' @param path file to read from
//' @param offset byte offset of the first element of the first volume
//' @param nels voxels per volume
//' @param vols 1-based volume indices, in output order
//' @param rows 1-based voxel indices within a volume, in output order
//' @param dtype_code NIfTI datatype code of the stored elements
//' @param swap TRUE when the file's byte order differs from the platform's
//' @param gzipped TRUE when the file is a gzip stream
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericMatrix nifti_read_volumes_masked_cpp(std::string path, double offset, double nels,
                                            NumericVector vols, IntegerVector rows,
                                            int dtype_code, bool swap, bool gzipped) {
  int width = dtype_width(dtype_code);
  if (width == 0) stop("nifti_read_volumes_masked_cpp: unhandled datatype code %d", dtype_code);
  if (!R_FINITE(offset) || offset < 0) stop("'offset' must be a non-negative finite byte offset");
  if (!R_FINITE(nels) || nels < 1 || nels != std::floor(nels))
    stop("'nels' must be a positive whole-number count");
  const R_xlen_t V = vols.size(), NR = rows.size();
  for (R_xlen_t j = 0; j < NR; ++j)
    if (rows[j] == NA_INTEGER || rows[j] < 1 || (double) rows[j] > nels)
      stop("voxel indices must lie in [1, %.0f]", nels);
  if (V > 0 && NR > 0 && (double) R_XLEN_T_MAX / (double) NR < (double) V)
    stop("requested block exceeds R's vector limit");
  std::vector<R_xlen_t> order((size_t) V);
  for (R_xlen_t v = 0; v < V; ++v) {
    if (!R_FINITE(vols[v]) || vols[v] < 1 || vols[v] != std::floor(vols[v]))
      stop("volume indices must be finite whole numbers >= 1");
    order[(size_t) v] = v;
  }
  NumericMatrix out(V, NR);
  if (V == 0 || NR == 0) return out;

  std::stable_sort(order.begin(), order.end(),
                   [&](R_xlen_t a, R_xlen_t b) { return vols[a] < vols[b]; });

  int lo = rows[0], hi = rows[0];
  for (R_xlen_t j = 1; j < NR; ++j) {
    if (rows[j] < lo) lo = rows[j];
    if (rows[j] > hi) hi = rows[j];
  }
  const size_t span = (size_t) (hi - lo + 1);
  const size_t want_bytes = span * (size_t) width;
  std::vector<unsigned char> buf(want_bytes);
  std::vector<double> vol(span);

  InStream in;
  if (!in.open(path, gzipped)) stop("cannot open '%s' for reading", path.c_str());
  double* o = REAL(out);
  double expect_pos = -1.0;

  for (R_xlen_t q = 0; q < V; ++q) {
    const R_xlen_t v = order[(size_t) q];
    if (q > 0 && vols[v] == vols[order[(size_t) q - 1]]) {  // repeated index: copy the row
      const R_xlen_t pv = order[(size_t) q - 1];
      for (R_xlen_t j = 0; j < NR; ++j) o[v + V * j] = o[pv + V * j];
      continue;
    }
    const double vol_off = offset + ((vols[v] - 1.0) * nels + (double) (lo - 1)) * width;
    if (vol_off != expect_pos && !in.seek(vol_off)) {
      in.close();
      stop("cannot seek to byte %.0f in '%s'; the file is shorter than its header claims, or the offset is beyond what this build can seek to",
           vol_off, path.c_str());
    }
    if (read_fully(in, buf.data(), want_bytes) < want_bytes) {
      in.close();
      stop("'%s' is truncated: volume %.0f ends before the voxels requested from it",
           path.c_str(), vols[v]);
    }
    if (swap) swap_in_place(buf.data(), span, width);
    decode_block(buf.data(), vol.data(), span, dtype_code);
    for (R_xlen_t j = 0; j < NR; ++j) o[v + V * j] = vol[(size_t) (rows[j] - lo)];
    expect_pos = vol_off + (double) want_bytes;
  }
  in.close();
  return out;
}

//' Read individual elements of an image payload
//'
//' Reads the elements at the 0-based positions \code{elems} (any order,
//' repeats allowed) and returns them in request order. Positions are visited
//' in file order; neighbouring positions are read in one run, so the cost is
//' proportional to the request rather than to the file.
//'
//' @param path file to read from
//' @param offset byte offset of element 0
//' @param elems 0-based element positions
//' @param dtype_code NIfTI datatype code of the stored elements
//' @param swap TRUE when the file's byte order differs from the platform's
//' @param gzipped TRUE when the file is a gzip stream
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector nifti_read_elements_cpp(std::string path, double offset, NumericVector elems,
                                      int dtype_code, bool swap, bool gzipped) {
  int width = dtype_width(dtype_code);
  if (width == 0) stop("nifti_read_elements_cpp: unhandled datatype code %d", dtype_code);
  if (!R_FINITE(offset) || offset < 0) stop("'offset' must be a non-negative finite byte offset");
  const R_xlen_t N = elems.size();
  NumericVector out(N);
  if (N == 0) return out;
  std::vector<R_xlen_t> order((size_t) N);
  for (R_xlen_t k = 0; k < N; ++k) {
    if (!R_FINITE(elems[k]) || elems[k] < 0 || elems[k] != std::floor(elems[k]))
      stop("element positions must be finite whole numbers >= 0");
    order[(size_t) k] = k;
  }
  // Requests from x[...] and series() usually arrive sorted already.
  auto by_position = [&](R_xlen_t a, R_xlen_t b) { return elems[a] < elems[b]; };
  if (!std::is_sorted(order.begin(), order.end(), by_position))
    std::sort(order.begin(), order.end(), by_position);

  // Positions closer than GAP elements share one read; a run never exceeds
  // MAXRUN elements, which bounds the buffer.
  const double GAP = std::max(1, 4096 / width);
  const double MAXRUN = (double) (1u << 20);
  std::vector<unsigned char> buf;
  std::vector<double> dec;

  InStream in;
  if (!in.open(path, gzipped)) stop("cannot open '%s' for reading", path.c_str());
  double* o = REAL(out);
  double expect_pos = -1.0;

  R_xlen_t k = 0;
  while (k < N) {
    const double start = elems[order[(size_t) k]];
    double last = start;
    R_xlen_t j = k;
    while (j + 1 < N) {
      const double nxt = elems[order[(size_t) j + 1]];
      if (nxt - last > GAP || nxt - start + 1 > MAXRUN) break;
      last = nxt;
      ++j;
    }
    const size_t run = (size_t) (last - start + 1);
    const size_t want_bytes = run * (size_t) width;
    if (buf.size() < want_bytes) buf.resize(want_bytes);
    if (dec.size() < run) dec.resize(run);
    const double pos = offset + start * width;
    if (pos != expect_pos && !in.seek(pos)) {
      in.close();
      stop("cannot seek to byte %.0f in '%s'; the file is shorter than its header claims, or the offset is beyond what this build can seek to",
           pos, path.c_str());
    }
    if (read_fully(in, buf.data(), want_bytes) < want_bytes) {
      in.close();
      stop("'%s' is truncated: element %.0f lies beyond the end of the file",
           path.c_str(), last + 1);
    }
    if (swap) swap_in_place(buf.data(), run, width);
    decode_block(buf.data(), dec.data(), run, dtype_code);
    for (R_xlen_t p = k; p <= j; ++p) {
      const R_xlen_t idx = order[(size_t) p];
      o[idx] = dec[(size_t) (elems[idx] - start)];
    }
    expect_pos = pos + (double) want_bytes;
    k = j + 1;
  }
  in.close();
  return out;
}

//' One read-only pass over the values to be written
//'
//' Everything the datatype and scaling decisions in R/nifti_io.R need, with no
//' payload-sized temporaries: the count of finite values, their range, whether
//' they are all whole numbers, and whether every value is finite and stored
//' exactly as an integer in [lo, hi] under \code{(x - inter) / slope}.
//'
//' @param data double vector
//' @param slope,inter source scaling
//' @param lo,hi range of the stored integer type
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List nifti_scan_values_cpp(SEXP data, double slope, double inter, double lo, double hi) {
  if (TYPEOF(data) != REALSXP) stop("nifti_scan_values_cpp: 'data' must be a double vector");
  const RoDoubles d(data);
  const R_xlen_t N = Rf_xlength(data);
  double n_finite = 0;
  double mn = R_PosInf, mx = R_NegInf;
  bool all_integer = true, stored_exact = true;
  for (R_xlen_t i = 0; i < N; ++i) {
    const double v = d.elt(i);
    if (!R_FINITE(v)) {
      stored_exact = false;
      continue;
    }
    n_finite += 1;
    if (v < mn) mn = v;
    if (v > mx) mx = v;
    if (all_integer && v != std::trunc(v)) all_integer = false;
    if (stored_exact) {
      const double s = (v - inter) / slope;
      if (!(s >= lo) || !(s <= hi) || s != std::nearbyint(s)) stored_exact = false;
    }
  }
  return List::create(_["n"] = (double) N, _["n_finite"] = n_finite,
                      _["min"] = mn, _["max"] = mx,
                      _["all_integer"] = all_integer, _["stored_exact"] = stored_exact);
}
