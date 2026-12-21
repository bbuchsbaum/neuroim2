// Single-pass gathers for series().
//
// Both replace R-level loops that allocate a fresh index vector (or a whole
// zero matrix plus a scatter) on every call. Callers must only take these
// paths when the underlying storage is a plain double vector/matrix -- the
// R-side methods check that and fall back otherwise.
//
// NOTE ON THE SEXP ARGUMENTS
// The data arguments are taken as bare SEXP, not Rcpp::NumericVector, and
// deliberately so. `x@.Data` on an S4 object that extends "array" yields a
// REALSXP that Rcpp's Vector<REALSXP> constructor duplicates -- for a
// 48x56x40x200 volume that is a 164 MB memcpy on *every* series() call, which
// would make the "fast" path far slower than the R loop it replaces. Taking
// SEXP and reading it through RoDoubles (ro_double.h) after an explicit type
// check is copy-free.
// REAL() is not: when the payload is an ALTREP wrapper that shares its data
// (as a dense image's often is in R >= 4.x), asking for a writable pointer
// makes R duplicate the whole volume on the first call (audit 2026-12-20,
// PERF-10), and from R 4.6 so does asking for a read-only one.

#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <Rcpp.h>
#include <vector>
#include "ro_double.h"
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif

using namespace Rcpp;

// Gather time-series from a dense [x, y, z, t] volume.
//
// `dim` is the 4-D dimension vector, `coords` an n x 3 matrix of 1-based voxel
// coordinates (already bounds-checked on the R side). Returns [t x n].
// [[Rcpp::export]]
NumericMatrix series_gather_dense(SEXP data, IntegerVector dim, IntegerMatrix coords) {
    if (TYPEOF(data) != REALSXP) {
        stop("series_gather_dense: 'data' must be a double vector");
    }
    if (dim.size() < 4) stop("series_gather_dense: 'dim' must have 4 elements");
    if (coords.ncol() != 3) stop("series_gather_dense: 'coords' must have 3 columns");

    const R_xlen_t d0 = dim[0], d1 = dim[1], d2 = dim[2];
    const R_xlen_t nt = dim[3];
    const int n = coords.nrow();

    // NA_INTEGER is INT_MIN, so it is caught here too.
    if (d0 <= 0 || d1 <= 0 || d2 <= 0 || nt < 0) {
        stop("series_gather_dense: 'dim' must be positive");
    }

    // dim() on a NeuroVec reports the NeuroSpace slot, which R does not keep in
    // sync with the length of the underlying array -- so `dim` can claim far
    // more elements than `data` holds. Build the strides with division-based
    // checks: forming d0*d1*d2*nt first can overflow R_xlen_t and wrap negative,
    // which would let a bogus dim slip past the guard and read out of bounds.
    const R_xlen_t xlen = Rf_xlength(data);
    if (d1 > xlen / d0) {
        stop("series_gather_dense: 'data' is shorter than prod(dim)");
    }
    const R_xlen_t slice = d0 * d1;
    if (d2 > xlen / slice) {
        stop("series_gather_dense: 'data' is shorter than prod(dim)");
    }
    const R_xlen_t nels = slice * d2;
    if (nt > 0 && nels > xlen / nt) {
        stop("series_gather_dense: 'data' is shorter than prod(dim)");
    }

    NumericMatrix out(nt, n);
    const RoDoubles dp(data);

    for (int c = 0; c < n; c++) {
        const R_xlen_t x = coords(c, 0), y = coords(c, 1), z = coords(c, 2);
        // Defensive: the R side validates, but never index out of bounds.
        if (x < 1 || x > d0 || y < 1 || y > d1 || z < 1 || z > d2) {
            stop("series_gather_dense: coordinate out of bounds");
        }
        const R_xlen_t lin = (x - 1) + (y - 1) * d0 + (z - 1) * slice;
        double* op = &out(0, c);
        for (R_xlen_t t = 0; t < nt; t++) {
            op[t] = dp.elt(lin + t * nels);
        }
    }
    return out;
}

// Gather columns from a sparse [time x voxel] matrix.
//
// `mapped` holds, for each requested voxel, its column in `data` (1-based) or 0
// when the voxel lies outside the mask. Columns for 0 entries stay zero, which
// is what the R implementation produced by pre-filling a zero matrix.
// Returns [time x length(mapped)].
// [[Rcpp::export]]
NumericMatrix series_gather_sparse(SEXP data, IntegerVector mapped) {
    if (TYPEOF(data) != REALSXP) {
        stop("series_gather_sparse: 'data' must be a double matrix");
    }
    SEXP dimAttr = Rf_getAttrib(data, R_DimSymbol);
    if (Rf_isNull(dimAttr) || Rf_length(dimAttr) != 2) {
        stop("series_gather_sparse: 'data' must be a matrix");
    }
    const R_xlen_t nt = INTEGER(dimAttr)[0];
    const R_xlen_t nk = INTEGER(dimAttr)[1];
    const int n = mapped.size();

    if (nt < 0 || nk < 0 || nt * nk > Rf_xlength(data)) {
        stop("series_gather_sparse: 'data' dim does not match its length");
    }

    NumericMatrix out(nt, n);
    const RoDoubles dp(data);

    for (int c = 0; c < n; c++) {
        const int m = mapped[c];
        if (m == NA_INTEGER || m <= 0) continue;   // leave the column zero
        if (m > nk) stop("series_gather_sparse: mapped index exceeds ncol(data)");
        const R_xlen_t from = (R_xlen_t)(m - 1) * nt;
        double* dst = &out(0, c);
        for (R_xlen_t t = 0; t < nt; t++) dst[t] = dp.elt(from + t);
    }
    return out;
}

// Row means of a voxels x time double array held as a flat vector, read through
// RoDoubles so the payload is not duplicated. The arithmetic is that of R's
// .rowMeans(): accumulate column by column in LDOUBLE, divide by the number of
// columns (or, with na_rm, by the count of non-NaN values in the row).
// [[Rcpp::export]]
NumericVector row_means_ro(SEXP data, double nrow, double ncol, bool na_rm) {
    if (TYPEOF(data) != REALSXP) stop("row_means_ro: 'data' must be a double vector");
    if (!(nrow >= 0) || !(ncol >= 0)) stop("row_means_ro: dimensions must be non-negative");
    const R_xlen_t n = (R_xlen_t) nrow, p = (R_xlen_t) ncol;
    if (p > 0 && n > Rf_xlength(data) / p) stop("row_means_ro: 'data' is shorter than nrow * ncol");
    const RoDoubles d(data);
    std::vector<double> buf(d.direct() ? 0 : (size_t) n);
    std::vector<long double> acc((size_t) n, 0.0L);
    std::vector<R_xlen_t> cnt;
    if (na_rm) cnt.assign((size_t) n, 0);
    for (R_xlen_t j = 0; j < p; ++j) {
        const double* col = d.block(j * n, n, buf.data());
        if (na_rm) {
            for (R_xlen_t i = 0; i < n; ++i)
                if (!ISNAN(col[i])) { acc[(size_t) i] += col[i]; cnt[(size_t) i]++; }
        } else {
            for (R_xlen_t i = 0; i < n; ++i) acc[(size_t) i] += col[i];
        }
    }
    NumericVector out(n);
    for (R_xlen_t i = 0; i < n; ++i) {
        const long double den = na_rm ? (long double) cnt[(size_t) i] : (long double) p;
        out[i] = (double) (acc[(size_t) i] / den);
    }
    return out;
}

// Smallest and largest non-missing value and the number of missing values
// (NA or NaN) of a double, integer or logical vector, without a payload-sized
// temporary. With no non-missing value the range is c(Inf, -Inf).
// Returns c(min, max, n_missing).
// [[Rcpp::export]]
NumericVector range_na_ro(SEXP data) {
    const R_xlen_t n = Rf_xlength(data);
    double lo = R_PosInf, hi = R_NegInf, n_na = 0;
    auto add = [&](double v) {
        if (v < lo) lo = v;
        if (v > hi) hi = v;
    };
    switch (TYPEOF(data)) {
    case REALSXP: {
        const RoDoubles d(data);
        for (R_xlen_t i = 0; i < n; ++i) {
            const double v = d.elt(i);
            if (ISNAN(v)) n_na += 1; else add(v);
        }
        break;
    }
    case INTSXP:
    case LGLSXP: {
        const bool is_int = TYPEOF(data) == INTSXP;
        for (R_xlen_t i = 0; i < n; ++i) {
            const int v = is_int ? INTEGER_ELT(data, i) : LOGICAL_ELT(data, i);
            if (v == NA_INTEGER) n_na += 1; else add(v);
        }
        break;
    }
    default:
        stop("range_na_ro: 'data' must be a double, integer or logical vector");
    }
    return NumericVector::create(lo, hi, n_na);
}
