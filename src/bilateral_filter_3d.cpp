// [[Rcpp::depends(Rcpp)]]
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <Rcpp.h>
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif
#include <algorithm>
#include <cmath>
#include "indexFuns.h"
using namespace Rcpp;

// Calculate bilateral filter weights
// [[Rcpp::export]]
NumericMatrix bilateral_weights(int window, double spatial_sigma, double intensity_sigma, NumericVector spacing, double intensity_sd) {
  if (window < 0) stop("bilateral_weights: 'window' must be non-negative");
  if (spacing.size() < 3) stop("bilateral_weights: 'spacing' must have 3 elements");
  if (window > 600) stop("bilateral_weights: 'window' is too large");
  int sz = (2*window + 1);
  int total = sz * sz * sz;
  NumericMatrix out(total, 2);

  double spatial_denom = 2.0 * (spatial_sigma * spatial_sigma);
  double intensity_denom = 2.0 * (intensity_sigma * intensity_sigma * intensity_sd * intensity_sd);

  int ind = 0;
  for (int i = -window; i <= window; i++) {
    for (int j = -window; j <= window; j++) {
      for (int k = -window; k <= window; k++) {
        double dist2 = (i*i*spacing[0]*spacing[0]) + 
                       (j*j*spacing[1]*spacing[1]) + 
                       (k*k*spacing[2]*spacing[2]);
        double spatial_w = std::exp(-dist2 / spatial_denom);
        out(ind, 0) = spatial_w;
        out(ind, 1) = intensity_denom;
        ind++;
      }
    }
  }

  return out;
}

// [[Rcpp::export]]
NumericVector bilateral_filter_cpp(NumericVector arr, IntegerVector mask_idx, int window, double spatial_sigma, double intensity_sigma,
                                   NumericVector spacing, double range_scale) {
  SEXP dim_attr = arr.attr("dim");
  if (Rf_isNull(dim_attr) || Rf_xlength(dim_attr) != 3)
    stop("bilateral_filter_cpp: 'arr' must have a 3-D dim attribute");
  IntegerVector dims = dim_attr;
  if (window == NA_INTEGER || window < 0)
    stop("bilateral_filter_cpp: 'window' must be a non-negative integer");
  if (spacing.size() < 3)
    stop("bilateral_filter_cpp: 'spacing' must have 3 elements");
  int nx = dims[0];
  int ny = dims[1];
  int nz = dims[2];
  const R_xlen_t nvox = arr.size();
  if (nx < 0 || ny < 0 || nz < 0 || (R_xlen_t) nx * ny * nz != nvox)
    stop("bilateral_filter_cpp: 'arr' length does not match its dim attribute");

  NumericVector out(nvox);
  out.attr("dim") = dims;
  if (mask_idx.size() == 0 || nvox == 0) return out;

  // Every tap at least max(dim) voxels away is out of bounds from every
  // voxel, and weights are normalised by their in-bounds sum, so clipping the
  // window changes no result; it keeps (2w+1)^3 from overflowing.
  int max_dim = std::max(nx, std::max(ny, nz));
  if (window > max_dim - 1) window = max_dim - 1;

  // Mask membership; an index outside the image is an error, not a skip
  // (audit FILTER-3: the unchecked index overran the output buffer).
  std::vector<unsigned char> in_mask(nvox, 0);
  for (R_xlen_t m = 0; m < mask_idx.size(); ++m) {
    int v = mask_idx[m];
    if (v == NA_INTEGER || v < 1 || (R_xlen_t) v > nvox)
      stop("bilateral_filter_cpp: 'mask_idx' out of bounds");
    in_mask[v - 1] = 1;
  }

  double *arr_ptr = &arr[0];
  double *out_ptr = &out[0];

  // Range scale: the sample SD of the finite in-mask values. One NaN or Inf
  // used to make it NaN, every intensity weight 0 and the filter the
  // identity (audit FILTER-2).
  double intensity_sd = range_scale;
  if (!std::isfinite(intensity_sd)) {
    long double sum = 0.0L, sumsq = 0.0L;
    R_xlen_t count = 0;
    for (R_xlen_t m = 0; m < mask_idx.size(); ++m) {
      double v = arr_ptr[mask_idx[m] - 1];
      if (R_finite(v)) {
        sum += v;
        sumsq += (long double) v * v;
        ++count;
      }
    }
    intensity_sd = 0.0;
    if (count > 1) {
      long double mean = sum / count;
      long double var = (sumsq - count * mean * mean) / (count - 1);
      intensity_sd = (var > 0.0L) ? std::sqrt((double) var) : 0.0;
    }
  }

  NumericMatrix wts = bilateral_weights(window, spatial_sigma, intensity_sigma, spacing, intensity_sd);

  // Precompute intensity denominator (same for all). A zero scale (constant
  // or single-valued input) still averages exactly equal neighbours.
  double intensity_denom = wts(0,1);
  const double min_intensity_denom = 1e-12;
  if (!std::isfinite(intensity_denom) || intensity_denom < min_intensity_denom) {
    intensity_denom = min_intensity_denom;
  }
  NumericVector spatial_wts = wts(_,0);
  double *spatial_ptr = &spatial_wts[0];

  R_xlen_t slicedim = (R_xlen_t) nx * ny;
  int N = spatial_wts.size();

  // Precompute neighborhood offsets and coordinate deltas once.
  std::vector<R_xlen_t> offsets;
  std::vector<int> delta_x;
  std::vector<int> delta_y;
  std::vector<int> delta_z;
  offsets.reserve(N);
  delta_x.reserve(N);
  delta_y.reserve(N);
  delta_z.reserve(N);

  for (int i = -window; i <= window; i++) {
    for (int j = -window; j <= window; j++) {
      for (int k = -window; k <= window; k++) {
        offsets.push_back(i + (R_xlen_t) j * nx + (R_xlen_t) k * slicedim);
        delta_x.push_back(i);
        delta_y.push_back(j);
        delta_z.push_back(k);
      }
    }
  }

  for (R_xlen_t m = 0; m < mask_idx.size(); m++) {
    R_xlen_t center_idx = (R_xlen_t) mask_idx[m] - 1;
    int z = (int) (center_idx / slicedim);
    R_xlen_t rem = center_idx - (R_xlen_t) z * slicedim;
    int y = (int) (rem / nx);
    int x = (int) (rem - (R_xlen_t) y * nx);
    double center_val = arr_ptr[center_idx];

    // A non-finite voxel keeps its value and is never anyone's neighbour,
    // as in bilateral_filter_4d.
    if (!R_finite(center_val)) {
      out_ptr[center_idx] = center_val;
      continue;
    }

    double val_sum = 0.0;
    double w_sum = 0.0;

    for (int n = 0; n < N; n++) {
      int i_vox = x + delta_x[n];
      int j_vox = y + delta_y[n];
      int k_vox = z + delta_z[n];
      if (i_vox < 0 || i_vox >= nx || j_vox < 0 || j_vox >= ny ||
          k_vox < 0 || k_vox >= nz) {
        continue;
      }
      R_xlen_t neigh_idx = center_idx + offsets[n];
      if (!in_mask[neigh_idx]) {
        continue;
      }
      double neigh_val = arr_ptr[neigh_idx];
      if (!R_finite(neigh_val)) {
        continue;
      }

      double diff = neigh_val - center_val;
      double w = spatial_ptr[n] * std::exp(-(diff * diff) / intensity_denom);
      val_sum += w * neigh_val;
      w_sum += w;
    }

    out_ptr[center_idx] = (w_sum > 0.0) ? val_sum / w_sum : center_val;
  }

  return out;
}
