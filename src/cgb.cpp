// [[Rcpp::depends(Rcpp, RcppParallel)]]
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <Rcpp.h>
#include <RcppParallel.h>
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

using namespace Rcpp;
using namespace RcppParallel;

namespace {

// Offsets of the cubic window, kept as three components. (They were once
// packed into one linear offset and unpacked with `/` and `%`; C++ integer
// division truncates toward zero, so any offset with components of mixed sign
// unpacked to the wrong voxel.)
struct SpatialKernel {
  std::vector<int> dx, dy, dz;
  std::vector<double> weights;
  explicit SpatialKernel(int window,
                         double sigma_s,
                         const NumericVector& spacing,
                         int nx,
                         int ny,
                         int nz) {
    // An offset longer than the axis can never land inside the volume.
    int wx = std::min(window, std::max(nx - 1, 0));
    int wy = std::min(window, std::max(ny - 1, 0));
    int wz = std::min(window, std::max(nz - 1, 0));
    for (int oz = -wz; oz <= wz; ++oz) {
      for (int oy = -wy; oy <= wy; ++oy) {
        for (int ox = -wx; ox <= wx; ++ox) {
          dx.push_back(ox);
          dy.push_back(oy);
          dz.push_back(oz);
          double dd = (ox * spacing[0]) * (ox * spacing[0]) +
                      (oy * spacing[1]) * (oy * spacing[1]) +
                      (oz * spacing[2]) * (oz * spacing[2]);
          weights.push_back(std::exp(-(dd) / (2.0 * sigma_s * sigma_s)));
        }
      }
    }
  }
  size_t size() const { return weights.size(); }
};

// Relative tolerance below which a (residual) sum of squares is treated as
// zero: a constant series, or one the nuisance model explains exactly.
const double kVarTol = 1e-10;

inline double clip_r(double r) {
  if (!std::isfinite(r)) {
    return 0.0;
  }
  if (r > 0.999999) return 0.999999;
  if (r < -0.999999) return -0.999999;
  return r;
}

inline double corr_from_sums(long double sx,
                             long double sy,
                             long double sxx,
                             long double syy,
                             long double sxy,
                             long double n) {
  if (n < 3.0L) {
    return 0.0;
  }
  long double mx = sx / n;
  long double my = sy / n;
  long double vx = sxx / n - mx * mx;
  long double vy = syy / n - my * my;
  long double cov = sxy / n - mx * my;
  // A series with no variance has no correlation. Round-off leaves a
  // residue of order eps * (sxx / n), which must not count as variance.
  if (vx <= kVarTol * (sxx / n) || vy <= kVarTol * (syy / n)) {
    return 0.0;
  }
  long double den = std::sqrt(vx * vy);
  if (den <= 0.0L) {
    return 0.0;
  }
  return clip_r(static_cast<double>(cov / den));
}

inline double corr_to_affinity(double r, int mode, double param) {
  if (mode == 0) {
    if (r <= 0.0) return 0.0;
    return std::pow(r, param);
  }
  if (mode == 1) {
    double u = 1.0 - r;
    return std::exp(-(u * u) / (2.0 * param * param));
  }
  double v = r - param;
  return (v > 0.0) ? v : 0.0;
}

inline double dot_self(const double* ptr, int len) {
  double acc = 0.0;
  for (int i = 0; i < len; ++i) {
    acc += ptr[i] * ptr[i];
  }
  return acc;
}

// Number of voxels in a volume, refusing sizes whose 4D linear index would
// not fit the `int` arithmetic used below.
inline int checked_volume_size(const IntegerVector& dims) {
  double nvox = 1.0;
  for (int a = 0; a < 3; ++a) {
    if (dims[a] == NA_INTEGER || dims[a] < 0) stop("array dimensions must be non-negative");
    nvox *= dims[a];
  }
  double nt = (dims.size() == 4) ? dims[3] : 1.0;
  if (nt < 0) stop("array dimensions must be non-negative");
  if (nvox * std::max(nt, 1.0) > 2147483647.0) {
    stop("array has more than 2^31 - 1 elements, which the CGB routines do not support");
  }
  return static_cast<int>(nvox);
}

// 1-based voxel indices must lie inside the volume. NA_INTEGER is negative.
inline void check_mask_idx(const IntegerVector& mask_idx, int nvox) {
  for (R_xlen_t i = 0; i < mask_idx.size(); ++i) {
    int v = mask_idx[i];
    if (v < 1 || v > nvox) {
      stop("mask_idx must hold voxel indices between 1 and %d; element %d is out of range",
           nvox, static_cast<int>(i + 1));
    }
  }
}

// Arguments both graph builders read without further bounds checks.
inline void check_builder_inputs(const IntegerVector& mask_idx,
                                 const IntegerVector& run_ends,
                                 int window,
                                 double spatial_sigma,
                                 const NumericVector& spacing,
                                 int nvox,
                                 int nt) {
  check_mask_idx(mask_idx, nvox);
  if (run_ends.size() < 1) stop("run_ends must have length >= 1");
  int prev = 0;
  for (R_xlen_t k = 0; k < run_ends.size(); ++k) {
    int e = run_ends[k];
    if (e == NA_INTEGER || e < prev || e > nt) {
      stop("run_ends must be non-decreasing time indices between 0 and %d", nt);
    }
    prev = e;
  }
  if (prev != nt) stop("run_ends do not sum to total timepoints");
  if (window == NA_INTEGER || window < 0) stop("window must be a non-negative integer");
  if (!R_finite(spatial_sigma)) stop("spatial_sigma must be a finite number");
  if (spacing.size() < 3) stop("spacing must have three elements");
  for (int a = 0; a < 3; ++a) {
    if (!R_finite(spacing[a])) stop("spacing must be finite");
  }
}

} // namespace

// ------------------------------------------------------------------
// Baseline CGB graph builder (no nuisance projection, unit weights)
// ------------------------------------------------------------------

// [[Rcpp::export]]
List build_cgb_graph_cpp(NumericVector arr,
                         IntegerVector mask_idx,
                         IntegerVector run_ends,
                         int window,
                         double spatial_sigma,
                         NumericVector spacing,
                         int corr_mode,
                         double corr_param,
                         int topk,
                         int leave_out_run,
                         NumericVector run_weights,
                         bool add_self) {
  if (!arr.hasAttribute("dim")) {
    stop("arr must be 4D [nx, ny, nz, nt]");
  }
  IntegerVector dims = arr.attr("dim");
  if (dims.size() != 4) {
    stop("arr must be 4D [nx, ny, nz, nt]");
  }
  int nx = dims[0], ny = dims[1], nz = dims[2], nt = dims[3];
  int slice_xyz = checked_volume_size(dims);
  int slice_xy = nx * ny;
  int N = mask_idx.size();
  check_builder_inputs(mask_idx, run_ends, window, spatial_sigma, spacing, slice_xyz, nt);

  std::vector<uint8_t> in_mask(slice_xyz, 0);
  for (int i = 0; i < N; ++i) {
    int lin = mask_idx[i] - 1;
    if (lin >= 0 && lin < slice_xyz) {
      in_mask[lin] = 1;
    }
  }

  int K = run_ends.size();
  if (K < 1) {
    stop("run_ends must have length >= 1");
  }
  std::vector<int> r_start(K), r_end(K);
  int prev = 0;
  for (int k = 0; k < K; ++k) {
    r_start[k] = prev;
    r_end[k] = run_ends[k];
    prev = r_end[k];
  }
  if (prev != nt) {
    stop("run_ends do not sum to total timepoints");
  }

  std::vector<double> omega(K, 0.0);
  if (run_weights.size() == K) {
    for (int k = 0; k < K; ++k) {
      omega[k] = run_weights[k];
    }
  } else {
    for (int k = 0; k < K; ++k) {
      int nk = r_end[k] - r_start[k];
      omega[k] = std::max(1.0, static_cast<double>(nk) - 3.0);
    }
  }

  SpatialKernel kernel(window, spatial_sigma, spacing, nx, ny, nz);
  const double* data = arr.begin();

  auto count_row = [&](int idx) -> int {
    int lin = mask_idx[idx] - 1;
    int cz = lin / slice_xy;
    int rem = lin % slice_xy;
    int cy = rem / nx;
    int cx = rem % nx;

    std::vector<std::pair<double, int>> neigh;
    neigh.reserve(kernel.size());
    for (size_t m = 0; m < kernel.size(); ++m) {
      int nx_ = cx + kernel.dx[m];
      int ny_ = cy + kernel.dy[m];
      int nz_ = cz + kernel.dz[m];
      if (nx_ < 0 || nx_ >= nx || ny_ < 0 || ny_ >= ny || nz_ < 0 || nz_ >= nz) continue;
      int n_lin = nx_ + ny_ * nx + nz_ * slice_xy;
      if (!in_mask[n_lin]) continue;
      if (add_self && n_lin == lin) continue;

      long double z_acc = 0.0L;
      long double w_acc = 0.0L;

      for (int k = 0; k < K; ++k) {
        if (leave_out_run >= 0 && k == leave_out_run) continue;
        int t0 = r_start[k];
        int t1 = r_end[k];
        long double sx = 0.0L, sy = 0.0L, sxx = 0.0L, syy = 0.0L, sxy = 0.0L, n = 0.0L;
        for (int t = t0; t < t1; ++t) {
          int ci = lin + t * slice_xyz;
          int ni = n_lin + t * slice_xyz;
          double xv = data[ci];
          double yv = data[ni];
          if (!R_finite(xv) || !R_finite(yv)) continue;
          sx += xv;
          sy += yv;
          sxx += static_cast<long double>(xv) * xv;
          syy += static_cast<long double>(yv) * yv;
          sxy += static_cast<long double>(xv) * yv;
          n += 1.0L;
        }
        double r = corr_from_sums(sx, sy, sxx, syy, sxy, n);
        double z = 0.5 * std::log((1.0 + r) / (1.0 - r));
        z_acc += static_cast<long double>(omega[k] * z);
        w_acc += static_cast<long double>(omega[k]);
      }
      if (w_acc <= 0.0L) continue;
      double r_pool = std::tanh(static_cast<double>(z_acc / w_acc));
      double a_r = corr_to_affinity(r_pool, corr_mode, corr_param);
      if (a_r <= 0.0) continue;
      double w = a_r * kernel.weights[m];
      if (w > 0.0) {
        neigh.emplace_back(w, n_lin);
      }
    }

    if (neigh.empty() && !add_self) return 0;
    if (topk > 0 && static_cast<int>(neigh.size()) > topk) {
      std::nth_element(
        neigh.begin(),
        neigh.begin() + topk,
        neigh.end(),
        [](const std::pair<double,int>& lhs, const std::pair<double,int>& rhs) {
          return lhs.first > rhs.first;
        }
      );
      neigh.resize(topk);
    }
    double sumw = add_self ? 1e-12 : 0.0;
    for (const auto& p : neigh) sumw += p.first;
    if (sumw <= 0.0) return 0;
    return static_cast<int>(neigh.size()) + (add_self ? 1 : 0);
  };

  std::vector<int> nnz(N, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < N; ++i) {
    nnz[i] = count_row(i);
  }

  std::vector<int> row_ptr(N + 1, 0);
  for (int i = 0; i < N; ++i) {
    row_ptr[i + 1] = row_ptr[i] + nnz[i];
  }
  int E = row_ptr[N];
  IntegerVector col_ind(E);
  NumericVector val(E);

  auto fill_row = [&](int idx, int write_pos) -> int {
    int lin = mask_idx[idx] - 1;
    int cz = lin / slice_xy;
    int rem = lin % slice_xy;
    int cy = rem / nx;
    int cx = rem % nx;

    std::vector<std::pair<double,int>> neigh;
    neigh.reserve(kernel.size());
    for (size_t m = 0; m < kernel.size(); ++m) {
      int nx_ = cx + kernel.dx[m];
      int ny_ = cy + kernel.dy[m];
      int nz_ = cz + kernel.dz[m];
      if (nx_ < 0 || nx_ >= nx || ny_ < 0 || ny_ >= ny || nz_ < 0 || nz_ >= nz) continue;
      int n_lin = nx_ + ny_ * nx + nz_ * slice_xy;
      if (!in_mask[n_lin]) continue;
      if (add_self && n_lin == lin) continue;

      long double z_acc = 0.0L;
      long double w_acc = 0.0L;

      for (int k = 0; k < K; ++k) {
        if (leave_out_run >= 0 && k == leave_out_run) continue;
        int t0 = r_start[k];
        int t1 = r_end[k];
        long double sx = 0.0L, sy = 0.0L, sxx = 0.0L, syy = 0.0L, sxy = 0.0L, n = 0.0L;
        for (int t = t0; t < t1; ++t) {
          int ci = lin + t * slice_xyz;
          int ni = n_lin + t * slice_xyz;
          double xv = data[ci];
          double yv = data[ni];
          if (!R_finite(xv) || !R_finite(yv)) continue;
          sx += xv;
          sy += yv;
          sxx += static_cast<long double>(xv) * xv;
          syy += static_cast<long double>(yv) * yv;
          sxy += static_cast<long double>(xv) * yv;
          n += 1.0L;
        }
        double r = corr_from_sums(sx, sy, sxx, syy, sxy, n);
        double z = 0.5 * std::log((1.0 + r) / (1.0 - r));
        z_acc += static_cast<long double>(omega[k] * z);
        w_acc += static_cast<long double>(omega[k]);
      }
      if (w_acc <= 0.0L) continue;
      double r_pool = std::tanh(static_cast<double>(z_acc / w_acc));
      double a_r = corr_to_affinity(r_pool, corr_mode, corr_param);
      if (a_r <= 0.0) continue;
      double w = a_r * kernel.weights[m];
      if (w > 0.0) {
        neigh.emplace_back(w, n_lin);
      }
    }

    if (neigh.empty() && !add_self) return 0;
    if (topk > 0 && static_cast<int>(neigh.size()) > topk) {
      std::nth_element(
        neigh.begin(),
        neigh.begin() + topk,
        neigh.end(),
        [](const std::pair<double,int>& lhs, const std::pair<double,int>& rhs) {
          return lhs.first > rhs.first;
        }
      );
      neigh.resize(topk);
    }
    // Merge self-edge (optional) with neighbors
    std::vector<std::pair<double,int>> cand;
    cand.reserve(neigh.size() + (add_self ? 1 : 0));
    if (add_self) cand.emplace_back(1e-12, lin);
    cand.insert(cand.end(), neigh.begin(), neigh.end());
    // Capacity promised in counting pass
    const int cap = row_ptr[idx + 1] - row_ptr[idx];
    if ((int)cand.size() > cap) {
      std::nth_element(
        cand.begin(),
        cand.begin() + cap,
        cand.end(),
        [](const std::pair<double,int>& L, const std::pair<double,int>& R){ return L.first > R.first; }
      );
      cand.resize(cap);
    }
    while ((int)cand.size() < cap) {
      cand.emplace_back(1e-12, lin);
    }
    double sumw = 0.0;
    for (const auto& p : cand) sumw += p.first;
    if (sumw <= 0.0) sumw = 1.0;
    const double inv = 1.0 / sumw;
    for (int k = 0; k < cap; ++k) {
      col_ind[write_pos + k] = cand[k].second;
      val[write_pos + k]     = cand[k].first * inv;
    }
    return cap;
  };

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < N; ++i) {
    fill_row(i, row_ptr[i]);
  }

  return List::create(
    _["row_ptr"] = wrap(row_ptr),
    _["col_ind"] = col_ind,
    _["val"] = val,
    _["dims3d"] = IntegerVector::create(nx, ny, nz),
    _["mask_idx"] = mask_idx
  );
}

// ------------------------------------------------------------------
// Builder with nuisance projection + time weights
// ------------------------------------------------------------------

// [[Rcpp::export]]
List build_cgb_graph_nuis_cpp(NumericVector arr,
                              IntegerVector mask_idx,
                              IntegerVector run_ends,
                              int window,
                              double spatial_sigma,
                              NumericVector spacing,
                              int corr_mode,
                              double corr_param,
                              int topk,
                              int leave_out_run,
                              NumericVector run_weights,
                              List Q_list,
                              List sqrtw_list,
                              bool add_self) {
  if (!arr.hasAttribute("dim")) {
    stop("arr must be 4D [nx, ny, nz, nt]");
  }
  IntegerVector dims = arr.attr("dim");
  if (dims.size() != 4) {
    stop("arr must be 4D [nx, ny, nz, nt]");
  }
  int nx = dims[0], ny = dims[1], nz = dims[2], nt = dims[3];
  int slice_xyz = checked_volume_size(dims);
  int slice_xy = nx * ny;
  int N = mask_idx.size();
  check_builder_inputs(mask_idx, run_ends, window, spatial_sigma, spacing, slice_xyz, nt);

  std::vector<int> row_of(slice_xyz, -1);
  for (int i = 0; i < N; ++i) {
    int lin = mask_idx[i] - 1;
    if (lin >= 0 && lin < slice_xyz) {
      row_of[lin] = i;
    }
  }

  int K = run_ends.size();
  if (K < 1) stop("run_ends must have length >= 1");
  std::vector<int> r_start(K), r_end(K);
  int prev = 0;
  for (int k = 0; k < K; ++k) {
    r_start[k] = prev;
    r_end[k] = run_ends[k];
    prev = r_end[k];
  }
  if (prev != nt) {
    stop("run_ends do not sum to total timepoints");
  }

  std::vector<double> omega(K, 0.0);
  if (run_weights.size() == K) {
    for (int k = 0; k < K; ++k) omega[k] = run_weights[k];
  } else {
    for (int k = 0; k < K; ++k) {
      int nk = r_end[k] - r_start[k];
      omega[k] = std::max(1.0, static_cast<double>(nk) - 3.0);
    }
  }

  if (Q_list.size() != 0 && Q_list.size() != K) {
    stop("Q_list must be empty or have one entry per run");
  }
  if (sqrtw_list.size() != 0 && sqrtw_list.size() != K) {
    stop("sqrtw_list must be empty or have one entry per run");
  }
  std::vector<bool> has_proj(K, false);
  std::vector<int> pcols(K, 0);
  for (int k = 0; k < K; ++k) {
    if (Q_list.size() == K && sqrtw_list.size() == K &&
        Q_list[k] != R_NilValue && sqrtw_list[k] != R_NilValue) {
      NumericMatrix Qk(Q_list[k]);
      NumericVector Swk(sqrtw_list[k]);
      // Both are indexed by time point within the run.
      int run_len = r_end[k] - r_start[k];
      if (Qk.nrow() != run_len) {
        stop("Q_list[[%d]] must have one row per time point of its run (%d)", k + 1, run_len);
      }
      if (Swk.size() != run_len) {
        stop("sqrtw_list[[%d]] must have one weight per time point of its run (%d)", k + 1, run_len);
      }
      pcols[k] = Qk.ncol();
      has_proj[k] = true;
    }
  }

  SpatialKernel kernel(window, spatial_sigma, spacing, nx, ny, nz);
  const double* data = arr.begin();

  size_t total_p = 0;
  for (int k = 0; k < K; ++k) {
    total_p += static_cast<size_t>(pcols[k]);
  }
  std::vector<size_t> p_offset(K + 1, 0);
  for (int k = 0; k < K; ++k) {
    p_offset[k + 1] = p_offset[k] + static_cast<size_t>(pcols[k]);
  }
  std::vector<double> sxx_w(static_cast<size_t>(K) * static_cast<size_t>(N), 0.0);
  std::vector<double> gx(static_cast<size_t>(N) * total_p, 0.0);

  std::vector<NumericMatrix> Qm(K);
  std::vector<NumericVector> Sw(K);
  std::vector<const double*> Q_ptr(K, nullptr);
  std::vector<const double*> Sw_ptr(K, nullptr);
  std::vector<int> Q_nrow(K, 0), Q_ncol(K, 0);
  for (int k = 0; k < K; ++k) {
    if (has_proj[k]) {
      Qm[k] = as<NumericMatrix>(Q_list[k]);
      Sw[k] = as<NumericVector>(sqrtw_list[k]);
      Q_ptr[k] = Qm[k].begin();
      Sw_ptr[k] = Sw[k].begin();
      Q_nrow[k] = Qm[k].nrow();
      Q_ncol[k] = Qm[k].ncol();
    }
  }

  // Frames with positive weight per run; a frame of weight 0 is censored and
  // must not enter any sum, even through 0 * NA.
  std::vector<int> n_pos(K, 0);
  for (int k = 0; k < K; ++k) {
    int len = r_end[k] - r_start[k];
    for (int t = 0; t < len; ++t) {
      if (!has_proj[k] || Sw_ptr[k][t] > 0.0) ++n_pos[k];
    }
  }
  // clean[k * N + mi]: every positive-weight frame of the run is finite, so
  // the precomputed sums below are valid for that voxel.
  std::vector<unsigned char> clean(static_cast<size_t>(K) * static_cast<size_t>(N), 1);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int mi = 0; mi < N; ++mi) {
    int lin = mask_idx[mi] - 1;
    for (int k = 0; k < K; ++k) {
      int t0 = r_start[k];
      int t1 = r_end[k];
      long double sxx = 0.0L;
      bool ok = true;
      if (has_proj[k]) {
        int pk = pcols[k];
        size_t off = p_offset[k];
        for (int p = 0; p < pk; ++p) {
          gx[static_cast<size_t>(mi) * total_p + off + p] = 0.0;
        }
        for (int t = 0; t < (t1 - t0); ++t) {
          double sw = Sw_ptr[k][t];
          if (!(sw > 0.0)) continue;
          double xv = data[lin + (t0 + t) * slice_xyz];
          if (!R_finite(xv)) { ok = false; continue; }
          double xw = sw * xv;
          sxx += static_cast<long double>(xw) * xw;
          for (int p = 0; p < pk; ++p) {
            gx[static_cast<size_t>(mi) * total_p + off + p] +=
              Q_ptr[k][t + p * Q_nrow[k]] * xw;
          }
        }
      } else {
        for (int t = t0; t < t1; ++t) {
          double xv = data[lin + t * slice_xyz];
          if (!R_finite(xv)) { ok = false; continue; }
          sxx += static_cast<long double>(xv) * xv;
        }
      }
      sxx_w[static_cast<size_t>(k) * static_cast<size_t>(N) + mi] = static_cast<double>(sxx);
      clean[static_cast<size_t>(k) * static_cast<size_t>(N) + mi] = ok ? 1 : 0;
    }
  }

  // Correlation of voxels mi and mj in run k after the weighted nuisance
  // projection, over the frames with positive weight where both series are
  // finite. As in the baseline builder, fewer than 3 such frames, or a series
  // with no residual variance, give r = 0. One function serves the counting
  // and filling passes so they cannot disagree.
  auto run_r = [&](int mi, int mj, int lin, int n_lin, int k) -> double {
    const int t0 = r_start[k];
    const int len = r_end[k] - t0;
    const size_t kN = static_cast<size_t>(k) * static_cast<size_t>(N);
    const bool fast = clean[kN + mi] && clean[kN + mj];

    if (!has_proj[k]) {
      long double sxx = 0.0L, syy = 0.0L, sxy = 0.0L;
      int n = 0;
      for (int t = 0; t < len; ++t) {
        double xi = data[lin + (t0 + t) * slice_xyz];
        double xj = data[n_lin + (t0 + t) * slice_xyz];
        if (!R_finite(xi) || !R_finite(xj)) continue;
        sxy += static_cast<long double>(xi) * xj;
        sxx += static_cast<long double>(xi) * xi;
        syy += static_cast<long double>(xj) * xj;
        ++n;
      }
      if (n < 3 || sxx <= 0.0L || syy <= 0.0L) return 0.0;
      return clip_r(static_cast<double>(sxy / std::sqrt(sxx * syy)));
    }

    const int pk = pcols[k];
    const double* Qk = Q_ptr[k];
    const int qn = Q_nrow[k];
    const double* swk = Sw_ptr[k];

    if (fast) {
      if (n_pos[k] < 3) return 0.0;
      long double sxy = 0.0L;
      for (int t = 0; t < len; ++t) {
        double sw = swk[t];
        if (!(sw > 0.0)) continue;
        sxy += static_cast<long double>(sw * sw) *
               data[lin + (t0 + t) * slice_xyz] * data[n_lin + (t0 + t) * slice_xyz];
      }
      const size_t offp = p_offset[k];
      const double* gi = &gx[static_cast<size_t>(mi) * total_p + offp];
      const double* gj = &gx[static_cast<size_t>(mj) * total_p + offp];
      double dotg = 0.0;
      for (int p = 0; p < pk; ++p) dotg += gi[p] * gj[p];
      double sxx = sxx_w[kN + mi];
      double syy = sxx_w[kN + mj];
      double rxx = sxx - dot_self(gi, pk);
      double ryy = syy - dot_self(gj, pk);
      if (rxx <= kVarTol * sxx || ryy <= kVarTol * syy) return 0.0;
      return clip_r((static_cast<double>(sxy) - dotg) / std::sqrt(rxx * ryy));
    }

    // A non-finite value in a positive-weight frame of either series: drop
    // that frame for this pair and project on the remaining frames. The
    // columns of Q restricted to those frames span the weighted design
    // restricted to them, so re-orthonormalising them (modified Gram-Schmidt,
    // dropping columns that become dependent) gives the projector.
    std::vector<int> keep;
    keep.reserve(len);
    for (int t = 0; t < len; ++t) {
      if (!(swk[t] > 0.0)) continue;
      double xi = data[lin + (t0 + t) * slice_xyz];
      double xj = data[n_lin + (t0 + t) * slice_xyz];
      if (R_finite(xi) && R_finite(xj)) keep.push_back(t);
    }
    const int nD = static_cast<int>(keep.size());
    if (nD < 3) return 0.0;
    std::vector<double> xr(nD), yr(nD);
    double sxx = 0.0, syy = 0.0;
    for (int u = 0; u < nD; ++u) {
      int t = keep[u];
      xr[u] = swk[t] * data[lin + (t0 + t) * slice_xyz];
      yr[u] = swk[t] * data[n_lin + (t0 + t) * slice_xyz];
      sxx += xr[u] * xr[u];
      syy += yr[u] * yr[u];
    }
    std::vector<double> basis;  // orthonormal columns, nD each
    std::vector<double> col(nD);
    for (int p = 0; p < pk; ++p) {
      double norm0 = 0.0;
      for (int u = 0; u < nD; ++u) {
        col[u] = Qk[keep[u] + p * qn];
        norm0 += col[u] * col[u];
      }
      norm0 = std::sqrt(norm0);
      if (!(norm0 > 0.0)) continue;
      const int nb = static_cast<int>(basis.size()) / nD;
      for (int pass = 0; pass < 2; ++pass) {
        for (int b = 0; b < nb; ++b) {
          const double* q = &basis[static_cast<size_t>(b) * nD];
          double a = 0.0;
          for (int u = 0; u < nD; ++u) a += q[u] * col[u];
          for (int u = 0; u < nD; ++u) col[u] -= a * q[u];
        }
      }
      double norm = 0.0;
      for (int u = 0; u < nD; ++u) norm += col[u] * col[u];
      norm = std::sqrt(norm);
      if (norm <= 1e-7 * norm0) continue;
      for (int u = 0; u < nD; ++u) basis.push_back(col[u] / norm);
    }
    const int nb = static_cast<int>(basis.size()) / nD;
    for (int b = 0; b < nb; ++b) {
      const double* q = &basis[static_cast<size_t>(b) * nD];
      double ax = 0.0, ay = 0.0;
      for (int u = 0; u < nD; ++u) { ax += q[u] * xr[u]; ay += q[u] * yr[u]; }
      for (int u = 0; u < nD; ++u) { xr[u] -= ax * q[u]; yr[u] -= ay * q[u]; }
    }
    double rxx = 0.0, ryy = 0.0, rxy = 0.0;
    for (int u = 0; u < nD; ++u) {
      rxx += xr[u] * xr[u];
      ryy += yr[u] * yr[u];
      rxy += xr[u] * yr[u];
    }
    if (rxx <= kVarTol * sxx || ryy <= kVarTol * syy) return 0.0;
    return clip_r(rxy / std::sqrt(rxx * ryy));
  };

  auto count_row = [&](int mi) -> int {
    int lin = mask_idx[mi] - 1;
    int cz = lin / slice_xy;
    int rem = lin % slice_xy;
    int cy = rem / nx;
    int cx = rem % nx;

    std::vector<std::pair<double,int>> neigh;
    neigh.reserve(kernel.size());

    for (size_t m = 0; m < kernel.size(); ++m) {
      int nx_ = cx + kernel.dx[m];
      int ny_ = cy + kernel.dy[m];
      int nz_ = cz + kernel.dz[m];
      if (nx_ < 0 || nx_ >= nx || ny_ < 0 || ny_ >= ny || nz_ < 0 || nz_ >= nz) continue;
      int n_lin = nx_ + ny_ * nx + nz_ * slice_xy;
      int mj = (n_lin >= 0 && n_lin < slice_xyz) ? row_of[n_lin] : -1;
      if (mj < 0) continue;
      if (add_self && n_lin == lin) continue;

      long double z_acc = 0.0L;
      long double w_acc = 0.0L;

      for (int k = 0; k < K; ++k) {
        if (leave_out_run >= 0 && k == leave_out_run) continue;
        double r = run_r(mi, mj, lin, n_lin, k);
        double z = 0.5 * std::log((1.0 + r) / (1.0 - r));
        z_acc += static_cast<long double>(omega[k] * z);
        w_acc += static_cast<long double>(omega[k]);
      }

      if (w_acc <= 0.0L) continue;
      double r_pool = std::tanh(static_cast<double>(z_acc / w_acc));
      double a_r = corr_to_affinity(r_pool, corr_mode, corr_param);
      if (a_r <= 0.0) continue;
      double w = a_r * kernel.weights[m];
      if (w > 0.0) neigh.emplace_back(w, n_lin);
    }

    if (neigh.empty() && !add_self) return 0;
    if (topk > 0 && static_cast<int>(neigh.size()) > topk) {
      std::nth_element(
        neigh.begin(),
        neigh.begin() + topk,
        neigh.end(),
        [](const std::pair<double,int>& lhs, const std::pair<double,int>& rhs) {
          return lhs.first > rhs.first;
        }
      );
      neigh.resize(topk);
    }
    double sumw = add_self ? 1e-12 : 0.0;
    for (const auto& p : neigh) sumw += p.first;
    if (sumw <= 0.0) return 0;
    return static_cast<int>(neigh.size()) + (add_self ? 1 : 0);
  };

  std::vector<int> nnz(N, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < N; ++i) {
    nnz[i] = count_row(i);
  }

  std::vector<int> row_ptr(N + 1, 0);
  for (int i = 0; i < N; ++i) {
    row_ptr[i + 1] = row_ptr[i] + nnz[i];
  }
  int E = row_ptr[N];
  IntegerVector col_ind(E);
  NumericVector val(E);

  auto fill_row = [&](int mi, int write_pos) -> int {
    int lin = mask_idx[mi] - 1;
    int cz = lin / slice_xy;
    int rem = lin % slice_xy;
    int cy = rem / nx;
    int cx = rem % nx;

    std::vector<std::pair<double,int>> neigh;
    neigh.reserve(kernel.size());

    for (size_t m = 0; m < kernel.size(); ++m) {
      int nx_ = cx + kernel.dx[m];
      int ny_ = cy + kernel.dy[m];
      int nz_ = cz + kernel.dz[m];
      if (nx_ < 0 || nx_ >= nx || ny_ < 0 || ny_ >= ny || nz_ < 0 || nz_ >= nz) continue;
      int n_lin = nx_ + ny_ * nx + nz_ * slice_xy;
      int mj = (n_lin >= 0 && n_lin < slice_xyz) ? row_of[n_lin] : -1;
      if (mj < 0) continue;
      // Same rule as the counting pass and the baseline builder: with a self
      // edge the centre is not also a candidate neighbour.
      if (add_self && n_lin == lin) continue;

      long double z_acc = 0.0L;
      long double w_acc = 0.0L;

      for (int k = 0; k < K; ++k) {
        if (leave_out_run >= 0 && k == leave_out_run) continue;
        double r = run_r(mi, mj, lin, n_lin, k);
        double z = 0.5 * std::log((1.0 + r) / (1.0 - r));
        z_acc += static_cast<long double>(omega[k] * z);
        w_acc += static_cast<long double>(omega[k]);
      }

      if (w_acc <= 0.0L) continue;
      double r_pool = std::tanh(static_cast<double>(z_acc / w_acc));
      double a_r = corr_to_affinity(r_pool, corr_mode, corr_param);
      if (a_r <= 0.0) continue;
      double w = a_r * kernel.weights[m];
      if (w > 0.0) neigh.emplace_back(w, n_lin);
    }

    if (neigh.empty() && !add_self) return 0;
    if (topk > 0 && static_cast<int>(neigh.size()) > topk) {
      std::nth_element(
        neigh.begin(),
        neigh.begin() + topk,
        neigh.end(),
        [](const std::pair<double,int>& lhs, const std::pair<double,int>& rhs) {
          return lhs.first > rhs.first;
        }
      );
      neigh.resize(topk);
    }
    // Merge self-edge (optional) with neighbors
    std::vector<std::pair<double,int>> cand;
    cand.reserve(neigh.size() + (add_self ? 1 : 0));
    if (add_self) cand.emplace_back(1e-12, lin);
    cand.insert(cand.end(), neigh.begin(), neigh.end());
    // Capacity promised in counting pass
    const int cap = row_ptr[mi + 1] - row_ptr[mi];
    if ((int)cand.size() > cap) {
      std::nth_element(
        cand.begin(),
        cand.begin() + cap,
        cand.end(),
        [](const std::pair<double,int>& L, const std::pair<double,int>& R){ return L.first > R.first; }
      );
      cand.resize(cap);
    }
    while ((int)cand.size() < cap) {
      cand.emplace_back(1e-12, lin);
    }
    double sumw = 0.0;
    for (const auto& p : cand) sumw += p.first;
    if (sumw <= 0.0) sumw = 1.0;
    const double inv = 1.0 / sumw;
    for (int k = 0; k < cap; ++k) {
      col_ind[write_pos + k] = cand[k].second;
      val[write_pos + k]     = cand[k].first * inv;
    }
    return cap;
  };

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < N; ++i) {
    fill_row(i, row_ptr[i]);
  }

  return List::create(
    _["row_ptr"] = wrap(row_ptr),
    _["col_ind"] = col_ind,
    _["val"] = val,
    _["dims3d"] = IntegerVector::create(nx, ny, nz),
    _["mask_idx"] = mask_idx
  );
}

// ------------------------------------------------------------------
// Apply CSR graph to NeuroVol/NeuroVec
// ------------------------------------------------------------------

// [[Rcpp::export]]
NumericVector apply_cgb_graph_cpp(NumericVector arr,
                                  IntegerVector row_ptr,
                                  IntegerVector col_ind,
                                  NumericVector val,
                                  IntegerVector mask_idx,
                                  int passes = 1,
                                  double lambda = 1.0) {
  if (!arr.hasAttribute("dim")) {
    stop("arr must be 3D or 4D");
  }
  IntegerVector dims = arr.attr("dim");
  if (dims.size() < 3 || dims.size() > 4) {
    stop("arr must be 3D or 4D");
  }
  bool has_t = (dims.size() == 4);
  int nt = has_t ? dims[3] : 1;
  int slice_xyz = checked_volume_size(dims);
  int N = mask_idx.size();

  // The loops below index `arr` through the graph without bounds checks, so a
  // graph that does not fit this image must be refused here.
  check_mask_idx(mask_idx, slice_xyz);
  if (row_ptr.size() != static_cast<R_xlen_t>(N) + 1) {
    stop("row_ptr must have length(mask_idx) + 1 entries");
  }
  if (val.size() != col_ind.size()) {
    stop("val and col_ind must have the same length");
  }
  if (row_ptr[0] != 0) stop("row_ptr must start at 0");
  for (int i = 0; i < N; ++i) {
    if (row_ptr[i + 1] == NA_INTEGER || row_ptr[i + 1] < row_ptr[i]) {
      stop("row_ptr must be non-decreasing");
    }
  }
  if (row_ptr[N] != col_ind.size()) {
    stop("row_ptr must end at length(col_ind)");
  }
  for (R_xlen_t p = 0; p < col_ind.size(); ++p) {
    int j = col_ind[p];
    if (j < 0 || j >= slice_xyz) {
      stop("col_ind must hold 0-based voxel indices below %d; element %d is out of range",
           slice_xyz, static_cast<int>(p + 1));
    }
  }

  NumericVector cur = clone(arr);
  NumericVector tmp(arr.size());

  for (int pass = 0; pass < passes; ++pass) {
    std::copy(cur.begin(), cur.end(), tmp.begin());
    double* x_in = cur.begin();
    double* x_out = tmp.begin();

    for (int t = 0; t < nt; ++t) {
      int t_off = t * slice_xyz;
      for (int i = 0; i < N; ++i) {
        int center_lin = mask_idx[i] - 1;
        int start = row_ptr[i];
        int end = row_ptr[i + 1];
        double acc = 0.0;
        for (int p = start; p < end; ++p) {
          int j_lin = col_ind[p];
          double w = val[p];
          acc += w * x_in[j_lin + t_off];
        }
        if (lambda >= 1.0) {
          x_out[center_lin + t_off] = acc;
        } else {
          x_out[center_lin + t_off] =
            (1.0 - lambda) * x_in[center_lin + t_off] + lambda * acc;
        }
      }
    }
    std::copy(tmp.begin(), tmp.end(), cur.begin());
  }

  cur.attr("dim") = dims;
  return cur;
}
