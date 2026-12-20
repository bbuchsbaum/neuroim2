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
#include <iterator>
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

// Relative tolerance below which a residual sum of squares counts as zero:
// a constant series, or one the nuisance model explains exactly. Residuals
// are formed explicitly (centred / projected series, not sxx - n * mean^2),
// so what is left of a constant is round-off of order (n * eps)^2 of its
// weighted sum of squares, at most ~1e-23 for 10,000 frames. Real signal at
// sd/mean = 1e-8 leaves ~1e-16, so it keeps its correlation.
const double kVarTol = 1e-18;

inline double clip_r(double r) {
  if (!std::isfinite(r)) {
    return 0.0;
  }
  if (r > 0.999999) return 0.999999;
  if (r < -0.999999) return -0.999999;
  return r;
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
                              bool add_self);

// The baseline graph (Pearson r per run) is the nuisance graph with an
// intercept-only model and unit weights: projecting out the intercept over a
// pair's usable frames is centring over those frames. Building it with the
// same code keeps the two paths identical by construction.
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
  int K = run_ends.size();
  List Q_list(K), sw_list(K);
  int prev = 0;
  for (int k = 0; k < K; ++k) {
    int end = run_ends[k];
    // Malformed run_ends are reported by the builder's own checks.
    int len = (end == NA_INTEGER || end < prev) ? 0 : end - prev;
    NumericMatrix Q(len, len > 0 ? 1 : 0);
    for (int t = 0; t < len; ++t) Q(t, 0) = 1.0 / std::sqrt(static_cast<double>(len));
    Q_list[k] = Q;
    sw_list[k] = NumericVector(len, 1.0);
    if (end != NA_INTEGER && end > prev) prev = end;
  }
  return build_cgb_graph_nuis_cpp(arr, mask_idx, run_ends, window, spatial_sigma,
                                  spacing, corr_mode, corr_param, topk, leave_out_run,
                                  run_weights, Q_list, sw_list, add_self);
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

  std::vector<NumericMatrix> Qm(K);
  std::vector<NumericVector> Sw(K);
  std::vector<const double*> Q_ptr(K, nullptr);
  std::vector<const double*> Sw_ptr(K, nullptr);
  std::vector<int> Q_nrow(K, 0);
  for (int k = 0; k < K; ++k) {
    if (has_proj[k]) {
      Qm[k] = as<NumericMatrix>(Q_list[k]);
      Sw[k] = as<NumericVector>(sqrtw_list[k]);
      Q_ptr[k] = Qm[k].begin();
      Sw_ptr[k] = Sw[k].begin();
      Q_nrow[k] = Qm[k].nrow();
      for (R_xlen_t i = 0; i < Qm[k].size(); ++i) {
        if (!R_finite(Q_ptr[k][i])) stop("Q_list[[%d]] must be finite", k + 1);
      }
      for (R_xlen_t i = 0; i < Sw[k].size(); ++i) {
        if (!R_finite(Sw_ptr[k][i]) || Sw_ptr[k][i] < 0.0)
          stop("sqrtw_list[[%d]] must be finite and non-negative", k + 1);
      }
    }
  }
  auto sw_of = [&](int k, int t) -> double { return has_proj[k] ? Sw_ptr[k][t] : 1.0; };
  auto value = [&](int lin_, int k, int t) -> double {
    return data[lin_ + (r_start[k] + t) * slice_xyz];
  };

  // Frames in use per run: positive weight and finite in at least one mask
  // voxel. A frame of weight 0 is censored and never enters a sum (not even
  // as 0 * NA); a frame that is missing everywhere would be dropped from every
  // pair anyway, so dropping it here changes no result. Run pooling weights
  // depend on run lengths only, so they are unaffected.
  std::vector<std::vector<int>> used(K);
  for (int k = 0; k < K; ++k) {
    int len = r_end[k] - r_start[k];
    for (int t = 0; t < len; ++t) {
      if (!(sw_of(k, t) > 0.0)) continue;
      for (int i = 0; i < N; ++i) {
        if (R_finite(value(mask_idx[i] - 1, k, t))) { used[k].push_back(t); break; }
      }
    }
  }

  // Orthonormal basis (columns of length frames.size()) of the weighted
  // nuisance design restricted to `frames`: the rows of Q on those frames
  // span it, so re-orthonormalise them (modified Gram-Schmidt, twice,
  // dropping columns that become dependent).
  auto make_basis = [&](int k, const std::vector<int>& frames, std::vector<double>& basis) -> int {
    basis.clear();
    if (!has_proj[k]) return 0;
    const int nD = static_cast<int>(frames.size());
    const int pk = pcols[k];
    std::vector<double> col(nD);
    int nb = 0;
    for (int p = 0; p < pk; ++p) {
      double norm0 = 0.0;
      for (int u = 0; u < nD; ++u) {
        col[u] = Q_ptr[k][frames[u] + p * Q_nrow[k]];
        norm0 += col[u] * col[u];
      }
      norm0 = std::sqrt(norm0);
      if (!(norm0 > 0.0)) continue;
      for (int pass = 0; pass < 2; ++pass) {
        for (int bcol = 0; bcol < nb; ++bcol) {
          const double* q = &basis[static_cast<size_t>(bcol) * nD];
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
      ++nb;
    }
    return nb;
  };

  // Weighted series of voxel `lin_` on `frames` with the basis projected out
  // (twice, for accuracy). Returns the weighted total sum of squares and the
  // residual sum of squares.
  auto residualize = [&](int k, const std::vector<int>& frames, const std::vector<double>& basis,
                         int nb, int lin_, double* out, double& ss_tot, double& ss_res) {
    const int nD = static_cast<int>(frames.size());
    ss_tot = 0.0;
    for (int u = 0; u < nD; ++u) {
      out[u] = sw_of(k, frames[u]) * value(lin_, k, frames[u]);
      ss_tot += out[u] * out[u];
    }
    for (int pass = 0; pass < 2; ++pass) {
      for (int bcol = 0; bcol < nb; ++bcol) {
        const double* q = &basis[static_cast<size_t>(bcol) * nD];
        double a = 0.0;
        for (int u = 0; u < nD; ++u) a += q[u] * out[u];
        for (int u = 0; u < nD; ++u) out[u] -= a * q[u];
      }
    }
    ss_res = 0.0;
    for (int u = 0; u < nD; ++u) ss_res += out[u] * out[u];
  };

  // Per run: the basis on all frames in use, and for each voxel its
  // weighted series on those frames with non-finite values replaced by the
  // voxel's weighted mean, projected on that basis. Deleting a set F of
  // frames from a weighted least-squares fit is the same as adding one
  // indicator regressor per deleted frame, so the residuals of a pair on its
  // usable frames follow from these stored residuals by a correction of
  // size |F| (below). Filling with the mean keeps the stored residuals at
  // the scale of the data's variation, so the correction does not cancel.
  std::vector<std::vector<double>> B0(K);
  std::vector<int> nb0(K, 0);
  for (int k = 0; k < K; ++k) nb0[k] = make_basis(k, used[k], B0[k]);

  std::vector<size_t> res_off(static_cast<size_t>(K) * N + 1, 0);
  for (int k = 0; k < K; ++k) {
    for (int i = 0; i < N; ++i) {
      size_t c = static_cast<size_t>(k) * N + i;
      res_off[c + 1] = res_off[c] + used[k].size();
    }
  }
  std::vector<double> res(res_off.back());          // stored residuals
  std::vector<double> xfill(res_off.back());        // weighted, mean-filled series
  std::vector<double> ss_res(static_cast<size_t>(K) * N, 0.0);
  std::vector<double> ss_tot(static_cast<size_t>(K) * N, 0.0);
  // Non-finite frames of each voxel, as positions in used[k].
  std::vector<std::vector<int>> bad(static_cast<size_t>(K) * N);
  for (int k = 0; k < K; ++k) {
    const int nU = static_cast<int>(used[k].size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
      const size_t c = static_cast<size_t>(k) * N + i;
      const int lin_ = mask_idx[i] - 1;
      double* xf = xfill.data() + res_off[c];
      double* r = res.data() + res_off[c];
      double sw_sum = 0.0, wx_sum = 0.0;
      for (int u = 0; u < nU; ++u) {
        double v = value(lin_, k, used[k][u]);
        double sw = sw_of(k, used[k][u]);
        if (R_finite(v)) { sw_sum += sw * sw; wx_sum += sw * sw * v; }
        else bad[c].push_back(u);
      }
      const double m = (sw_sum > 0.0) ? wx_sum / sw_sum : 0.0;
      double tot = 0.0;
      for (int u = 0; u < nU; ++u) {
        double v = value(lin_, k, used[k][u]);
        xf[u] = sw_of(k, used[k][u]) * (R_finite(v) ? v : m);
        r[u] = xf[u];
        tot += xf[u] * xf[u];
      }
      for (int pass = 0; pass < 2; ++pass) {
        for (int bcol = 0; bcol < nb0[k]; ++bcol) {
          const double* q = &B0[k][static_cast<size_t>(bcol) * nU];
          double a = 0.0;
          for (int u = 0; u < nU; ++u) a += q[u] * r[u];
          for (int u = 0; u < nU; ++u) r[u] -= a * q[u];
        }
      }
      double rr = 0.0;
      for (int u = 0; u < nU; ++u) rr += r[u] * r[u];
      ss_res[c] = rr;
      ss_tot[c] = tot;
    }
  }

  // Above this many deleted frames in a pair, rebuild the basis directly.
  const int kMaxIndicators = 16;

  // Correlation of voxels mi and mj in run k after the weighted nuisance
  // projection, over the frames in use where both series are finite. Fewer
  // than 3 such frames, or a series with no residual variance, give r = 0.
  // One function serves the counting and filling passes.
  auto run_r = [&](int mi, int mj, int lin, int n_lin, int k) -> double {
    const size_t ci = static_cast<size_t>(k) * N + mi;
    const size_t cj = static_cast<size_t>(k) * N + mj;
    const int nU = static_cast<int>(used[k].size());
    // F: frames deleted for this pair (union of the two non-finite sets).
    std::vector<int> F;
    {
      const std::vector<int>& bi = bad[ci];
      const std::vector<int>& bj = bad[cj];
      F.reserve(bi.size() + bj.size());
      std::set_union(bi.begin(), bi.end(), bj.begin(), bj.end(), std::back_inserter(F));
    }
    const int f = static_cast<int>(F.size());
    if (nU - f < 3) return 0.0;

    if (f > kMaxIndicators) {
      std::vector<int> frames;
      frames.reserve(nU - f);
      size_t b = 0;
      for (int u = 0; u < nU; ++u) {
        if (b < F.size() && F[b] == u) { ++b; continue; }
        frames.push_back(used[k][u]);
      }
      std::vector<double> basis;
      int nb = make_basis(k, frames, basis);
      const int nD = static_cast<int>(frames.size());
      std::vector<double> xr(nD), yr(nD);
      double tx, rx, ty, ry;
      residualize(k, frames, basis, nb, lin, xr.data(), tx, rx);
      residualize(k, frames, basis, nb, n_lin, yr.data(), ty, ry);
      if (rx <= kVarTol * tx || ry <= kVarTol * ty) return 0.0;
      double rxy = 0.0;
      for (int u = 0; u < nD; ++u) rxy += xr[u] * yr[u];
      return clip_r(rxy / std::sqrt(rx * ry));
    }

    const double* ex = res.data() + res_off[ci];
    const double* ey = res.data() + res_off[cj];
    double exx = ss_res[ci], eyy = ss_res[cj], exy = 0.0;
    for (int u = 0; u < nU; ++u) exy += ex[u] * ey[u];
    double tx = ss_tot[ci], ty = ss_tot[cj];
    if (f > 0) {
      const double* xf = xfill.data() + res_off[ci];
      const double* yf = xfill.data() + res_off[cj];
      for (int s2 = 0; s2 < f; ++s2) {
        tx -= xf[F[s2]] * xf[F[s2]];
        ty -= yf[F[s2]] * yf[F[s2]];
      }
      // G = I - P[F, F] (P = B0 B0'), the Gram matrix of the projected
      // indicators; their inner products with a stored residual are the
      // residual's values at F. Cholesky, skipping dependent indicators
      // (their direction is already removed).
      const int nb = nb0[k];
      const double* B = B0[k].data();
      std::vector<double> L(static_cast<size_t>(f) * f, 0.0);
      std::vector<char> skip(f, 0);
      std::vector<double> zx(f, 0.0), zy(f, 0.0);
      auto G = [&](int a1, int a2) -> double {
        double pv = 0.0;
        for (int bcol = 0; bcol < nb; ++bcol)
          pv += B[static_cast<size_t>(bcol) * nU + F[a1]] * B[static_cast<size_t>(bcol) * nU + F[a2]];
        return (a1 == a2 ? 1.0 : 0.0) - pv;
      };
      for (int j = 0; j < f; ++j) {
        double d = G(j, j);
        for (int q = 0; q < j; ++q) if (!skip[q]) d -= L[j * f + q] * L[j * f + q];
        if (d <= 1e-10) { skip[j] = 1; continue; }
        double ljj = std::sqrt(d);
        L[j * f + j] = ljj;
        for (int i2 = j + 1; i2 < f; ++i2) {
          double v = G(i2, j);
          for (int q = 0; q < j; ++q) if (!skip[q]) v -= L[i2 * f + q] * L[j * f + q];
          L[i2 * f + j] = v / ljj;
        }
        double ax = ex[F[j]], ay = ey[F[j]];
        for (int q = 0; q < j; ++q) {
          if (skip[q]) continue;
          ax -= L[j * f + q] * zx[q];
          ay -= L[j * f + q] * zy[q];
        }
        zx[j] = ax / ljj;
        zy[j] = ay / ljj;
        exx -= zx[j] * zx[j];
        eyy -= zy[j] * zy[j];
        exy -= zx[j] * zy[j];
      }
    }
    if (exx <= kVarTol * tx || eyy <= kVarTol * ty) return 0.0;
    return clip_r(exy / std::sqrt(exx * eyy));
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
