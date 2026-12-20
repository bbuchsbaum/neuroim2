// [[Rcpp::depends(Rcpp)]]
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <Rcpp.h>
#include <cmath>
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif
#include <climits>
#include "indexFuns.h"
using namespace Rcpp;

// Exported functions (outside namespace)
// [[Rcpp::export]]
NumericMatrix indexToGridCpp(IntegerVector idx, IntegerVector array_dim) {
    return indexfuns::indexToGridCpp_impl(idx, array_dim);
}

// [[Rcpp::export]]
IntegerVector gridToIndex3DCpp(IntegerVector array_dim, NumericMatrix voxmat) {
    return indexfuns::gridToIndex3DCpp_impl(array_dim, voxmat);
}

// [[Rcpp::export]]
NumericVector gridToIndexCpp(IntegerVector array_dim, IntegerMatrix voxmat) {
    return indexfuns::gridToIndexCpp_impl(array_dim, voxmat);
}

// [[Rcpp::export]]
NumericVector exgridToIndex4DCpp(IntegerVector array_dim, IntegerVector iind, IntegerVector jind,
                                IntegerVector kind, IntegerVector mind) {
    return indexfuns::exgridToIndex4DCpp_impl(array_dim, iind, jind, kind, mind);
}

// [[Rcpp::export]]
NumericVector box_nbhd(NumericVector arr, IntegerVector dims, int x, int y, int z, 
                      int window, NumericVector out, int slicedim) {
    return indexfuns::box_nbhd_impl(arr, dims, x, y, z, window, out, slicedim);
}

// [[Rcpp::export]]
NumericVector gaussian_weights(int window, double sigma, NumericVector spacing) {
    return indexfuns::gaussian_weights_impl(window, sigma, spacing);
}

// [[Rcpp::export]]
NumericVector gaussian_blur_cpp(NumericVector arr, IntegerVector mask_idx, int window,
                              double sigma, NumericVector spacing, bool normalize = true) {
    return indexfuns::gaussian_blur_cpp_impl(arr, mask_idx, window, sigma, spacing, normalize);
}

// [[Rcpp::export]]
NumericVector box_blur(NumericVector arr, IntegerVector mask_idx, int window) {
    return indexfuns::box_blur_impl(arr, mask_idx, window);
}

// [[Rcpp::export]]
NumericMatrix local_sphere(int vx, int vy, int vz, double radius, 
                         NumericVector spacing, IntegerVector dim) {
    return indexfuns::local_sphere_impl(vx, vy, vz, radius, spacing, dim);
}

// Implementation namespace
namespace indexfuns {

    NumericMatrix indexToGridCpp_impl(IntegerVector idx, IntegerVector array_dim) {
        int rank = array_dim.size();
        int N = idx.size();
        NumericMatrix omat(idx.size(), array_dim.size());

        // Number of elements in the array; int64 for the same reason as
        // `denom` below.
        int64_t total = 1;
        for (int j = 0; j < rank; j++) {
            total *= (int64_t) array_dim(j);
        }

        for(int i = 0; i < N; i++) {
            // Validate here so that no caller can skip it. The decode below
            // wraps modulo the dimensions, so an index past the end would
            // come back as the coordinates of some other, valid voxel; and
            // NA_INTEGER is INT_MIN, on which `idx - 1` is signed overflow.
            const int v = idx(i);
            if (v == NA_INTEGER) {
                stop("linear index %d is NA", i + 1);
            }
            if (v < 1 || (int64_t) v > total) {
                stop("linear index out of bounds: element %d is %d, valid range is 1 to %.0f",
                     i + 1, v, (double) total);
            }
            int wh1 = v-1;
            // Written straight into the result: an IntegerVector per index
            // made this 10x slower than arrayInd() (audit 2026-12-20,
            // SPACES-14).
            omat(i, 0) = 1 + wh1 % array_dim(0);
            if (rank >= 2) {
                // int64: the running product of dimensions overflows int for
                // volumes past ~2^31 voxels, and once it wraps to 0 the division
                // below raises SIGFPE and kills the session.
                int64_t denom = 1;
                for (int j = 1; j < rank; j++) {
                    denom = denom * (int64_t) array_dim(j-1);
                    int64_t nextd1 = (int64_t) wh1 / denom;
                    omat(i, j) = (int)(1 + nextd1 % (int64_t) array_dim(j));
                }
            }
        }
        return omat;
    }

    // Linear index of each (x, y, z) row, or NA_INTEGER for a row that does
    // not name a voxel of the array. The caller turns NA into an error.
    //
    // Each coordinate is truncated toward zero on its own, as R's array
    // indexing does, and only then range-checked. The previous version
    // truncated the *sum*, so a fractional y or z leaked into x, and it had
    // no range check, so x = dim + 1 came back as x = 1 of the next row.
    IntegerVector gridToIndex3DCpp_impl(IntegerVector array_dim, NumericMatrix voxmat) {
        const int64_t d0 = array_dim[0];
        const int64_t d1 = array_dim[1];
        const int64_t d2 = array_dim[2];
        const int n = voxmat.nrow();
        IntegerVector out = IntegerVector(n);

        // A coordinate within 1e-4 of an integer is snapped to it before it
        // is truncated (see .gridToIndex3D() for why). Done here rather than
        // in R, where it took three full-size temporaries (SPACES-14). NaN
        // fails the comparison and is left alone.
        auto snap = [](double v) {
            const double r = std::nearbyint(v);
            return std::fabs(v - r) < 1e-4 ? r : v;
        };
        for (int i=0; i < n; i++) {
            const double x = snap(voxmat(i,0));
            const double y = snap(voxmat(i,1));
            const double z = snap(voxmat(i,2));
            // Written so that NA/NaN fail the test. The upper bound is
            // `< dim + 1` because 7.9 on a 7-voxel axis truncates to 7.
            const bool inside = x >= 1 && x < (double) (d0 + 1) &&
                                y >= 1 && y < (double) (d1 + 1) &&
                                z >= 1 && z < (double) (d2 + 1);
            if (!inside) {
                out[i] = NA_INTEGER;
                continue;
            }
            const int64_t lin = ((int64_t) z - 1) * d0 * d1 + ((int64_t) y - 1) * d0 + (int64_t) x;
            out[i] = lin > (int64_t) INT_MAX ? NA_INTEGER : (int) lin;
        }
        return out;
    }

    NumericVector gridToIndexCpp_impl(IntegerVector array_dim, IntegerMatrix voxmat) {
        int ndim = array_dim.size();
        std::vector<int64_t> multipliers(ndim);
        multipliers[0] = 1;
        for (int i = 1; i < ndim; ++i) {
            multipliers[i] = multipliers[i - 1] * static_cast<int64_t>(array_dim[i - 1]);
        }

        int64_t nvox = voxmat.nrow();
        NumericVector out(nvox);

        for (int64_t i = 0; i < nvox; ++i) {
            int64_t ind = 0;
            for (int j = 0; j < ndim; ++j) {
                ind += (static_cast<int64_t>(voxmat(i, j)) - 1) * multipliers[j];
            }
            out[i] = static_cast<double>(ind + 1);
        }
        return out;
    }

    NumericVector exgridToIndex4DCpp_impl(IntegerVector array_dim, IntegerVector iind,
                                        IntegerVector jind, IntegerVector kind, IntegerVector mind) {
        int64_t X = array_dim[0];
        int64_t Y = array_dim[1];
        int64_t Z = array_dim[2];

        int64_t m1 = 1;
        int64_t m2 = X;
        int64_t m3 = X * Y;
        int64_t m4 = X * Y * Z;

        int64_t nels = static_cast<int64_t>(iind.size()) * jind.size() * kind.size() * mind.size();
        NumericVector out(nels);

        int64_t count = 0;
        for (int64_t m = 0; m < mind.size(); ++m) {
            int64_t m_offset = (mind[m] - 1) * m4;
            for (int64_t k = 0; k < kind.size(); ++k) {
                int64_t km_offset = m_offset + (kind[k] - 1) * m3;
                for (int64_t j = 0; j < jind.size(); ++j) {
                    int64_t jkm_offset = km_offset + (jind[j] - 1) * m2;
                    for (int64_t i = 0; i < iind.size(); ++i) {
                        int64_t ind = jkm_offset + (iind[i] - 1) * m1;
                        out[count++] = static_cast<double>(ind + 1);
                    }
                }
            }
        }
        return out;
    }

    NumericVector box_nbhd_impl(NumericVector arr, IntegerVector dims, int x, int y, int z, 
                               int window, NumericVector out, int slicedim) {
        int ind = 0;
        for (int k = z-window; k <= z+window; k++) {
            for (int j = y-window; j <= y+window; j++) {
                for (int i = x-window; i <= x+window; i++) {
                    if (i >= 0 && i < dims[0] && j >= 0 && j < dims[1] && k >= 0 && k < dims[2]) {
                        out[ind] = arr[i + j*dims[0] + k*slicedim];
                    } else {
                        out[ind] = 0;
                    }
                    ind++;
                }
            }
        }
        return out;
    }

    NumericVector gaussian_weights_impl(int window, double sigma, NumericVector spacing) {
        if (window < 0) stop("gaussian_weights: 'window' must be non-negative");
        // sz^3 in int wrapped negative past window 644, and NumericVector of a
        // negative length crashed the session.
        const R_xlen_t sz = 2 * (R_xlen_t) window + 1;
        if (sz > 2642245L || sz * sz > R_XLEN_T_MAX / sz)
            stop("gaussian_weights: 'window' is too large");
        NumericVector out(sz*sz*sz);
        double denom = 2.0 * sigma * sigma;
        R_xlen_t ind = 0;

        // The three-axis product is divided by its own total below, so the
        // per-axis sqrt(2*pi*sigma) constant this used to carry cancelled
        // exactly -- but its cube overflowed to Inf above sigma ~1e203, and
        // Inf/Inf made every weight NaN. It is simply not formed.
        for (int k = -window; k <= window; k++) {
            for (int j = -window; j <= window; j++) {
                for (int i = -window; i <= window; i++) {
                    out[ind] = std::exp(-std::pow(i * spacing[0],2)/denom) *
                               std::exp(-std::pow(j * spacing[1],2)/denom) *
                               std::exp(-std::pow(k * spacing[2],2)/denom);
                    ind++;
                }
            }
        }

        double tot = std::accumulate(out.begin(), out.end(), 0.0);
        return out/tot;
    }

    NumericVector gaussian_blur_cpp_impl(NumericVector arr, IntegerVector mask_idx, int window,
                                       double sigma, NumericVector spacing, bool normalize) {
        SEXP dim_attr = arr.attr("dim");
        if (Rf_isNull(dim_attr) || Rf_xlength(dim_attr) < 3)
            stop("gaussian_blur_cpp: 'arr' must have a 3-D dim attribute");
        IntegerVector dims = dim_attr;
        if (spacing.size() < 3) stop("gaussian_blur_cpp: 'spacing' must have 3 elements");
        R_xlen_t n = arr.length();
        NumericVector out = NumericVector(n);

        NumericVector wts = gaussian_weights(window, sigma, spacing);
        NumericMatrix cds = indexToGridCpp(mask_idx, dims);
        int dim0 = dims[0], dim1 = dims[1], dim2 = dims[2];
        R_xlen_t slicedim = (R_xlen_t) dim0 * dim1;

        // Membership lookup so the convolution can be insulated to the mask:
        // out-of-mask neighbours are skipped entirely (their values are never
        // read), making out-of-mask NaN/Inf irrelevant, and the kernel is
        // renormalised by the in-mask weight so edge voxels are not biased.
        //
        // The bounds check is not decoration: gaussian_blur() does not require
        // mask and volume to have the same dimensions, so an oversized mask
        // reached this write with an index past the end of the volume and
        // segfaulted.
        std::vector<char> in_mask(n, 0);
        for (R_xlen_t i = 0; i < mask_idx.length(); i++) {
            R_xlen_t v = (R_xlen_t) mask_idx[i] - 1;
            if (v < 0 || v >= n) stop("gaussian_blur_cpp: 'mask_idx' out of bounds");
            in_mask[v] = 1;
        }

        for (R_xlen_t m = 0; m < mask_idx.length(); m++) {
            int cx = cds(m, 0) - 1;
            int cy = cds(m, 1) - 1;
            int cz = cds(m, 2) - 1;

            double acc = 0.0;
            double wsum = 0.0;
            R_xlen_t ind = 0;
            for (int k = cz - window; k <= cz + window; k++) {
                for (int j = cy - window; j <= cy + window; j++) {
                    for (int i = cx - window; i <= cx + window; i++) {
                        double w = wts[ind];
                        ind++;
                        if (i < 0 || i >= dim0 || j < 0 || j >= dim1 ||
                            k < 0 || k >= dim2) {
                            continue;  // out of bounds: zero-pad (legacy) / skip
                        }
                        R_xlen_t nb = i + (R_xlen_t)j * dim0 + (R_xlen_t)k * slicedim;
                        if (normalize) {
                            if (!in_mask[nb]) continue;  // never read out-of-mask
                            acc += w * arr[nb];
                            wsum += w;
                        } else {
                            acc += w * arr[nb];          // legacy: full kernel
                        }
                    }
                }
            }

            if (normalize) {
                // The centre voxel is always in-mask, so wsum > 0.
                out[mask_idx[m] - 1] = (wsum > 0.0) ? (acc / wsum) : 0.0;
            } else {
                out[mask_idx[m] - 1] = acc;
            }
        }

        out.attr("dim") = dims;
        return out;
    }

    // Sum of `in` over the window [i - w, i + w] along one axis of a 3-D
    // array, clipped to the array. Summed directly, not as a running sum, so a
    // non-finite value affects only the windows that contain it.
    static void box_sum_axis(const std::vector<double>& in, std::vector<double>& out,
                             const int d[3], int axis, int w) {
        const R_xlen_t stride[3] = {1, (R_xlen_t) d[0], (R_xlen_t) d[0] * d[1]};
        const int len = d[axis];
        if (w > len - 1) w = len - 1;
        const int a1 = (axis == 0) ? 1 : 0;
        const int a2 = (axis == 2) ? 1 : 2;
        const R_xlen_t st = stride[axis];
        for (int p = 0; p < d[a2]; p++) {
            for (int q = 0; q < d[a1]; q++) {
                const R_xlen_t base = (R_xlen_t) p * stride[a2] + (R_xlen_t) q * stride[a1];
                for (int i = 0; i < len; i++) {
                    const int lo = (i - w < 0) ? 0 : i - w;
                    const int hi = (i + w > len - 1) ? len - 1 : i + w;
                    double acc = 0.0;
                    for (int j = lo; j <= hi; j++) acc += in[base + j * st];
                    out[base + i * st] = acc;
                }
            }
        }
    }

    // Box mean over the in-image, in-mask voxels of the (2w+1)^3 box around
    // each in-mask voxel; 0 outside the mask. Out-of-mask values are never
    // read. Until the 2026-12-20 audit (FILTER-1) this was a zero-padded box
    // sum divided by (2w+1)^3, which pulled every mean toward zero within w
    // voxels of a face or of an out-of-mask voxel.
    NumericVector box_blur_impl(NumericVector arr, IntegerVector mask_idx, int window) {
        SEXP dim_attr = arr.attr("dim");
        if (Rf_isNull(dim_attr) || Rf_xlength(dim_attr) != 3)
            stop("box_blur: 'arr' must have a 3-D dim attribute");
        IntegerVector dims = dim_attr;
        if (window == NA_INTEGER || window < 0)
            stop("box_blur: 'window' must be a non-negative integer");
        const int d[3] = {dims[0], dims[1], dims[2]};
        const R_xlen_t n = arr.length();
        if (d[0] < 0 || d[1] < 0 || d[2] < 0 || (R_xlen_t) d[0] * d[1] * d[2] != n)
            stop("box_blur: 'arr' length does not match its dim attribute");

        NumericVector out(n);
        out.attr("dim") = dims;
        if (mask_idx.length() == 0 || n == 0) return out;

        std::vector<double> s(n, 0.0), c(n, 0.0);
        for (R_xlen_t i = 0; i < mask_idx.length(); i++) {
            const int v = mask_idx[i];
            if (v == NA_INTEGER || v < 1 || (R_xlen_t) v > n)
                stop("box_blur: 'mask_idx' out of bounds");
            s[v - 1] = arr[v - 1];
            c[v - 1] = 1.0;
        }

        std::vector<double> tmp(n);
        for (int axis = 0; axis < 3; axis++) {
            box_sum_axis(s, tmp, d, axis, window);
            s.swap(tmp);
            box_sum_axis(c, tmp, d, axis, window);
            c.swap(tmp);
        }

        // The centre voxel is in the mask, so every count is at least 1.
        for (R_xlen_t i = 0; i < mask_idx.length(); i++) {
            const R_xlen_t v = mask_idx[i] - 1;
            out[v] = s[v] / c[v];
        }
        return out;
    }

    NumericMatrix local_sphere_impl(int vx, int vy, int vz, double radius, 
                                  NumericVector spacing, IntegerVector dim) {
        std::vector<double> xs, ys, zs;
        int window = ceil(radius/min(spacing));
        
        for(int i = -window; i <= window; i++) {
            for(int j = -window; j <= window; j++) {
                for(int k = -window; k <= window; k++) {
                    double dist = sqrt(pow(i*spacing[0],2) + 
                                     pow(j*spacing[1],2) + 
                                     pow(k*spacing[2],2));
                    if(dist <= radius) {
                        int newx = vx + i;
                        int newy = vy + j;
                        int newz = vz + k;
                        if(newx >= 0 && newx < dim[0] &&
                           newy >= 0 && newy < dim[1] &&
                           newz >= 0 && newz < dim[2]) {
                            xs.push_back(newx);
                            ys.push_back(newy);
                            zs.push_back(newz);
                        }
                    }
                }
            }
        }
        
        NumericMatrix out(xs.size(), 3);
        for(size_t i = 0; i < xs.size(); i++) {
            out(i,0) = xs[i];
            out(i,1) = ys[i];
            out(i,2) = zs[i];
        }
        return out;
    }

    int coord3d_to_index(int x, int y, int z, int dx, int dy, int dz, int slicedim) {
        return (slicedim * z) + (y * dx) + x;
    }

    int coord4d_to_index(int x, int y, int z, int t, int dim_x, int dim_y, int dim_z, int dim_t) {
        if (x < 0 || x >= dim_x || y < 0 || y >= dim_y || z < 0 || z >= dim_z || t < 0 || t >= dim_t) {
            return -1;
        }
        return x + dim_x * (y + dim_y * (z + dim_z * t));
    }

} // end namespace indexfuns
