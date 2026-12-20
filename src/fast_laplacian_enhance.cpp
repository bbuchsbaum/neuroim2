#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <RcppArmadillo.h>
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]

// Helper function to mirror index
inline int mirrorIndex(int i, int max_i) {
  if (i < 0) return -i - 1;
  if (i >= max_i) return 2*max_i - i - 1;
  return i;
}

// Get voxel value with mirroring
inline double getVolValue(const NumericVector &vol, int x, int y, int z,
                          int nx, int ny, int nz) {
  x = mirrorIndex(x, nx);
  y = mirrorIndex(y, ny);
  z = mirrorIndex(z, nz);
  return vol[x + nx*(y + ny*z)];
}

// Extract a patch on-demand
static void extract_patch(const NumericVector &vol, int nx, int ny, int nz,
                          int x, int y, int z, int half_p,
                          std::vector<double> &patch_out) {
  int ps = 2*half_p + 1;
  patch_out.resize(ps*ps*ps);
  int idx = 0;
  for (int zz = -half_p; zz <= half_p; zz++) {
    for (int yy = -half_p; yy <= half_p; yy++) {
      for (int xx = -half_p; xx <= half_p; xx++) {
        double val = getVolValue(vol, x+xx, y+yy, z+zz, nx, ny, nz);
        patch_out[idx++] = val;
      }
    }
  }
}

// Sigmoid mappings
inline double detail_map(double x, double a, double width) {
  return 2.0/(1.0+std::exp(-a*x*width))-1.0;
}
inline double base_map(double x, double a, double width) {
  return 1.0/(1.0+std::exp(-a*(x-0.5)*width));
}

// [[Rcpp::export]]
NumericVector fast_multilayer_laplacian_enhancement_masked(
    NumericVector img,
    LogicalVector mask,
    int k=2,
    int patch_size=3,
    int search_radius=2,
    double h=0.7,
    List mapping_params = R_NilValue,
    bool use_normalization_free=true
) {
  if (!img.hasAttribute("dim"))
    stop("img must have dim attribute");
  if (!mask.hasAttribute("dim"))
    stop("mask must have dim attribute");

  IntegerVector dims = img.attr("dim");
  if (dims.size() != 3) stop("img must be 3D");
  int nx = dims[0];
  int ny = dims[1];
  int nz = dims[2];
  int nvox = nx*ny*nz;

  IntegerVector mask_dims = mask.attr("dim");
  if (mask_dims.size()!=3 || mask_dims[0]!=nx || mask_dims[1]!=ny || mask_dims[2]!=nz)
    stop("mask dimensions must match img");

  if (patch_size % 2 == 0)
    stop("patch_size must be odd.");
  if (search_radius <=0)
    stop("search_radius must be positive.");

  double img_min = Rcpp::min(img);
  double img_max = Rcpp::max(img);
  double scale = img_max - img_min + 1e-15;
  NumericVector img_norm(nvox);
  for (int i=0; i<nvox; i++) {
    img_norm[i] = (img[i]-img_min)/scale;
  }

  // Create masked index mapping
  std::vector<int> masked_indices;
  masked_indices.reserve((size_t)nvox);
  for (int i=0; i<nvox; i++) {
    if (mask[i]) {
      masked_indices.push_back(i);
    }
  }
  int M = (int)masked_indices.size();
  if (M==0)
    stop("No voxels inside mask");

  // index_map: maps global idx -> masked idx
  std::vector<int> index_map(nvox, -1);
  for (int m=0; m<M; m++) {
    index_map[masked_indices[m]] = m;
  }

  double h_y = h*h;
  int half_p = (patch_size-1)/2;
  int half_s = search_radius;

  // Precompute offsets for search window
  std::vector<int> dx, dy, dz;
  dx.reserve((2*search_radius+1)*(2*search_radius+1)*(2*search_radius+1));
  dy.reserve(dx.capacity());
  dz.reserve(dx.capacity());

  for (int ddz=-half_s; ddz<=half_s; ddz++){
    for (int ddy=-half_s; ddy<=half_s; ddy++){
      for (int ddx=-half_s; ddx<=half_s; ddx++){
        dx.push_back(ddx); dy.push_back(ddy); dz.push_back(ddz);
      }
    }
  }
  int n_offsets = (int)dx.size();

  // Matrix-free evaluation (audit 2026-12-20, FILTER-12). The filter only
  // ever needs W_l %*% y and the row sums d_l of each level's kernel K_l,
  // where K_1 holds the patch weights k_ij > 1e-8 and K_l is the elementwise
  // square of K_{l-1} with entries <= 1e-15 dropped. Building the M x M
  // sparse matrices took about 37 KB per in-mask voxel. Here the weights are
  // recomputed from the patches in two passes over each voxel's search
  // window: the first accumulates d_l, the second W_l %*% y. Neighbours are
  // visited in increasing masked index, the order in which the sparse
  // products accumulated, and every threshold of the matrix version is kept.
  std::vector<double> center_patch, neigh_patch;
  center_patch.reserve((size_t)patch_size*patch_size*patch_size);
  neigh_patch.reserve(center_patch.size());

  // Calls fn(j_m, k_ij) for each in-mask neighbour j of masked voxel m whose
  // level-1 weight exceeds 1e-8, in increasing j.
  auto visit = [&](int m, auto&& fn) {
    const int i_global = masked_indices[m];
    const int z = i_global/(nx*ny);
    const int rest = i_global%(nx*ny);
    const int y = rest/nx;
    const int x = rest%nx;
    extract_patch(img_norm, nx, ny, nz, x, y, z, half_p, center_patch);

    for (int o=0; o<n_offsets; o++) {
      int xx = x+dx[o];
      int yy = y+dy[o];
      int zz = z+dz[o];
      if (xx<0 || xx>=nx || yy<0 || yy>=ny || zz<0 || zz>=nz)
        continue;
      int j_global = xx + nx*(yy+ny*zz);
      int j_m = index_map[j_global];
      if (j_m<0) continue; // not in mask

      double dist2=0.0;
      if (j_global!=i_global) {
        extract_patch(img_norm, nx, ny, nz, xx, yy, zz, half_p, neigh_patch);
        for (size_t pi=0; pi<center_patch.size(); pi++) {
          double diff = center_patch[pi]-neigh_patch[pi];
          dist2 += diff*diff;
        }
      }
      double kij = std::exp(-dist2/(h_y+1e-15));
      if (kij>1e-8) fn(j_m, kij);
    }
  };

  // Pass 1: row sums of every level.
  std::vector<arma::vec> D_list((size_t)k, arma::vec(M, arma::fill::zeros));
  for (int m=0; m<M; m++) {
    visit(m, [&](int, double kij) {
      double kl = kij;
      D_list[0][m] += kl;
      for (int level=1; level<k; level++) {
        kl = kl*kl;
        if (!(std::fabs(kl)>1e-15)) break;   // dropped from this level on
        D_list[(size_t)level][m] += kl;
      }
    });
    if ((m & 4095) == 0) Rcpp::checkUserInterrupt();
  }

  std::vector<double> alpha((size_t)k, 0.0);
  if (use_normalization_free)
    for (int level=0; level<k; level++) alpha[(size_t)level] = 1.0/arma::mean(D_list[(size_t)level]);

  arma::vec y_vec(M);
  for (int i=0; i<M; i++) {
    y_vec[i] = img_norm[masked_indices[i]];
  }

  // Pass 2: W_l %*% y. Normalisation-free W = alpha*(K - D) + I; otherwise
  // W = D^-1 K. An entry whose magnitude is <= 1e-15 is absent, as it was
  // from the sparse W.
  std::vector<arma::vec> WY((size_t)k, arma::vec(M, arma::fill::zeros));
  std::vector<double> acc((size_t)k);
  for (int m=0; m<M; m++) {
    std::fill(acc.begin(), acc.end(), 0.0);
    visit(m, [&](int j_m, double kij) {
      double kl = kij;
      for (int level=0; level<k; level++) {
        if (level>0) {
          kl = kl*kl;
          if (!(std::fabs(kl)>1e-15)) break;
        }
        const double dl = D_list[(size_t)level][m];
        double w;
        if (use_normalization_free) {
          w = kl;
          if (j_m==m) w -= dl;
          w *= alpha[(size_t)level];
          if (std::fabs(w)>1e-15) {
            if (j_m==m) w += 1.0;
          } else {
            if (j_m!=m) continue;
            w = 1.0;                       // the identity's diagonal alone
          }
        } else {
          w = kl/(dl+1e-15);
          if (!(std::fabs(w)>1e-15)) continue;
        }
        acc[(size_t)level] += w*y_vec[j_m];
      }
    });
    for (int level=0; level<k; level++) WY[(size_t)level][m] = acc[(size_t)level];
    if ((m & 4095) == 0) Rcpp::checkUserInterrupt();
  }

  {
    arma::vec base_layer = WY[0];

    std::vector<arma::vec> detail_layers;
    for (int level=1; level<k; level++) {
      arma::vec dl = (WY[(size_t)level] - WY[(size_t)level-1]);
      detail_layers.push_back(dl);
    }

    arma::vec high_pass_layer = (y_vec - WY[(size_t)k-1]);

    // Get mapping params
    auto get_map_params = [&](std::string name, double &a, double &width){
      if (mapping_params.containsElementNamed(name.c_str())) {
        List mp = mapping_params[name];
        a = as<double>(mp["a"]);
        width = as<double>(mp["width"]);
      } else {
        a=10; width=1;
      }
    };

    double a_base, w_base;
    get_map_params("base", a_base, w_base);

    std::vector<double> a_details(k);
    std::vector<double> w_details(k);
    for (int i=0; i<k; i++){
      std::string nm = (i<k-1) ? "detail"+std::to_string(i+1) : "detail"+std::to_string(k);
      double aa, ww;
      get_map_params(nm, aa, ww);
      a_details[i]=aa; w_details[i]=ww;
    }

    for (int i=0; i<M; i++) {
      base_layer[i] = base_map(base_layer[i], a_base, w_base);
    }

    for (int dl=0; dl<(int)detail_layers.size(); dl++) {
      double aa=a_details[dl];
      double ww=w_details[dl];
      for (int i=0; i<M; i++) {
        detail_layers[dl][i] = detail_map(detail_layers[dl][i], aa, ww);
      }
    }

    double a_high=a_details[k-1];
    double w_high=w_details[k-1];
    for (int i=0; i<M; i++){
      high_pass_layer[i] = detail_map(high_pass_layer[i], a_high, w_high);
    }

    // structure mask
    int p = patch_size*patch_size*patch_size;
    arma::vec d_vals_base = D_list[0];
    arma::vec m_vals(M);
    for (int i=0; i<M; i++) {
      double mm = 1.0 - (d_vals_base[i]/(double)p);
      if (mm<0) mm=0;
      if (mm>1) mm=1;
      m_vals[i]=mm;
    }

    // Blend layers
    arma::vec z_vec = base_layer;
    for (int dl=0; dl<(int)detail_layers.size(); dl++) {
      for (int i=0; i<M; i++) {
        z_vec[i] += m_vals[i]*detail_layers[dl][i];
      }
    }
    for (int i=0; i<M; i++) {
      z_vec[i] += m_vals[i]*high_pass_layer[i];
    }

    // Put result back into full volume
    NumericVector out(nvox);
    for (int i=0; i<nvox; i++){
      out[i]=img[i]; // default
    }
    for (int i=0; i<M; i++) {
      out[masked_indices[i]] = z_vec[i]*scale + img_min;
    }
    out.attr("dim") = dims;
    return out;
  }
}
