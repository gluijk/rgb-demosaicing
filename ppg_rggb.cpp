#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

inline double clamp01(double v, bool clip) {
  if (!clip) return v;
  return (v < 0.0) ? 0.0 : ((v > 1.0) ? 1.0 : v);
}

inline NumericVector pack_rgb_array(int rows, int cols,
                                    const std::vector<double>& R,
                                    const std::vector<double>& G,
                                    const std::vector<double>& B,
                                    bool clip) {
  const int n = rows * cols;
  NumericVector out(no_init(n * 3));
  for (int i = 0; i < n; ++i) {
    out[i]         = clamp01(R[i], clip);
    out[i + n]     = clamp01(G[i], clip);
    out[i + 2 * n] = clamp01(B[i], clip);
  }
  out.attr("dim") = Dimension(rows, cols, 3);
  return out;
}

} // namespace

// [[Rcpp::export]]
NumericVector ppg_rggb_cpp(NumericMatrix raw, bool clip = true) {
  const int rows = raw.nrow();
  const int cols = raw.ncol();
  const int n = rows * cols;

  if (rows < 5 || cols < 5) {
    stop("La matriz RGGB debe tener al menos 5x5 píxeles.");
  }

  std::vector<double> R(n, 0.0), G(n, 0.0), B(n, 0.0);
  auto idx = [rows](int r, int c) { return r + rows * c; };

  for (int c = 0; c < cols; ++c) {
    for (int r = 0; r < rows; ++r) {
      int k = idx(r, c);
      if ((r & 1) == 0 && (c & 1) == 0)      R[k] = raw(r, c);
      else if ((r & 1) == 1 && (c & 1) == 1) B[k] = raw(r, c);
      else                                   G[k] = raw(r, c);
    }
  }

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) != 0) continue;
      double c0 = raw(r, c);
      double gN = std::fabs(raw(r - 1, c) - raw(r + 1, c)) + std::fabs(c0 - raw(r - 2, c));
      double gS = std::fabs(raw(r + 1, c) - raw(r - 1, c)) + std::fabs(c0 - raw(r + 2, c));
      double gW = std::fabs(raw(r, c - 1) - raw(r, c + 1)) + std::fabs(c0 - raw(r, c - 2));
      double gE = std::fabs(raw(r, c + 1) - raw(r, c - 1)) + std::fabs(c0 - raw(r, c + 2));

      double gmin = gN;
      double val = (3.0 * raw(r - 1, c) + raw(r + 1, c) + 2.0 * (c0 - raw(r - 2, c))) * 0.25;

      if (gS < gmin) {
        gmin = gS;
        val = (3.0 * raw(r + 1, c) + raw(r - 1, c) + 2.0 * (c0 - raw(r + 2, c))) * 0.25;
      }
      if (gW < gmin) {
        gmin = gW;
        val = (3.0 * raw(r, c - 1) + raw(r, c + 1) + 2.0 * (c0 - raw(r, c - 2))) * 0.25;
      }
      if (gE < gmin) {
        val = (3.0 * raw(r, c + 1) + raw(r, c - 1) + 2.0 * (c0 - raw(r, c + 2))) * 0.25;
      }
      G[idx(r, c)] = val;
    }
  }

  auto hue_transit = [](double l1, double l2, double l3, double v1, double v3) {
    if ((l1 < l2 && l2 < l3) || (l1 > l2 && l2 > l3)) {
      return v1 + (v3 - v1) * (l2 - l1) / (l3 - l1 + 1e-12);
    }
    return 0.5 * (v1 + v3) + 0.5 * (l2 - 0.5 * (l1 + l3));
  };

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) == 0) continue;
      int k = idx(r, c);
      if ((r & 1) == 0) {
        R[k] = hue_transit(G[idx(r, c - 1)], G[k], G[idx(r, c + 1)], R[idx(r, c - 1)], R[idx(r, c + 1)]);
        B[k] = hue_transit(G[idx(r - 1, c)], G[k], G[idx(r + 1, c)], B[idx(r - 1, c)], B[idx(r + 1, c)]);
      } else {
        B[k] = hue_transit(G[idx(r, c - 1)], G[k], G[idx(r, c + 1)], B[idx(r, c - 1)], B[idx(r, c + 1)]);
        R[k] = hue_transit(G[idx(r - 1, c)], G[k], G[idx(r + 1, c)], R[idx(r - 1, c)], R[idx(r + 1, c)]);
      }
    }
  }

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) != 0) continue;
      int k = idx(r, c);
      int kUL = idx(r - 1, c - 1), kUR = idx(r - 1, c + 1);
      int kDL = idx(r + 1, c - 1), kDR = idx(r + 1, c + 1);

      if ((r & 1) == 1) {
        double gNE = std::fabs(R[kUR] - R[kDL]) + std::fabs(G[kUR] - G[k]) + std::fabs(G[kDL] - G[k]);
        double gNW = std::fabs(R[kUL] - R[kDR]) + std::fabs(G[kUL] - G[k]) + std::fabs(G[kDR] - G[k]);
        R[k] = (gNE < gNW)
          ? hue_transit(G[kUR], G[k], G[kDL], R[kUR], R[kDL])
          : hue_transit(G[kUL], G[k], G[kDR], R[kUL], R[kDR]);
      } else {
        double gNE = std::fabs(B[kUR] - B[kDL]) + std::fabs(G[kUR] - G[k]) + std::fabs(G[kDL] - G[k]);
        double gNW = std::fabs(B[kUL] - B[kDR]) + std::fabs(G[kUL] - G[k]) + std::fabs(G[kDR] - G[k]);
        B[k] = (gNE < gNW)
          ? hue_transit(G[kUR], G[k], G[kDL], B[kUR], B[kDL])
          : hue_transit(G[kUL], G[k], G[kDR], B[kUL], B[kDR]);
      }
    }
  }

  return pack_rgb_array(rows, cols, R, G, B, clip);
}
