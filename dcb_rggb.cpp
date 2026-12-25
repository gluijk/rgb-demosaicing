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
NumericVector dcb_rggb_cpp(NumericMatrix raw, int iterations = 2, bool clip = true) {
  const int rows = raw.nrow();
  const int cols = raw.ncol();
  const int n = rows * cols;

  if (rows < 5 || cols < 5) {
    stop("La matriz RGGB debe tener al menos 5x5 píxeles.");
  }
  if (iterations < 0) {
    stop("`iterations` debe ser >= 0.");
  }

  std::vector<double> R(n, 0.0), G(n, 0.0), B(n, 0.0);
  std::vector<double> dRG(n, 0.0), dBG(n, 0.0);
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
      double gH = 0.5 * (raw(r, c - 1) + raw(r, c + 1));
      double gV = 0.5 * (raw(r - 1, c) + raw(r + 1, c));
      double dH = std::fabs(raw(r, c - 1) - raw(r, c + 1)) +
                  std::fabs(2.0 * raw(r, c) - raw(r, c - 2) - raw(r, c + 2));
      double dV = std::fabs(raw(r - 1, c) - raw(r + 1, c)) +
                  std::fabs(2.0 * raw(r, c) - raw(r - 2, c) - raw(r + 2, c));
      double wH = 1.0 / (1.0 + dH);
      double wV = 1.0 / (1.0 + dV);
      G[idx(r, c)] = (wH * gH + wV * gV) / (wH + wV + 1e-12);
    }
  }

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      int k = idx(r, c);
      if ((r & 1) == 0 && (c & 1) == 0)      dRG[k] = R[k] - G[k];
      else if ((r & 1) == 1 && (c & 1) == 1) dBG[k] = B[k] - G[k];
    }
  }

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) == 0) continue;
      int k = idx(r, c);
      if ((r & 1) == 0) {
        dRG[k] = 0.5 * (dRG[idx(r, c - 1)] + dRG[idx(r, c + 1)]);
        dBG[k] = 0.5 * (dBG[idx(r - 1, c)] + dBG[idx(r + 1, c)]);
      } else {
        dBG[k] = 0.5 * (dBG[idx(r, c - 1)] + dBG[idx(r, c + 1)]);
        dRG[k] = 0.5 * (dRG[idx(r - 1, c)] + dRG[idx(r + 1, c)]);
      }
      R[k] = G[k] + dRG[k];
      B[k] = G[k] + dBG[k];
    }
  }

  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) != 0) continue;
      int k = idx(r, c);
      int kUL = idx(r - 1, c - 1), kUR = idx(r - 1, c + 1);
      int kDL = idx(r + 1, c - 1), kDR = idx(r + 1, c + 1);
      if ((r & 1) == 1) {
        dRG[k] = 0.25 * (dRG[kUL] + dRG[kUR] + dRG[kDL] + dRG[kDR]);
        R[k] = G[k] + dRG[k];
      } else {
        dBG[k] = 0.25 * (dBG[kUL] + dBG[kUR] + dBG[kDL] + dBG[kDR]);
        B[k] = G[k] + dBG[k];
      }
    }
  }

  for (int it = 0; it < iterations; ++it) {
    std::vector<double> dRG_next = dRG, dBG_next = dBG;
    for (int c = 2; c < cols - 2; ++c) {
      for (int r = 2; r < rows - 2; ++r) {
        int k = idx(r, c);
        double wL = 1.0 / (1.0 + std::fabs(G[k] - G[idx(r, c - 1)]));
        double wR = 1.0 / (1.0 + std::fabs(G[k] - G[idx(r, c + 1)]));
        double wU = 1.0 / (1.0 + std::fabs(G[k] - G[idx(r - 1, c)]));
        double wD = 1.0 / (1.0 + std::fabs(G[k] - G[idx(r + 1, c)]));
        double wSum = wL + wR + wU + wD + 1e-12;

        dRG_next[k] = (wL * dRG[idx(r, c - 1)] + wR * dRG[idx(r, c + 1)] +
                       wU * dRG[idx(r - 1, c)] + wD * dRG[idx(r + 1, c)]) / wSum;
        dBG_next[k] = (wL * dBG[idx(r, c - 1)] + wR * dBG[idx(r, c + 1)] +
                       wU * dBG[idx(r - 1, c)] + wD * dBG[idx(r + 1, c)]) / wSum;
      }
    }
    dRG.swap(dRG_next);
    dBG.swap(dBG_next);

    for (int c = 2; c < cols - 2; ++c) {
      for (int r = 2; r < rows - 2; ++r) {
        int k = idx(r, c);
        if ((r & 1) == 0 && (c & 1) == 0)      { R[k] = raw(r, c); G[k] = R[k] - dRG[k]; B[k] = G[k] + dBG[k]; }
        else if ((r & 1) == 1 && (c & 1) == 1) { B[k] = raw(r, c); G[k] = B[k] - dBG[k]; R[k] = G[k] + dRG[k]; }
        else                                   { G[k] = raw(r, c); R[k] = G[k] + dRG[k]; B[k] = G[k] + dBG[k]; }
      }
    }
  }

  return pack_rgb_array(rows, cols, R, G, B, clip);
}
