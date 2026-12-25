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
NumericVector vng_rggb_cpp(NumericMatrix raw, bool clip = true) {
  const int rows = raw.nrow();
  const int cols = raw.ncol();
  const int n = rows * cols;

  if (rows < 5 || cols < 5) {
    stop("La matriz RGGB debe tener al menos 5x5 píxeles.");
  }

  std::vector<double> R(n, 0.0), G(n, 0.0), B(n, 0.0);
  std::vector<double> dRG(n, 0.0), dBG(n, 0.0);
  auto idx = [rows](int r, int c) { return r + rows * c; };

  // 1. Carga del patrón RGGB: (0,0) = R, (1,1) = B, resto = G
  for (int c = 0; c < cols; ++c) {
    for (int r = 0; r < rows; ++r) {
      int k = idx(r, c);
      if ((r & 1) == 0 && (c & 1) == 0)      R[k] = raw(r, c);
      else if ((r & 1) == 1 && (c & 1) == 1) B[k] = raw(r, c);
      else                                   G[k] = raw(r, c);
    }
  }

  // 8 direcciones: N, E, S, W, NE, SE, SW, NW
  const int dr[8] = {-1, 0, 1, 0, -1, 1, 1, -1};
  const int dc[8] = {0, 1, 0, -1, 1, 1, -1, -1};

  // 2. Interpolación VNG solo de G en sitios R y B (sin mezclar canales cruzados)
  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) != 0) continue;
      int k = idx(r, c);
      double v0 = raw(r, c);
      double g[8];

      for (int d = 0; d < 8; ++d) {
        int r1 = r + dr[d], c1 = c + dc[d];
        int r2 = r + 2 * dr[d], c2 = c + 2 * dc[d];
        int rp = r - dr[d], cp = c - dc[d];
        g[d] = std::fabs(raw(r1, c1) - raw(rp, cp)) +
               std::fabs(v0 - raw(r2, c2)) +
               0.5 * std::fabs(raw(r1, c1) - raw(r2, c2));
      }

      double gmin = *std::min_element(g, g + 8);
      double gmax = *std::max_element(g, g + 8);
      // Umbral más estricto que el anterior para no lavar crominancias suaves
      double th = gmin + 0.35 * (gmax - gmin);

      double sum_g = 0.0;
      double sum_w = 0.0;

      for (int d = 0; d < 8; ++d) {
        if (g[d] <= th) {
          int rn = r + dr[d], cn = c + dc[d];
          double gn = ((rn ^ cn) & 1) == 1
            ? raw(rn, cn)
            : 0.25 * (raw(rn - 1, cn) + raw(rn + 1, cn) +
                      raw(rn, cn - 1) + raw(rn, cn + 1));
          double w = 1.0 / (1.0 + g[d]);
          sum_g += w * gn;
          sum_w += w;
        }
      }

      if (sum_w > 0.0) {
        G[k] = sum_g / sum_w;
      } else {
        G[k] = 0.25 * (raw(r - 1, c) + raw(r + 1, c) + raw(r, c - 1) + raw(r, c + 1));
      }
    }
  }

  // 3. Diferencias cromáticas iniciales en sitios con medición nativa
  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      int k = idx(r, c);
      if ((r & 1) == 0 && (c & 1) == 0)      dRG[k] = R[k] - G[k];
      else if ((r & 1) == 1 && (c & 1) == 1) dBG[k] = B[k] - G[k];
    }
  }

  // 4. Propagación de dRG y dBG a sitios G guiada por similitud en G
  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) == 0) continue;
      int k = idx(r, c);
      double gk = G[k];

      if ((r & 1) == 0) {
        // Fila R-G-R-G: R en izquierda/derecha, B en arriba/abajo
        int kL = idx(r, c - 1), kR = idx(r, c + 1);
        double wL = 1.0 / (1.0 + std::fabs(G[kL] - gk));
        double wR = 1.0 / (1.0 + std::fabs(G[kR] - gk));
        dRG[k] = (wL * dRG[kL] + wR * dRG[kR]) / (wL + wR + 1e-12);

        int kU = idx(r - 1, c), kD = idx(r + 1, c);
        double wU = 1.0 / (1.0 + std::fabs(G[kU] - gk));
        double wD = 1.0 / (1.0 + std::fabs(G[kD] - gk));
        dBG[k] = (wU * dBG[kU] + wD * dBG[kD]) / (wU + wD + 1e-12);
      } else {
        // Fila G-B-G-B: B en izquierda/derecha, R en arriba/abajo
        int kL = idx(r, c - 1), kR = idx(r, c + 1);
        double wL = 1.0 / (1.0 + std::fabs(G[kL] - gk));
        double wR = 1.0 / (1.0 + std::fabs(G[kR] - gk));
        dBG[k] = (wL * dBG[kL] + wR * dBG[kR]) / (wL + wR + 1e-12);

        int kU = idx(r - 1, c), kD = idx(r + 1, c);
        double wU = 1.0 / (1.0 + std::fabs(G[kU] - gk));
        double wD = 1.0 / (1.0 + std::fabs(G[kD] - gk));
        dRG[k] = (wU * dRG[kU] + wD * dRG[kD]) / (wU + wD + 1e-12);
      }
    }
  }

  // 5. Propagación diagonal de diferencias (R en sitios B y B en sitios R)
  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      if (((r ^ c) & 1) != 0) continue;
      int k = idx(r, c);
      int kUL = idx(r - 1, c - 1), kUR = idx(r - 1, c + 1);
      int kDL = idx(r + 1, c - 1), kDR = idx(r + 1, c + 1);

      double wUL = 1.0 / (1.0 + std::fabs(G[kUL] - G[k]));
      double wUR = 1.0 / (1.0 + std::fabs(G[kUR] - G[k]));
      double wDL = 1.0 / (1.0 + std::fabs(G[kDL] - G[k]));
      double wDR = 1.0 / (1.0 + std::fabs(G[kDR] - G[k]));
      double wSum = wUL + wUR + wDL + wDR + 1e-12;

      if ((r & 1) == 1) {
        dRG[k] = (wUL * dRG[kUL] + wUR * dRG[kUR] + wDL * dRG[kDL] + wDR * dRG[kDR]) / wSum;
      } else {
        dBG[k] = (wUL * dBG[kUL] + wUR * dBG[kUR] + wDL * dBG[kDL] + wDR * dBG[kDR]) / wSum;
      }
    }
  }

  // 6. Reconstrucción y re-anclaje estricto al canal nativo del sensor
  for (int c = 2; c < cols - 2; ++c) {
    for (int r = 2; r < rows - 2; ++r) {
      int k = idx(r, c);
      double v0 = raw(r, c);
      if ((r & 1) == 0 && (c & 1) == 0) {
        R[k] = v0;
        B[k] = G[k] + dBG[k];
      } else if ((r & 1) == 1 && (c & 1) == 1) {
        B[k] = v0;
        R[k] = G[k] + dRG[k];
      } else {
        G[k] = v0;
        R[k] = G[k] + dRG[k];
        B[k] = G[k] + dBG[k];
      }
    }
  }

  return pack_rgb_array(rows, cols, R, G, B, clip);
}
