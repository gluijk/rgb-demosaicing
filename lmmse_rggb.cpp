// LMMSE direccional para mosaico RGGB.
// L. Zhang y X. Wu, "Color demosaicking via directional linear minimum
// mean square-error estimation", IEEE Trans. Image Processing, 2005.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

inline double srgb_to_linear(double c) {
  return (c <= 0.04045) ? c / 12.92 : std::pow((c + 0.055) / 1.055, 2.4);
}

inline double linear_to_srgb(double c) {
  return (c <= 0.0031308) ? 12.92 * c : 1.055 * std::pow(c, 1.0 / 2.4) - 0.055;
}

// Color CFA RGGB: 0 = R, 1 = G, 2 = B.
inline int cfa_color(int r, int c) { return (r & 1) + (c & 1); }

// Reflexión sin repetir el borde: conserva la paridad del patrón Bayer.
inline int mirror(int i, int n) {
  const int period = 2 * (n - 1);
  i %= period;
  if (i < 0) i += period;
  return (i < n) ? i : period - i;
}

struct Estimate { double value, error; };

// Estimación LMMSE en una dirección. d: diferencia G-R / G-B observada,
// s: la misma suavizada, step: paso de la dirección.
inline Estimate lmmse_1d(const double* d, const double* s, int step) {
  const int M = 4;                       // ventana de 2M+1 muestras
  const int N = 2 * M + 1;

  double mean = 0.0;
  for (int i = -M; i <= M; ++i) mean += s[i * step];
  mean /= N;

  double var_x = 0.0, var_v = 0.0;
  for (int i = -M; i <= M; ++i) {
    const double a = s[i * step] - mean;
    const double b = d[i * step] - s[i * step];
    var_x += a * a;
    var_v += b * b;
  }
  var_x = var_x / N + 1e-10;
  var_v = var_v / N + 1e-10;

  const double gain = var_x / (var_x + var_v);
  return { s[0] + gain * (d[0] - s[0]), gain * var_v };
}

} // namespace


// raw:       mosaico en sRGB, valores en [0, 1].
// clip:      recorta la salida a [0, 1].
// sigma:     sin uso; se mantiene por compatibilidad de la llamada.
// linearize: true = interpola en RGB lineal y vuelve a codificar.
// [[Rcpp::export]]
NumericVector lmmse_rggb_cpp(
    NumericMatrix raw,
    bool clip = true,
    double sigma = 0.05,
    bool linearize = false) {

  (void) sigma;

  const int rows = raw.nrow();
  const int cols = raw.ncol();

  if (rows < 7 || cols < 7) {
    stop("La matriz RGGB debe tener al menos 7x7 píxeles.");
  }

  // Imagen ampliada por reflexión para interpolar también los bordes.
  const int pad = 16;                    // par: mantiene R en (0,0)
  const int h = rows + 2 * pad;
  const int w = cols + 2 * pad;
  const int n = h * w;

  std::vector<double> x(n);

  for (int c = 0; c < cols; ++c) {
    for (int r = 0; r < rows; ++r) {
      const double v = raw(r, c);
      if (!std::isfinite(v) || v < 0.0 || v > 1.0) {
        stop("Los valores de entrada deben ser finitos y estar entre 0 y 1.");
      }
    }
  }

  for (int r = 0; r < h; ++r) {
    for (int c = 0; c < w; ++c) {
      const double v = raw(mirror(r - pad, rows), mirror(c - pad, cols));
      x[r * w + c] = linearize ? srgb_to_linear(v) : v;
    }
  }

  // 1. Diferencias G-R (filas/columnas con R) o G-B en ambas direcciones.
  std::vector<double> dh(n, 0.0), dv(n, 0.0);

  auto difference = [&](int k, int step) {
    const double other = 0.5 * (x[k - step] + x[k + step]) +
      0.25 * (2.0 * x[k] - x[k - 2 * step] - x[k + 2 * step]);
    return other;
  };

  for (int r = 2; r < h - 2; ++r) {
    for (int c = 2; c < w - 2; ++c) {
      const int k = r * w + c;
      const double eh = difference(k, 1);
      const double ev = difference(k, w);
      if (cfa_color(r, c) == 1) {        // G nativo, R/B estimado
        dh[k] = x[k] - eh;
        dv[k] = x[k] - ev;
      } else {                           // R/B nativo, G estimado
        dh[k] = eh - x[k];
        dv[k] = ev - x[k];
      }
    }
  }

  // 2. Suavizado gaussiano de 9 coeficientes a lo largo de cada dirección.
  const double f[9] = {4, 9, 15, 23, 26, 23, 15, 9, 4};
  std::vector<double> sh(n, 0.0), sv(n, 0.0);

  for (int r = 6; r < h - 6; ++r) {
    for (int c = 6; c < w - 6; ++c) {
      const int k = r * w + c;
      double a = 0.0, b = 0.0;
      for (int i = -4; i <= 4; ++i) {
        a += f[i + 4] * dh[k + i];
        b += f[i + 4] * dv[k + i * w];
      }
      sh[k] = a / 128.0;
      sv[k] = b / 128.0;
    }
  }

  std::vector<double> rgb[3];
  for (int ch = 0; ch < 3; ++ch) rgb[ch].assign(n, 0.0);
  std::vector<double>& G = rgb[1];

  for (int r = 0; r < h; ++r)
    for (int c = 0; c < w; ++c)
      rgb[cfa_color(r, c)][r * w + c] = x[r * w + c];

  // 3. LMMSE en cada dirección y fusión según el error: verde en R y B.
  for (int r = 10; r < h - 10; ++r) {
    for (int c = 10 + (r & 1); c < w - 10; c += 2) {
      const int k = r * w + c;
      const Estimate eh = lmmse_1d(&dh[k], &sh[k], 1);
      const Estimate ev = lmmse_1d(&dv[k], &sv[k], w);
      const double delta =
        (ev.error * eh.value + eh.error * ev.value) / (eh.error + ev.error);
      G[k] = x[k] + delta;
    }
  }

  // 4. R en posiciones B y B en posiciones R (vecinos diagonales).
  for (int r = 12; r < h - 12; ++r) {
    for (int c = 12 + (r & 1); c < w - 12; c += 2) {
      const int k = r * w + c;
      std::vector<double>& X = rgb[2 - cfa_color(r, c)];
      const int nb[4] = {k - w - 1, k - w + 1, k + w - 1, k + w + 1};
      double sum = 0.0;
      for (int j : nb) sum += G[j] - X[j];
      X[k] = G[k] - 0.25 * sum;
    }
  }

  // 5. R y B en posiciones verdes (vecinos cardinales).
  for (int r = 14; r < h - 14; ++r) {
    for (int c = 14 + ((r + 1) & 1); c < w - 14; c += 2) {
      const int k = r * w + c;
      const int nb[4] = {k - w, k - 1, k + 1, k + w};
      for (int ch = 0; ch <= 2; ch += 2) {
        double sum = 0.0;
        for (int j : nb) sum += G[j] - rgb[ch][j];
        rgb[ch][k] = G[k] - 0.25 * sum;
      }
    }
  }

  NumericVector out(rows * cols * 3);

  for (int c = 0; c < cols; ++c) {
    for (int r = 0; r < rows; ++r) {
      const int k = (r + pad) * w + (c + pad);
      for (int ch = 0; ch < 3; ++ch) {
        double v = rgb[ch][k];
        if (linearize) v = linear_to_srgb(v);
        if (clip) v = std::min(1.0, std::max(0.0, v));
        out[r + rows * c + rows * cols * ch] = v;
      }
    }
  }

  out.attr("dim") = Dimension(rows, cols, 3);
  return out;
}
