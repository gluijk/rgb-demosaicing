// Adapted from darktable src/iop/demosaicing/xtrans.c
// (Frank Markesteijn's algorithm / dcraw 9.20)
// License: GPL-3.0-or-later

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {

constexpr double ONE_THIRD = 1.0 / 3.0;
constexpr double HOMOGENEITY_EPS = 1e-10;

inline double sqr(double x) { return x * x; }

inline double clamp_val(double v, double lo, double hi) {
  return (v < lo) ? lo : ((v > hi) ? hi : v);
}

// Convert sRGB to linear RGB.
inline double srgb_to_linear(double c) {
  return (c <= 0.04045)
    ? c / 12.92
    : std::pow((c + 0.055) / 1.055, 2.4);
}

// Convert linear RGB to sRGB.
inline double linear_to_srgb(double c) {
  return (c <= 0.0031308)
    ? 12.92 * c
    : 1.055 * std::pow(c, 1.0 / 2.4) - 0.055;
}

inline double clamp01(double v, bool clip) {
  if (!clip) return v;
  return clamp_val(v, 0.0, 1.0);
}

inline NumericVector pack_rgb_array(int rows, int cols,
                                    const std::vector<double>& R,
                                    const std::vector<double>& G,
                                    const std::vector<double>& B,
                                    bool clip,
                                    bool linearize) {
  const int n = rows * cols;
  NumericVector out(no_init(n * 3));

  for (int i = 0; i < n; ++i) {
    const double r = linearize ? linear_to_srgb(R[i]) : R[i];
    const double g = linearize ? linear_to_srgb(G[i]) : G[i];
    const double b = linearize ? linear_to_srgb(B[i]) : B[i];

    out[i]         = clamp01(r, clip);
    out[i + n]     = clamp01(g, clip);
    out[i + 2 * n] = clamp01(b, clip);
  }

  out.attr("dim") = Dimension(rows, cols, 3);
  return out;
}

// 0 = R, 1 = G, 2 = B.
// Canonical 6x6 X-Trans pattern (20 G, 8 R, 8 B).
constexpr int XTRANS_CFA[6][6] = {
  {1, 2, 1, 1, 0, 1},
  {0, 1, 0, 2, 1, 2},
  {1, 2, 1, 1, 0, 1},
  {1, 0, 1, 1, 2, 1},
  {2, 1, 2, 0, 1, 0},
  {1, 0, 1, 1, 2, 1}
};

constexpr bool valid_xtrans_cfa(const int (&m)[6][6]) {
  int cnt[3] = {0, 0, 0};

  for (int r = 0; r < 6; ++r) {
    int row_mask = 0, col_mask = 0;

    for (int c = 0; c < 6; ++c) {
      int ch = m[r][c];
      if (ch < 0 || ch > 2) return false;

      ++cnt[ch];
      row_mask |= (1 << ch);

      int cch = m[c][r];
      if (cch < 0 || cch > 2) return false;

      col_mask |= (1 << cch);
    }

    if (row_mask != 0b111 || col_mask != 0b111) return false;
  }

  return cnt[0] == 8 && cnt[1] == 20 && cnt[2] == 8;
}

static_assert(valid_xtrans_cfa(XTRANS_CFA),
              "XTRANS_CFA debe tener 20 G, 8 R, 8 B y los 3 canales por fila/columna.");

inline int cfa_at(int r, int c) {
  int mr = r % 6;
  int mc = c % 6;

  if (mr < 0) mr += 6;
  if (mc < 0) mc += 6;

  return XTRANS_CFA[mr][mc];
}

inline int translate_mirror(int n, int size) {
  return (n >= size) ? (2 * size - n - 2) : std::abs(n);
}

inline const int* hexmap(int row, int col, const int allhex[3][3][8]) {
  const int irow = (row + 600) % 3;
  const int icol = (col + 600) % 3;
  return allhex[irow][icol];
}

} // namespace

// [[Rcpp::export]]
NumericVector markesteijn_xtrans_cpp(NumericMatrix raw,
                                     int passes = 3,
                                     bool clip = true,
                                     bool linearize = false) {
  const int height = raw.nrow();
  const int width  = raw.ncol();

  if (height < 6 || width < 6) {
    stop("La matriz X-Trans debe tener al menos 6x6 píxeles.");
  }

  if (passes != 1 && passes != 3) {
    stop("`passes` debe ser 1 o 3.");
  }

  const int pad_tile = (passes == 1) ? 12 : 17;
  const int ndir = (passes > 1) ? 8 : 4;

  const int ph = height + 2 * pad_tile;
  const int pw = width + 2 * pad_tile;
  const int pn = ph * pw;

  // Internal row-major indexing.
  auto p_idx = [pw](int r, int c) { return r * pw + c; };

  static const int orth[12] = {
    1, 0, 0, 1, -1, 0, 0, -1, 1, 0, 0, 1
  };

  static const int patt[2][16] = {
    { 0, 1, 0, -1, 2, 0, -1, 0, 1, 1, 1, -1, 0, 0, 0, 0 },
    { 0, 1, 0, -2, 1, 0, -2, 0, 1, 1, -2, -2, 1, -1, -1, 1 }
  };

  const int dir[4] = { 1, pw, pw + 1, pw - 1 };

  int allhex[3][3][8];
  int sgrow = 0, sgcol = 0;

  // Map green hexagons around non-green pixels and vice versa.
  for (int row = 0; row < 3; ++row) {
    for (int col = 0; col < 3; ++col) {
      int ng = 0;

      for (int d = 0; d < 10; d += 2) {
        const int g = (cfa_at(row, col) == 1) ? 1 : 0;

        if (cfa_at(row + orth[d], col + orth[d + 2]) == 1) {
          ng = 0;
        } else {
          ++ng;
        }

        if (ng == 4) {
          sgrow = row;
          sgcol = col;
        }

        if (ng == g + 1) {
          for (int c = 0; c < 8; ++c) {
            const int v = orth[d] * patt[g][c * 2]
                        + orth[d + 1] * patt[g][c * 2 + 1];

            const int h = orth[d + 2] * patt[g][c * 2]
                        + orth[d + 3] * patt[g][c * 2 + 1];

            allhex[row][col][c ^ (g * 2 & d)] = h + v * pw;
          }
        }
      }
    }
  }

  // Buffers: rgb[d][pn * 3], with three interleaved channels per pixel.
  std::vector<double> rgb(static_cast<size_t>(ndir) * pn * 3, 0.0);

  auto px = [&](int d, int idx) -> double* {
    return &rgb[(static_cast<size_t>(d) * pn + idx) * 3];
  };

  // 1. Copy input with mirrored/interpolated borders.
  // Optionally convert input sRGB samples to linear RGB.
  for (int row = -pad_tile; row < height + pad_tile; ++row) {
    for (int col = -pad_tile; col < width + pad_tile; ++col) {
      const int pr = row + pad_tile;
      const int pc = col + pad_tile;

      double* p = px(0, p_idx(pr, pc));
      const int f = cfa_at(row, col);

      if (row >= 0 && row < height && col >= 0 && col < width) {
        const double value = std::max(0.0, raw(row, col));
        p[f] = linearize ? srgb_to_linear(value) : value;
      } else {
        const int cy = translate_mirror(row, height);
        const int cx = translate_mirror(col, width);

        if (f == cfa_at(cy, cx)) {
          const double value = std::max(0.0, raw(cy, cx));
          p[f] = linearize ? srgb_to_linear(value) : value;
        } else {
          double sum = 0.0;
          int count = 0;

          for (int y = row - 1; y <= row + 1; ++y) {
            for (int x = col - 1; x <= col + 1; ++x) {
              const int yy = translate_mirror(y, height);
              const int xx = translate_mirror(x, width);

              if (cfa_at(yy, xx) == f) {
                const double value = std::max(0.0, raw(yy, xx));
                sum += linearize ? srgb_to_linear(value) : value;
                ++count;
              }
            }
          }

          p[f] = (count > 0) ? (sum / count) : 0.0;
        }
      }
    }
  }

  // Duplicate rgb[0] into rgb[1..3].
  const size_t plane_elems = static_cast<size_t>(pn) * 3;

  for (int d = 1; d <= 3; ++d) {
    std::copy_n(rgb.data(), plane_elems,
                rgb.data() + static_cast<size_t>(d) * plane_elems);
  }

  // 2. gmin and gmax for R/B or B/R pairs.
  std::vector<double> gmin(pn, 0.0), gmax(pn, 0.0);

  const int PAD_G1_G3 = 3;

  for (int row = -pad_tile + PAD_G1_G3;
       row < height + pad_tile - PAD_G1_G3; ++row) {

    double mn = std::numeric_limits<double>::max();
    double mx = 0.0;

    for (int col = -pad_tile + PAD_G1_G3;
         col < width + pad_tile - PAD_G1_G3; ++col) {

      if (cfa_at(row, col) == 1) {
        mn = std::numeric_limits<double>::max();
        mx = 0.0;
        continue;
      }

      const int pr = row + pad_tile;
      const int pc = col + pad_tile;

      if (mx == 0.0) {
        const double* base = px(0, p_idx(pr, pc));
        const int* hex = hexmap(row, col, allhex);

        for (int c = 0; c < 6; ++c) {
          const double val = base[hex[c] * 3 + 1];

          if (mn > val) mn = val;
          if (mx < val) mx = val;
        }
      }

      const int k = p_idx(pr, pc);

      gmin[k] = mn;
      gmax[k] = mx;

      int mod_r = (row - sgrow) % 3;
      if (mod_r < 0) mod_r += 3;

      switch (mod_r) {
        case 1:
          if (row < height + pad_tile - 4) {
            ++row;
            --col;
          }
          break;

        case 2:
          mn = std::numeric_limits<double>::max();
          mx = 0.0;

          if ((col += 2) < width + pad_tile - 4 && row > -pad_tile + 3) {
            --row;
          }
          break;

        default:
          break;
      }
    }
  }

  // 3. Initial green interpolation in four directions.
  const int PAD_G_INTERP = 3;

  for (int row = -pad_tile + PAD_G_INTERP;
       row < height + pad_tile - PAD_G_INTERP; ++row) {

    for (int col = -pad_tile + PAD_G_INTERP;
         col < width + pad_tile - PAD_G_INTERP; ++col) {

      const int f = cfa_at(row, col);
      if (f == 1) continue;

      const int pr = row + pad_tile;
      const int pc = col + pad_tile;
      const int k = p_idx(pr, pc);

      const double* pix = px(0, k);
      const int* hex = hexmap(row, col, allhex);

      double color[4];

      color[0] = 0.6796875 * (pix[hex[1] * 3 + 1] + pix[hex[0] * 3 + 1])
               - 0.1796875 * (pix[2 * hex[1] * 3 + 1] + pix[2 * hex[0] * 3 + 1]);

      color[1] = 0.87109375 * pix[hex[3] * 3 + 1]
               + pix[hex[2] * 3 + 1] * 0.13
               + 0.359375 * (pix[f] - pix[-hex[2] * 3 + f]);

      for (int c = 0; c < 2; ++c) {
        const int h = hex[4 + c];

        color[2 + c] = 0.640625 * pix[h * 3 + 1]
                     + 0.359375 * pix[-2 * h * 3 + 1]
                     + 0.12890625 * (2.0 * pix[f]
                     - pix[3 * h * 3 + f]
                     - pix[-3 * h * 3 + f]);
      }

      int mod_r = (row - sgrow) % 3;
      const int flip = (mod_r == 0) ? 1 : 0;

      for (int c = 0; c < 4; ++c) {
        px(c ^ flip, k)[1] = clamp_val(color[c], gmin[k], gmax[k]);
      }
    }
  }

  // 4. Multi-pass loop (one or three passes).
  int d_offset = 0;

  for (int pass = 0; pass < passes; ++pass) {
    if (pass == 1) {
      std::copy_n(rgb.data(), 4 * plane_elems,
                  rgb.data() + 4 * plane_elems);

      d_offset = 4;
    }

    // 4a. Green recalculation (only for passes > 1).
    if (pass > 0) {
      const int PAD_G_RECALC = 6;

      for (int row = -pad_tile + PAD_G_RECALC;
           row < height + pad_tile - PAD_G_RECALC; ++row) {

        for (int col = -pad_tile + PAD_G_RECALC;
             col < width + pad_tile - PAD_G_RECALC; ++col) {

          const int f = cfa_at(row, col);
          if (f == 1) continue;

          const int pr = row + pad_tile;
          const int pc = col + pad_tile;
          const int k = p_idx(pr, pc);

          const int* hex = hexmap(row, col, allhex);
          const int flip = (((row - sgrow) % 3) == 0) ? 1 : 0;

          for (int d = 3; d < 6; ++d) {
            double* rfx = px(d_offset + ((d - 2) ^ flip), k);

            const double val = rfx[-2 * hex[d] * 3 + 1]
                             + 2.0 * rfx[hex[d] * 3 + 1]
                             - rfx[-2 * hex[d] * 3 + f]
                             - 2.0 * rfx[hex[d] * 3 + f]
                             + 3.0 * rfx[f];

            rfx[1] = clamp_val(val * ONE_THIRD, gmin[k], gmax[k]);
          }
        }
      }
    }

    // 4b. R and B at isolated green pixels.
    const int pad_rb_g = (passes == 1) ? 6 : 5;

    int r_start = -pad_tile + pad_rb_g;
    while (((r_start - sgrow) % 3 + 3) % 3 != 0) ++r_start;

    int c_start = -pad_tile + pad_rb_g;
    while (((c_start - sgcol) % 3 + 3) % 3 != 0) ++c_start;

    for (int row = r_start;
         row < height + pad_tile - pad_rb_g; row += 3) {

      for (int col = c_start;
           col < width + pad_tile - pad_rb_g; col += 3) {

        const int pr = row + pad_tile;
        const int pc = col + pad_tile;
        const int k = p_idx(pr, pc);

        int h = cfa_at(row, col + 1);

        double diff[6] = { 0.0 };
        double color[2][6] = { { 0.0 } };

        int out_d = 0;

        for (int i = 1, d = 0; d < 6; ++d, i ^= pw ^ 1, h ^= 2) {
          for (int c = 0; c < 2; ++c, h ^= 2) {
            const double* rfx = px(d_offset + out_d, k);
            const int step = i << c;

            const double g = 2.0 * rfx[1]
                           - rfx[step * 3 + 1]
                           - rfx[-step * 3 + 1];

            color[h != 0][d] = g
                             + rfx[step * 3 + h]
                             + rfx[-step * 3 + h];

            if (d > 1) {
              diff[d] += sqr(rfx[step * 3 + 1] - rfx[-step * 3 + 1]
                             - rfx[step * 3 + h] + rfx[-step * 3 + h])
                       + sqr(g);
            }
          }

          if (d < 2 || (d & 1)) {
            const int d_out = d - ((d > 1) && (diff[d - 1] < diff[d]) ? 1 : 0);

            double* rfx = px(d_offset + out_d, k);

            rfx[0] = color[0][d_out] * 0.5;
            rfx[2] = color[1][d_out] * 0.5;

            ++out_d;
          }
        }
      }
    }

    // 4c. R at B pixels and B at R pixels.
    const int pad_rb_br = (passes == 1) ? 6 : 5;

    for (int row = -pad_tile + pad_rb_br;
         row < height + pad_tile - pad_rb_br; ++row) {

      for (int col = -pad_tile + pad_rb_br;
           col < width + pad_tile - pad_rb_br; ++col) {

        const int f = 2 - cfa_at(row, col);
        if (f == 1) continue;

        const int pr = row + pad_tile;
        const int pc = col + pad_tile;
        const int k = p_idx(pr, pc);

        const int c_step = (((row - sgrow) % 3) != 0) ? pw : 1;
        const int h_step = 3 * (c_step ^ pw ^ 1);

        for (int d = 0; d < 4; ++d) {
          double* rfx = px(d_offset + d, k);

          const bool use_c = (d > 1) || ((d ^ c_step) & 1) ||
            ((std::fabs(rfx[1] - rfx[c_step * 3 + 1])
              + std::fabs(rfx[1] - rfx[-c_step * 3 + 1])) <
             2.0 * (std::fabs(rfx[1] - rfx[h_step * 3 + 1])
                    + std::fabs(rfx[1] - rfx[-h_step * 3 + 1])));

          const int i = use_c ? c_step : h_step;

          rfx[f] = (rfx[i * 3 + f] + rfx[-i * 3 + f] + 2.0 * rfx[1]
                    - rfx[i * 3 + 1] - rfx[-i * 3 + 1]) * 0.5;
        }
      }
    }

    // 4d. R and B in 2x2 green blocks.
    const int pad_g22 = (passes == 1) ? 8 : 4;

    for (int row = -pad_tile + pad_g22;
         row < height + pad_tile - pad_g22; ++row) {

      if (((row - sgrow) % 3) == 0) continue;

      for (int col = -pad_tile + pad_g22;
           col < width + pad_tile - pad_g22; ++col) {

        if (((col - sgcol) % 3) == 0) continue;

        const int pr = row + pad_tile;
        const int pc = col + pad_tile;
        const int k = p_idx(pr, pc);

        const int* hex = hexmap(row, col, allhex);

        for (int d = 0, n = 0; d < ndir; d += 2, ++n) {
          double* rfx = px(d_offset + n, k);

          if (hex[d] + hex[d + 1]) {
            const double g = 3.0 * rfx[1]
                           - 2.0 * rfx[hex[d] * 3 + 1]
                           - rfx[hex[d + 1] * 3 + 1];

            for (int ch = 0; ch < 4; ch += 2) {
              rfx[ch] = (g + 2.0 * rfx[hex[d] * 3 + ch]
                         + rfx[hex[d + 1] * 3 + ch]) * ONE_THIRD;
            }
          } else {
            const double g = 2.0 * rfx[1]
                           - rfx[hex[d] * 3 + 1]
                           - rfx[hex[d + 1] * 3 + 1];

            for (int ch = 0; ch < 4; ch += 2) {
              rfx[ch] = (g + rfx[hex[d] * 3 + ch]
                         + rfx[hex[d + 1] * 3 + ch]) * 0.5;
            }
          }
        }
      }
    }
  } // End multi-pass.

  // 5. YPbPr BT.2020 conversion and second derivatives.
  std::vector<double> drv(static_cast<size_t>(ndir) * pn, 0.0);
  std::vector<double> y0(pn, 0.0), y1(pn, 0.0), y2(pn, 0.0);

  const int pad_yuv = (passes == 1) ? 8 : 13;
  const int pad_drv = (passes == 1) ? 9 : 14;

  for (int d = 0; d < ndir; ++d) {
    for (int pr = pad_yuv; pr < ph - pad_yuv; ++pr) {
      for (int pc = pad_yuv; pc < pw - pad_yuv; ++pc) {
        const int k = p_idx(pr, pc);
        const double* rx = px(d, k);

        const double y = 0.2627 * rx[0] + 0.6780 * rx[1] + 0.0593 * rx[2];

        y0[k] = y;
        y1[k] = (rx[2] - y) * 0.56433;
        y2[k] = (rx[0] - y) * 0.67815;
      }
    }

    const int f = dir[d & 3];

    for (int pr = pad_drv; pr < ph - pad_drv; ++pr) {
      for (int pc = pad_drv; pc < pw - pad_drv; ++pc) {
        const int k = p_idx(pr, pc);

        drv[static_cast<size_t>(d) * pn + k] =
            sqr(2.0 * y0[k] - y0[k + f] - y0[k - f]) +
            sqr(2.0 * y1[k] - y1[k + f] - y1[k - f]) +
            sqr(2.0 * y2[k] - y2[k + f] - y2[k - f]);
      }
    }
  }

  // 6. 3x3 homogeneity maps.
  std::vector<uint8_t> homo(static_cast<size_t>(ndir) * pn, 0);

  const int pad_homo = (passes == 1) ? 10 : 15;

  for (int pr = pad_homo; pr < ph - pad_homo; ++pr) {
    for (int pc = pad_homo; pc < pw - pad_homo; ++pc) {
      const int k = p_idx(pr, pc);

      double tr = std::numeric_limits<double>::max();

      for (int d = 0; d < ndir; ++d) {
        tr = std::min(tr, drv[static_cast<size_t>(d) * pn + k]);
      }

      tr = std::max(8.0 * tr, HOMOGENEITY_EPS);

      for (int d = 0; d < ndir; ++d) {
        uint8_t cnt = 0;

        const double* dd = &drv[static_cast<size_t>(d) * pn];

        for (int v = -1; v <= 1; ++v) {
          for (int h = -1; h <= 1; ++h) {
            if (dd[k + v * pw + h] <= tr) ++cnt;
          }
        }

        homo[static_cast<size_t>(d) * pn + k] = cnt;
      }
    }
  }

  // 7. 5x5 homogeneity sum and final averaging.
  const int n = height * width;

  std::vector<double> R(n, 0.0), G(n, 0.0), B(n, 0.0);

  for (int row = 0; row < height; ++row) {
    const int pr = row + pad_tile;

    for (int col = 0; col < width; ++col) {
      const int pc = col + pad_tile;
      const int k = p_idx(pr, pc);

      int hm[8] = { 0 };
      int maxval = 0;

      for (int d = 0; d < ndir; ++d) {
        int sum5 = 0;

        const uint8_t* hd = &homo[static_cast<size_t>(d) * pn];

        for (int v = -2; v <= 2; ++v) {
          for (int h = -2; h <= 2; ++h) {
            sum5 += hd[k + v * pw + h];
          }
        }

        hm[d] = sum5;

        if (sum5 > maxval) maxval = sum5;
      }

      maxval -= (maxval >> 3);

      for (int d = 0; d < ndir - 4; ++d) {
        if (hm[d] < hm[d + 4]) {
          hm[d] = 0;
        } else if (hm[d] > hm[d + 4]) {
          hm[d + 4] = 0;
        }
      }

      double avgR = 0.0, avgG = 0.0, avgB = 0.0;
      int cnt = 0;

      for (int d = 0; d < ndir; ++d) {
        if (hm[d] >= maxval) {
          const double* rx = px(d, k);

          avgR += rx[0];
          avgG += rx[1];
          avgB += rx[2];

          ++cnt;
        }
      }

      const int out_k = row + height * col;

      if (cnt > 0) {
        R[out_k] = std::max(0.0, avgR / cnt);
        G[out_k] = std::max(0.0, avgG / cnt);
        B[out_k] = std::max(0.0, avgB / cnt);
      }
    }
  }

  return pack_rgb_array(height, width, R, G, B, clip, linearize);
}