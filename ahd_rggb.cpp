#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

// ChatGPT version

using namespace Rcpp;

namespace {

// sRGB inverse transfer function.
inline double srgb_to_linear(double c) {
    return (c <= 0.04045)
        ? c / 12.92
        : std::pow((c + 0.055) / 1.055, 2.4);
}

// Linear to sRGB transfer function.
inline double linear_to_srgb(double c) {
    return (c <= 0.0031308)
        ? 12.92 * c
        : 1.055 * std::pow(c, 1.0 / 2.4) - 0.055;
}

// CIELAB helper function.
inline double lab_f(double t) {
    constexpr double delta = 6.0 / 29.0;

    return (t > delta * delta * delta)
        ? std::cbrt(t)
        : t / (3.0 * delta * delta) + 4.0 / 29.0;
}

// Convert RGB to CIELAB (D65).
// If input_is_linear is true, RGB is already linear.
inline void rgb_to_lab(
    double R, double G, double B,
    double& L, double& a, double& b,
    bool input_is_linear
) {
    if (!input_is_linear) {
        R = srgb_to_linear(R);
        G = srgb_to_linear(G);
        B = srgb_to_linear(B);
    }

    const double X =
        (0.4124564 * R + 0.3575761 * G + 0.1804375 * B) / 0.95047;

    const double Y =
        0.2126729 * R + 0.7151522 * G + 0.0721750 * B;

    const double Z =
        (0.0193339 * R + 0.1191920 * G + 0.9503041 * B) / 1.08883;

    const double fx = lab_f(X);
    const double fy = lab_f(Y);
    const double fz = lab_f(Z);

    L = 116.0 * fy - 16.0;
    a = 500.0 * (fx - fy);
    b = 200.0 * (fy - fz);
}

inline double median9(std::array<double, 9>& x) {
    std::nth_element(x.begin(), x.begin() + 4, x.end());
    return x[4];
}

inline double clamp01(double x) {
    return std::max(0.0, std::min(1.0, x));
}

inline double chroma_difference(
    double a1, double b1,
    double a2, double b2
) {
    const double da = a1 - a2;
    const double db = b1 - b2;

    return std::sqrt(da * da + db * db);
}

} // anonymous namespace


// [[Rcpp::export]]
NumericVector ahd_rggb_cpp(
    NumericMatrix raw,
    bool clip = true,
    bool linearize = false
) {
    const int rows = raw.nrow();
    const int cols = raw.ncol();
    const int n = rows * cols;

    if (rows < 13 || cols < 13) {
        stop("Image dimensions must be at least 13 x 13.");
    }

    const auto idx = [rows](int r, int c) {
        return r + rows * c;
    };

    // Prepare input samples.
    // When linearize is true, all subsequent processing is performed
    // in linear RGB space.
    std::vector<double> input(n);

    for (int c = 0; c < cols; ++c) {
        for (int r = 0; r < rows; ++r) {
            const double v = raw(r, c);
            input[idx(r, c)] = linearize
                ? srgb_to_linear(v)
                : v;
        }
    }

    // Horizontal and vertical RGB candidates.
    std::vector<double> RH(n, 0.0), GH(n, 0.0), BH(n, 0.0);
    std::vector<double> RV(n, 0.0), GV(n, 0.0), BV(n, 0.0);

    // Initialise known CFA samples.
    // RGGB:
    // R G
    // G B
    for (int c = 0; c < cols; ++c) {
        for (int r = 0; r < rows; ++r) {
            const int i = idx(r, c);
            const double v = input[i];

            if ((r & 1) == 0 && (c & 1) == 0) {
                RH[i] = RV[i] = v;
            }
            else if ((r & 1) == 1 && (c & 1) == 1) {
                BH[i] = BV[i] = v;
            }
            else {
                GH[i] = GV[i] = v;
            }
        }
    }

    // Directional green interpolation at red and blue CFA sites.
    for (int c = 2; c < cols - 2; ++c) {
        for (int r = 2; r < rows - 2; ++r) {

            // Only red and blue CFA sites.
            if ((r & 1) != (c & 1)) {
                continue;
            }

            const double v = input[idx(r, c)];
            const int i = idx(r, c);

            GH[i] =
                0.5 * (input[idx(r, c - 1)] + input[idx(r, c + 1)]) +
                0.25 * (2.0 * v - input[idx(r, c - 2)] - input[idx(r, c + 2)]);

            GV[i] =
                0.5 * (input[idx(r - 1, c)] + input[idx(r + 1, c)]) +
                0.25 * (2.0 * v - input[idx(r - 2, c)] - input[idx(r + 2, c)]);
        }
    }

    // Complete the missing colour channels in each candidate.
    auto interpolate_candidate = [&](
        std::vector<double>& R,
        std::vector<double>& G,
        std::vector<double>& B
    ) {
        for (int c = 2; c < cols - 2; ++c) {
            for (int r = 2; r < rows - 2; ++r) {

                const int i = idx(r, c);

                const bool red =
                    ((r & 1) == 0 && (c & 1) == 0);

                const bool blue =
                    ((r & 1) == 1 && (c & 1) == 1);

                if (red) {
                    // B-G difference from diagonal blue samples.
                    const double d =
                        0.25 * (
                            input[idx(r - 1, c - 1)] - G[idx(r - 1, c - 1)] +
                            input[idx(r - 1, c + 1)] - G[idx(r - 1, c + 1)] +
                            input[idx(r + 1, c - 1)] - G[idx(r + 1, c - 1)] +
                            input[idx(r + 1, c + 1)] - G[idx(r + 1, c + 1)]
                        );

                    B[i] = G[i] + d;
                }
                else if (blue) {
                    // R-G difference from diagonal red samples.
                    const double d =
                        0.25 * (
                            input[idx(r - 1, c - 1)] - G[idx(r - 1, c - 1)] +
                            input[idx(r - 1, c + 1)] - G[idx(r - 1, c + 1)] +
                            input[idx(r + 1, c - 1)] - G[idx(r + 1, c - 1)] +
                            input[idx(r + 1, c + 1)] - G[idx(r + 1, c + 1)]
                        );

                    R[i] = G[i] + d;
                }
                else {
                    // Green site on a red row.
                    if ((r & 1) == 0) {

                        R[i] = G[i] + 0.5 * (
                            input[idx(r, c - 1)] - G[idx(r, c - 1)] +
                            input[idx(r, c + 1)] - G[idx(r, c + 1)]
                        );

                        B[i] = G[i] + 0.5 * (
                            input[idx(r - 1, c)] - G[idx(r - 1, c)] +
                            input[idx(r + 1, c)] - G[idx(r + 1, c)]
                        );
                    }
                    // Green site on a blue row.
                    else {

                        R[i] = G[i] + 0.5 * (
                            input[idx(r - 1, c)] - G[idx(r - 1, c)] +
                            input[idx(r + 1, c)] - G[idx(r + 1, c)]
                        );

                        B[i] = G[i] + 0.5 * (
                            input[idx(r, c - 1)] - G[idx(r, c - 1)] +
                            input[idx(r, c + 1)] - G[idx(r, c + 1)]
                        );
                    }
                }
            }
        }
    };

    interpolate_candidate(RH, GH, BH);
    interpolate_candidate(RV, GV, BV);

    // Convert both candidates to CIELAB.
    std::vector<double> LH(n, 0.0), aH(n, 0.0), bH(n, 0.0);
    std::vector<double> LV(n, 0.0), aV(n, 0.0), bV(n, 0.0);

    for (int c = 2; c < cols - 2; ++c) {
        for (int r = 2; r < rows - 2; ++r) {
            const int i = idx(r, c);

            rgb_to_lab(
                RH[i], GH[i], BH[i],
                LH[i], aH[i], bH[i],
                linearize
            );

            rgb_to_lab(
                RV[i], GV[i], BV[i],
                LV[i], aV[i], bV[i],
                linearize
            );
        }
    }

    // Homogeneity maps.
    std::vector<std::uint8_t> homH(n, 0);
    std::vector<std::uint8_t> homV(n, 0);

    for (int c = 3; c < cols - 3; ++c) {
        for (int r = 3; r < rows - 3; ++r) {

            const int i = idx(r, c);

            const int left  = idx(r, c - 1);
            const int right = idx(r, c + 1);
            const int up    = idx(r - 1, c);
            const int down  = idx(r + 1, c);

            const double LH_l = std::abs(LH[i] - LH[left]);
            const double LH_r = std::abs(LH[i] - LH[right]);
            const double LH_u = std::abs(LH[i] - LH[up]);
            const double LH_d = std::abs(LH[i] - LH[down]);

            const double LV_u = std::abs(LV[i] - LV[up]);
            const double LV_d = std::abs(LV[i] - LV[down]);

            const double CH_l = chroma_difference(
                aH[i], bH[i], aH[left], bH[left]
            );
            const double CH_r = chroma_difference(
                aH[i], bH[i], aH[right], bH[right]
            );
            const double CH_u = chroma_difference(
                aH[i], bH[i], aH[up], bH[up]
            );
            const double CH_d = chroma_difference(
                aH[i], bH[i], aH[down], bH[down]
            );

            const double CV_u = chroma_difference(
                aV[i], bV[i], aV[up], bV[up]
            );
            const double CV_d = chroma_difference(
                aV[i], bV[i], aV[down], bV[down]
            );

            const double epsL = std::min(
                std::max(LH_l, LH_r),
                std::max(LV_u, LV_d)
            );

            const double epsC = std::min(
                std::max(CH_l, CH_r),
                std::max(CV_u, CV_d)
            );

            const double hL[4] = {LH_l, LH_r, LH_u, LH_d};
            const double hC[4] = {CH_l, CH_r, CH_u, CH_d};

            const double vL[4] = {
                std::abs(LV[i] - LV[left]),
                std::abs(LV[i] - LV[right]),
                LV_u,
                LV_d
            };

            const double vC[4] = {
                chroma_difference(aV[i], bV[i], aV[left], bV[left]),
                chroma_difference(aV[i], bV[i], aV[right], bV[right]),
                CV_u,
                CV_d
            };

            for (int k = 0; k < 4; ++k) {
                if (hL[k] <= epsL && hC[k] <= epsC) {
                    ++homH[i];
                }

                if (vL[k] <= epsL && vC[k] <= epsC) {
                    ++homV[i];
                }
            }
        }
    }

    // Initialise output with the original CFA samples.
    // Missing channels remain zero outside the processed area.
    std::vector<double> R(n, 0.0), G(n, 0.0), B(n, 0.0);

    for (int c = 0; c < cols; ++c) {
        for (int r = 0; r < rows; ++r) {
            const int i = idx(r, c);
            const double v = input[i];

            if ((r & 1) == 0 && (c & 1) == 0) {
                R[i] = v;
            }
            else if ((r & 1) == 1 && (c & 1) == 1) {
                B[i] = v;
            }
            else {
                G[i] = v;
            }
        }
    }

    // Select the candidate with the highest 3x3 homogeneity score.
    // This region is one pixel wider than the median-filtering region.
    for (int c = 4; c < cols - 4; ++c) {
        for (int r = 4; r < rows - 4; ++r) {

            int scoreH = 0;
            int scoreV = 0;

            for (int dc = -1; dc <= 1; ++dc) {
                for (int dr = -1; dr <= 1; ++dr) {
                    const int j = idx(r + dr, c + dc);

                    scoreH += homH[j];
                    scoreV += homV[j];
                }
            }

            const int i = idx(r, c);

            if (scoreH > scoreV) {
                R[i] = RH[i];
                G[i] = GH[i];
                B[i] = BH[i];
            }
            else if (scoreV > scoreH) {
                R[i] = RV[i];
                G[i] = GV[i];
                B[i] = BV[i];
            }
            else {
                R[i] = 0.5 * (RH[i] + RV[i]);
                G[i] = 0.5 * (GH[i] + GV[i]);
                B[i] = 0.5 * (BH[i] + BV[i]);
            }

            // Restore the original CFA sample.
            if ((r & 1) == 0 && (c & 1) == 0) {
                R[i] = input[i];
            }
            else if ((r & 1) == 1 && (c & 1) == 1) {
                B[i] = input[i];
            }
            else {
                G[i] = input[i];
            }
        }
    }

    // Iterative non-linear artifact reduction.
    // Three iterations of median filtering on colour differences.
    //
    // The filter is restricted to pixels whose 3x3 neighbourhood
    // has already been reconstructed by the directional AHD stage.
    constexpr int iterations = 3;

    std::vector<double> RG(n), BG(n), GR(n), GB(n);
    std::vector<double> Rnew(n), Gnew(n), Bnew(n);

    for (int iter = 0; iter < iterations; ++iter) {

        // Calculate colour differences.
        for (int i = 0; i < n; ++i) {
            RG[i] = R[i] - G[i];
            BG[i] = B[i] - G[i];
            GR[i] = G[i] - R[i];
            GB[i] = G[i] - B[i];
        }

        Rnew = R;
        Gnew = G;
        Bnew = B;

        // Only process pixels with a fully reconstructed 3x3 neighbourhood.
        for (int c = 5; c < cols - 5; ++c) {
            for (int r = 5; r < rows - 5; ++r) {

                std::array<double, 9> vRG;
                std::array<double, 9> vBG;
                std::array<double, 9> vGR;
                std::array<double, 9> vGB;

                int k = 0;

                for (int dc = -1; dc <= 1; ++dc) {
                    for (int dr = -1; dr <= 1; ++dr) {
                        const int j = idx(r + dr, c + dc);

                        vRG[k] = RG[j];
                        vBG[k] = BG[j];
                        vGR[k] = GR[j];
                        vGB[k] = GB[j];

                        ++k;
                    }
                }

                const int i = idx(r, c);

                const double medRG = median9(vRG);
                const double medBG = median9(vBG);
                const double medGR = median9(vGR);
                const double medGB = median9(vGB);

                Rnew[i] = G[i] + medRG;
                Bnew[i] = G[i] + medBG;

                Gnew[i] = 0.5 * (
                    medGR + medGB + R[i] + B[i]
                );

                // Preserve the original CFA sample.
                if ((r & 1) == 0 && (c & 1) == 0) {
                    Rnew[i] = input[i];
                }
                else if ((r & 1) == 1 && (c & 1) == 1) {
                    Bnew[i] = input[i];
                }
                else {
                    Gnew[i] = input[i];
                }
            }
        }

        R.swap(Rnew);
        G.swap(Gnew);
        B.swap(Bnew);
    }

    // Return the complete original image dimensions.
    // Unprocessed borders retain their original CFA-only representation.
    NumericVector out(n * 3);
    out.attr("dim") = IntegerVector::create(rows, cols, 3);

    for (int i = 0; i < n; ++i) {
        double r = R[i];
        double g = G[i];
        double b = B[i];

        // Convert back to sRGB when processing was performed in linear space.
        if (linearize) {
            r = linear_to_srgb(r);
            g = linear_to_srgb(g);
            b = linear_to_srgb(b);
        }

        out[i]       = clip ? clamp01(r) : r;
        out[i + n]   = clip ? clamp01(g) : g;
        out[i + 2*n] = clip ? clamp01(b) : b;
    }

    return out;
}