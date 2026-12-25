#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

// sRGB transfer functions
inline float srgb_to_linear(float x)
{
    return (x <= 0.04045f)
        ? x / 12.92f
        : std::pow((x + 0.055f) / 1.055f, 2.4f);
}

inline float linear_to_srgb(float x)
{
    return (x <= 0.0031308f)
        ? 12.92f * x
        : 1.055f * std::pow(x, 1.0f / 2.4f) - 0.055f;
}

inline float clamp01(float x)
{
    return std::max(0.0f, std::min(1.0f, x));
}

inline float limit(float x, bool clip)
{
    return clip ? clamp01(x) : x;
}

// RGGB CFA: R = 0, G = 1, B = 2
inline int cfa_color(int row, int col)
{
    return (row & 1) + (col & 1);
}

// RCD directional statistic.
// stride can be positive or negative, allowing the exact
// sample ordering used by the original P and Q statistics.
inline float directional_stat(
    const std::vector<float>& cfa,
    int idx,
    int stride,
    float epssq)
{
    const float x0  = cfa[idx];
    const float xm1 = cfa[idx - stride];
    const float xp1 = cfa[idx + stride];
    const float xm2 = cfa[idx - 2 * stride];
    const float xp2 = cfa[idx + 2 * stride];
    const float xm3 = cfa[idx - 3 * stride];
    const float xp3 = cfa[idx + 3 * stride];
    const float xm4 = cfa[idx - 4 * stride];
    const float xp4 = cfa[idx + 4 * stride];

    const float stat =
        -18.0f * x0 * xm1
        -18.0f * x0 * xp1
        -36.0f * x0 * xm2
        -36.0f * x0 * xp2
        +18.0f * x0 * xm3
        +18.0f * x0 * xp3
        -2.0f * x0 * xm4
        -2.0f * x0 * xp4
        +38.0f * x0 * x0

        -70.0f * xm1 * xp1
        -12.0f * xm1 * xm2
        +24.0f * xm1 * xp2
        -38.0f * xm1 * xm3
        +16.0f * xm1 * xp3
        +12.0f * xm1 * xm4
        -6.0f * xm1 * xp4
        +46.0f * xm1 * xm1

        +24.0f * xp1 * xm2
        -12.0f * xp1 * xp2
        +16.0f * xp1 * xm3
        -38.0f * xp1 * xp3
        -6.0f * xp1 * xm4
        +12.0f * xp1 * xp4
        +46.0f * xp1 * xp1

        +14.0f * xm2 * xp2
        -12.0f * xm2 * xp3
        -2.0f * xm2 * xm4
        +2.0f * xm2 * xp4
        +11.0f * xm2 * xm2

        -12.0f * xp2 * xm3
        +2.0f * xp2 * xm4
        -2.0f * xp2 * xp4
        +11.0f * xp2 * xp2

        +2.0f * xm3 * xp3
        -6.0f * xm3 * xm4
        +10.0f * xm3 * xm3

        -6.0f * xp3 * xp4
        +10.0f * xp3 * xp3

        +xm4 * xm4
        +xp4 * xp4;

    return std::max(stat, epssq);
}

} // anonymous namespace


// [[Rcpp::export]]
NumericVector rcd_rggb_cpp(
    NumericMatrix raw,
    bool clip = true,
    bool linearize = false)
{
    const int height = raw.nrow();
    const int width  = raw.ncol();
    const int n = height * width;

    if (height < 9 || width < 9)
        stop("Image dimensions must be at least 9 x 9.");

    // RCD constants
    constexpr float eps   = 1e-5f;
    constexpr float epssq = 1e-10f;

    const int w1 = width;
    const int w2 = 2 * width;
    const int w3 = 3 * width;
    const int w4 = 4 * width;

    // Internal buffers use row-major indexing
    std::vector<float> cfa(n, 0.0f);

    // Separate RGB planes
    std::vector<float> R(n, 0.0f);
    std::vector<float> G(n, 0.0f);
    std::vector<float> B(n, 0.0f);

    // Copy CFA data to floating-point buffer
    for (int row = 0; row < height; ++row) {
        for (int col = 0; col < width; ++col) {

            const int idx = row * width + col;

            float value = static_cast<float>(raw(row, col));

            if (!std::isfinite(value))
                stop("Input contains non-finite values.");

            if (value < 0.0f || value > 1.0f)
                stop("Input values must be normalised to [0, 1].");

            if (linearize)
                value = srgb_to_linear(value);

            cfa[idx] = value;

            const int channel = cfa_color(row, col);

            if (channel == 0)
                R[idx] = value;
            else if (channel == 1)
                G[idx] = value;
            else
                B[idx] = value;
        }
    }

    // ------------------------------------------------------------
    // STEP 1: Find vertical and horizontal interpolation directions
    // ------------------------------------------------------------

    std::vector<float> VH_Dir(n, 0.0f);

    // Step 1.1: Calculate vertical and horizontal local discrimination
    for (int row = 4; row < height - 4; ++row) {

        for (int col = 4; col < width - 4; ++col) {

            const int idx = row * width + col;

            const float V_Stat =
                directional_stat(cfa, idx, w1, epssq);

            const float H_Stat =
                directional_stat(cfa, idx, 1, epssq);

            VH_Dir[idx] = V_Stat / (V_Stat + H_Stat);
        }
    }

    // ------------------------------------------------------------
    // STEP 2: Calculate the low pass filter
    // ------------------------------------------------------------

    std::vector<float> lpf(n, 0.0f);

    // Step 2.1: Low pass filter incorporating green, red and blue
    // local samples from the raw data.
    for (int row = 2; row < height - 2; ++row) {

        // Parentheses are necessary to preserve the intended
        // four-pixel margin and CFA parity.
        const int start_col = 2 + (cfa_color(row, 0) & 1);

        for (int col = start_col; col < width - 2; col += 2) {

            const int idx = row * width + col;

            lpf[idx] =
                0.25f * cfa[idx]

                + 0.125f * (
                    cfa[idx - w1] +
                    cfa[idx + w1] +
                    cfa[idx - 1] +
                    cfa[idx + 1]
                )

                + 0.0625f * (
                    cfa[idx - w1 - 1] +
                    cfa[idx - w1 + 1] +
                    cfa[idx + w1 - 1] +
                    cfa[idx + w1 + 1]
                );
        }
    }

    // ------------------------------------------------------------
    // STEP 3: Populate the green channel
    // ------------------------------------------------------------

    // Step 3.1: Populate green at blue and red CFA positions
    for (int row = 4; row < height - 4; ++row) {

        const int start_col = 4 + (cfa_color(row, 0) & 1);

        for (int col = start_col; col < width - 4; col += 2) {

            const int idx = row * width + col;

            // Refined vertical and horizontal local discrimination
            const float VH_Central_Value = VH_Dir[idx];

            const float VH_Neighbourhood_Value =
                0.25f * (
                    VH_Dir[idx - w1 - 1] +
                    VH_Dir[idx - w1 + 1] +
                    VH_Dir[idx + w1 - 1] +
                    VH_Dir[idx + w1 + 1]
                );

            const float VH_Disc =
                (std::fabs(0.5f - VH_Central_Value) <
                 std::fabs(0.5f - VH_Neighbourhood_Value))
                ? VH_Neighbourhood_Value
                : VH_Central_Value;

            // Cardinal gradients
            const float N_Grad =
                eps
                + std::fabs(cfa[idx - w1] - cfa[idx + w1])
                + std::fabs(cfa[idx] - cfa[idx - w2])
                + std::fabs(cfa[idx - w1] - cfa[idx - w3])
                + std::fabs(cfa[idx - w2] - cfa[idx - w4]);

            const float S_Grad =
                eps
                + std::fabs(cfa[idx + w1] - cfa[idx - w1])
                + std::fabs(cfa[idx] - cfa[idx + w2])
                + std::fabs(cfa[idx + w1] - cfa[idx + w3])
                + std::fabs(cfa[idx + w2] - cfa[idx + w4]);

            const float W_Grad =
                eps
                + std::fabs(cfa[idx - 1] - cfa[idx + 1])
                + std::fabs(cfa[idx] - cfa[idx - 2])
                + std::fabs(cfa[idx - 1] - cfa[idx - 3])
                + std::fabs(cfa[idx - 2] - cfa[idx - 4]);

            const float E_Grad =
                eps
                + std::fabs(cfa[idx + 1] - cfa[idx - 1])
                + std::fabs(cfa[idx] - cfa[idx + 2])
                + std::fabs(cfa[idx + 1] - cfa[idx + 3])
                + std::fabs(cfa[idx + 2] - cfa[idx + 4]);

            // Cardinal pixel estimations
            const float N_Est =
                cfa[idx - w1] *
                (1.0f + (lpf[idx] - lpf[idx - w2]) /
                 (eps + lpf[idx] + lpf[idx - w2]));

            const float S_Est =
                cfa[idx + w1] *
                (1.0f + (lpf[idx] - lpf[idx + w2]) /
                 (eps + lpf[idx] + lpf[idx + w2]));

            const float W_Est =
                cfa[idx - 1] *
                (1.0f + (lpf[idx] - lpf[idx - 2]) /
                 (eps + lpf[idx] + lpf[idx - 2]));

            const float E_Est =
                cfa[idx + 1] *
                (1.0f + (lpf[idx] - lpf[idx + 2]) /
                 (eps + lpf[idx] + lpf[idx + 2]));

            // Vertical and horizontal estimations
            const float V_Est =
                (S_Grad * N_Est + N_Grad * S_Est) /
                (N_Grad + S_Grad);

            const float H_Est =
                (W_Grad * E_Est + E_Grad * W_Est) /
                (E_Grad + W_Grad);

            // G@B and G@R interpolation
            G[idx] = limit(
                VH_Disc * H_Est + (1.0f - VH_Disc) * V_Est,
                clip
            );
        }
    }

    // ------------------------------------------------------------
    // STEP 4: Populate the red and blue channels
    // ------------------------------------------------------------

    // Step 4.1: Calculate P/Q diagonal local discrimination
    std::vector<float> PQ_Dir(n, 0.0f);

    for (int row = 4; row < height - 4; ++row) {

        const int start_col = 4 + (cfa_color(row, 0) & 1);

        for (int col = start_col; col < width - 4; col += 2) {

            const int idx = row * width + col;

            const float P_Stat =
                directional_stat(cfa, idx, w1 + 1, epssq);

            // The original Q statistic orders its samples in the
            // opposite direction along the other diagonal.
            const float Q_Stat =
                directional_stat(cfa, idx, -(w1 - 1), epssq);

            PQ_Dir[idx] = P_Stat / (P_Stat + Q_Stat);
        }
    }

    // Step 4.2: Populate red and blue at blue and red CFA positions
    for (int row = 4; row < height - 4; ++row) {

        const int start_col = 4 + (cfa_color(row, 0) & 1);

        for (int col = start_col; col < width - 4; col += 2) {

            const int idx = row * width + col;
            const int c = 2 - cfa_color(row, col);

            std::vector<float>& C = (c == 0) ? R : B;

            // Refined P/Q diagonal local discrimination
            const float PQ_Central_Value = PQ_Dir[idx];

            const float PQ_Neighbourhood_Value =
                0.25f * (
                    PQ_Dir[idx - w1 - 1] +
                    PQ_Dir[idx - w1 + 1] +
                    PQ_Dir[idx + w1 - 1] +
                    PQ_Dir[idx + w1 + 1]
                );

            const float PQ_Disc =
                (std::fabs(0.5f - PQ_Central_Value) <
                 std::fabs(0.5f - PQ_Neighbourhood_Value))
                ? PQ_Neighbourhood_Value
                : PQ_Central_Value;

            // Diagonal gradients
            const float NW_Grad =
                eps
                + std::fabs(C[idx - w1 - 1] - C[idx + w1 + 1])
                + std::fabs(C[idx - w1 - 1] - C[idx - w3 - 3])
                + std::fabs(G[idx] - G[idx - w2 - 2]);

            const float NE_Grad =
                eps
                + std::fabs(C[idx - w1 + 1] - C[idx + w1 - 1])
                + std::fabs(C[idx - w1 + 1] - C[idx - w3 + 3])
                + std::fabs(G[idx] - G[idx - w2 + 2]);

            const float SW_Grad =
                eps
                + std::fabs(C[idx + w1 - 1] - C[idx - w1 + 1])
                + std::fabs(C[idx + w1 - 1] - C[idx + w3 - 3])
                + std::fabs(G[idx] - G[idx + w2 - 2]);

            const float SE_Grad =
                eps
                + std::fabs(C[idx + w1 + 1] - C[idx - w1 - 1])
                + std::fabs(C[idx + w1 + 1] - C[idx + w3 + 3])
                + std::fabs(G[idx] - G[idx + w2 + 2]);

            // Diagonal colour differences
            const float NW_Est = C[idx - w1 - 1] - G[idx - w1 - 1];
            const float NE_Est = C[idx - w1 + 1] - G[idx - w1 + 1];
            const float SW_Est = C[idx + w1 - 1] - G[idx + w1 - 1];
            const float SE_Est = C[idx + w1 + 1] - G[idx + w1 + 1];

            // P/Q estimations
            const float P_Est =
                (NW_Grad * SE_Est + SE_Grad * NW_Est) /
                (NW_Grad + SE_Grad);

            const float Q_Est =
                (NE_Grad * SW_Est + SW_Grad * NE_Est) /
                (NE_Grad + SW_Grad);

            // R@B and B@R interpolation
            C[idx] = limit(
                G[idx] + (1.0f - PQ_Disc) * P_Est + PQ_Disc * Q_Est,
                clip
            );
        }
    }

    // Step 4.3: Populate red and blue at green CFA positions
    for (int row = 4; row < height - 4; ++row) {

        const int start_col = 4 + (cfa_color(row, 1) & 1);

        for (int col = start_col; col < width - 4; col += 2) {

            const int idx = row * width + col;

            // Refined vertical and horizontal local discrimination
            const float VH_Central_Value = VH_Dir[idx];

            const float VH_Neighbourhood_Value =
                0.25f * (
                    VH_Dir[idx - w1 - 1] +
                    VH_Dir[idx - w1 + 1] +
                    VH_Dir[idx + w1 - 1] +
                    VH_Dir[idx + w1 + 1]
                );

            const float VH_Disc =
                (std::fabs(0.5f - VH_Central_Value) <
                 std::fabs(0.5f - VH_Neighbourhood_Value))
                ? VH_Neighbourhood_Value
                : VH_Central_Value;

            for (int c = 0; c <= 2; c += 2) {

                std::vector<float>& C = (c == 0) ? R : B;

                // Cardinal gradients
                const float N_Grad =
                    eps
                    + std::fabs(G[idx] - G[idx - w2])
                    + std::fabs(C[idx - w1] - C[idx + w1])
                    + std::fabs(C[idx - w1] - C[idx - w3]);

                const float S_Grad =
                    eps
                    + std::fabs(G[idx] - G[idx + w2])
                    + std::fabs(C[idx + w1] - C[idx - w1])
                    + std::fabs(C[idx + w1] - C[idx + w3]);

                const float W_Grad =
                    eps
                    + std::fabs(G[idx] - G[idx - 2])
                    + std::fabs(C[idx - 1] - C[idx + 1])
                    + std::fabs(C[idx - 1] - C[idx - 3]);

                const float E_Grad =
                    eps
                    + std::fabs(G[idx] - G[idx + 2])
                    + std::fabs(C[idx + 1] - C[idx - 1])
                    + std::fabs(C[idx + 1] - C[idx + 3]);

                // Cardinal colour differences
                const float N_Est = C[idx - w1] - G[idx - w1];
                const float S_Est = C[idx + w1] - G[idx + w1];
                const float W_Est = C[idx - 1] - G[idx - 1];
                const float E_Est = C[idx + 1] - G[idx + 1];

                // Vertical and horizontal estimations
                const float V_Est =
                    (N_Grad * S_Est + S_Grad * N_Est) /
                    (N_Grad + S_Grad);

                const float H_Est =
                    (E_Grad * W_Est + W_Grad * E_Est) /
                    (E_Grad + W_Grad);

                // R@G and B@G interpolation
                C[idx] = limit(
                    G[idx] + (1.0f - VH_Disc) * V_Est
                           + VH_Disc * H_Est,
                    clip
                );
            }
        }
    }

    // ------------------------------------------------------------
    // Output: height x width x 3
    // ------------------------------------------------------------

    NumericVector out(n * 3);
    out.attr("dim") = IntegerVector::create(height, width, 3);

    for (int row = 0; row < height; ++row) {
        for (int col = 0; col < width; ++col) {

            const int idx = row * width + col;

            float r = R[idx];
            float g = G[idx];
            float b = B[idx];

            // Final clipping, as in the original dcraw implementation
            if (clip) {
                r = clamp01(r);
                g = clamp01(g);
                b = clamp01(b);
            }

            // Re-encode sRGB if requested
            if (linearize) {
                r = linear_to_srgb(r);
                g = linear_to_srgb(g);
                b = linear_to_srgb(b);
            }

            // R arrays are column-major
            const int out_idx = row + height * col;

            out[out_idx]         = r;
            out[out_idx + n]     = g;
            out[out_idx + 2 * n] = b;
        }
    }

    return out;
}