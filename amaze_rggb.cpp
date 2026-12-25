// AMaZE (Aliasing Minimization and Zipper Elimination) para mosaico RGGB.
// Autor: Emil Martinec; optimizado por Ingo Weyrich.
// Código tomado de librtprocess (commit 9a85827), unido en un solo archivo
// y con interfaz Rcpp añadida. Licencia GNU GPL v3 o posterior.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
////////////////////////////////////////////////////////////////
//
//          AMaZE demosaic algorithm
// (Aliasing Minimization and Zipper Elimination)
//
//  copyright (c) 2008-2010  Emil Martinec <ejmartin@uchicago.edu>
//  optimized for speed by Ingo Weyrich
//
// incorporating ideas of Luis Sanz Rodrigues and Paul Lee
//
// code dated: May 27, 2010
// latest modification: Ingo Weyrich, January 25, 2016
//
//  amaze.cc is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.
//
//  This program is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU General Public License for more details.
//
//  You should have received a copy of the GNU General Public License
//  along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
////////////////////////////////////////////////////////////////

#include <algorithm>
#include <array>
#include <cstring>
#include <memory>

/*
 * This file is part of librtprocess.
 *
 * Copyright (c) 2018 Carlo Vaccari
 * Copyright (c) 2019 Ingo Weyrich
 *
 * librtprocess is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the license, or
 * (at your option) any later version.
 *
 * librtprocess is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with librtprocess.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <iostream>

namespace librtprocess {

inline unsigned fc(const unsigned cfa[2][2], unsigned row, unsigned col)
{
    return cfa[row & 1][col & 1];
}

inline bool validateBayerCfa(unsigned colors, const unsigned cfa[2][2]) {
    if (colors == 3) {
        int count[3] = {};
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                if(cfa[i][j] < colors) {
                    ++count[cfa[i][j]];
                }
            }
        }
        if(count[0] == 1 && count[2] == 1 && count[1] == 2 && ((cfa[0][0] & 1) == (cfa[1][1] & 1))) {
            return true;
        }
    } else if (colors == 4) {
        int count[4] = {};
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                if(cfa[i][j] < colors) {
                    ++count[cfa[i][j]];
                }
            }
        }
        if(count[0] == 1 && count[2] == 1 && count[1] == 1 && count[3] == 1 && ((cfa[0][0] & 1) == (cfa[1][1] & 1))) {
            return true;
        }
    }

    std::cerr << "librtprocess : Wrong color filter for " << colors << " colors array: " << cfa[0][0] << " " << cfa[0][1] << " " << cfa[1][0] << " " << cfa[1][1] << std::endl;

    return false;
}

inline void interpolate_row_redblue (const float * const *rawData, const unsigned cfarray[2][2], float* ar, float* ab, const float * const pg, const float * const cg, const float * const ng, int i, int width)
{
    if (fc(cfarray, i, 0) == 2 || fc(cfarray, i, 1) == 2) {
        std::swap(ar, ab);
    }

    // RGRGR or GRGRGR line
    for (int j = 3; j < width - 3; ++j) {
        if (!(fc(cfarray, i, j) & 1)) {
            // keep original value
            ar[j] = rawData[i][j];
            // cross interpolation of red/blue
            float rb = (rawData[i - 1][j - 1] - pg[j - 1] + rawData[i + 1][j - 1] - ng[j - 1]);
            rb += (rawData[i - 1][j + 1] - pg[j + 1] + rawData[i + 1][j + 1] - ng[j + 1]);
            ab[j] = cg[j] + rb * 0.25f;
        } else {
            // linear R/B-G interpolation horizontally
            ar[j] = cg[j] + (rawData[i][j - 1] - cg[j - 1] + rawData[i][j + 1] - cg[j + 1]) / 2;
            // linear B/R-G interpolation vertically
            ab[j] = cg[j] + (rawData[i - 1][j] - pg[j] + rawData[i + 1][j] - ng[j]) / 2;
        }
    }
}

}
/*
 * This file is part of librtprocess.
 *
 * Copyright (c) 2018 Carlo Vaccari
 *
 * librtprocess is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the license, or
 * (at your option) any later version.
 *
 * librtprocess is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with librtprocess.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef _LIBRTPROCESS_
#define _LIBRTPROCESS_

#include <stddef.h>

#include <functional>
#include <cstddef>

#ifndef LIBRTPROCESS_STATIC
// DLL interface export/import macros are only available for MSVC for now, 
// in order to keep compatibility with previous versions of librtprocess 
//#   if defined( __WIN32__ ) || defined( _WIN32 )
#   ifdef _MSC_VER
#       if defined( rtprocess_EXPORTS ) 
#           define RTPROCESS_API __declspec( dllexport )
#       else
#           define RTPROCESS_API __declspec( dllimport )
#       endif
#   else
//#     define RTPROCESS_API  __attribute__ ((visibility("default")))
#       define RTPROCESS_API
#   endif
#else 
#   define RTPROCESS_API
#endif

enum rpError {RP_NO_ERROR, RP_MEMORY_ERROR, RP_WRONG_CFA, RP_CACORRECT_ERROR};
RTPROCESS_API rpError bayerborder_demosaic(int winw, int winh, int lborders, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2]);
RTPROCESS_API void xtransborder_demosaic(int winw, int winh, int border, const float * const *rawData, float **red, float **green, float **blue, const unsigned xtrans[6][6]);
RTPROCESS_API rpError ahd_demosaic (int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const float rgb_cam[3][4], const std::function<bool(double)> &setProgCancel);
RTPROCESS_API rpError amaze_demosaic(int raw_width, int raw_height, int winx, int winy, int winw, int winh, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, double initGain, int border, float inputScale, float outputScale, std::size_t chunkSize = 2, bool measure = false);
RTPROCESS_API rpError bayerfast_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, double initGain);
RTPROCESS_API rpError dcb_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, int iterations, bool dcb_enhance);
RTPROCESS_API rpError hphd_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel);
RTPROCESS_API rpError rcd_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, std::size_t chunkSize = 2, bool measure = false, bool multiThread = true);
RTPROCESS_API rpError markesteijn_demosaic(int width, int height, const float * const *rawdata, float **red, float **green, float **blue, const unsigned xtrans[6][6], const float rgb_cam[3][4], const std::function<bool(double)> &setProgCancel, const int passes, const bool useCieLab, std::size_t chunkSize = 2, bool measure = false);
RTPROCESS_API rpError xtransfast_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned xtrans[6][6], const std::function<bool(double)> &setProgCancel);
RTPROCESS_API rpError vng4_demosaic (int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel);
RTPROCESS_API rpError igv_demosaic(int winw, int winh, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel);
RTPROCESS_API rpError lmmse_demosaic(int width, int height, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, int iterations);
// for CA_correct rawDataIn and rawDataOut may point to the same buffer. That's handled fine inside CA_correct
RTPROCESS_API rpError CA_correct(int winx, int winy, int winw, int winh, const bool autoCA, std::size_t autoIterations, const double cared, const double cablue, bool avoidColourshift, const float * const *rawDataIn, float **rawDataOut, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, double fitParams[2][2][16], bool fitParamsIn, float inputScale = 65535.f, float outputScale = 65535.f, size_t chunkSize = 2, bool measure = false);
RTPROCESS_API rpError HLRecovery_inpaint(const int width, const int height, float **red, float **green, float **blue, const float chmax[3], const float clmax[3], const std::function<bool(double)> &setProgCancel);

#endif

#pragma once

#include <algorithm>
#include <limits>
#include <cmath>
#include <cstdint>
#include <array>


namespace librtprocess
{

constexpr int MAXVAL = 0xffff;
constexpr float MAXVALF = static_cast<float>(MAXVAL);  // float version of MAXVAL
constexpr double MAXVALD = static_cast<double>(MAXVAL); // double version of MAXVAL

constexpr double RT_PI = 3.14159265358979323846; // pi
constexpr double RT_PI_2 = 1.57079632679489661923; // pi/2
constexpr double RT_PI_180 = 0.017453292519943295769; // pi/180
constexpr double RT_1_PI = 0.31830988618379067154; // 1/pi
constexpr double RT_2_PI = 0.63661977236758134308; // 2/pi
constexpr double RT_SQRT1_2 = 0.70710678118654752440; // 1/sqrt(2)

constexpr double RT_INFINITY = std::numeric_limits<double>::infinity();
constexpr double RT_NAN = std::numeric_limits<double>::quiet_NaN();

constexpr float RT_PI_F = RT_PI;
constexpr float RT_PI_F_2 = RT_PI_2;
constexpr float RT_PI_F_180 = RT_PI_180;
constexpr float RT_1_PI_F = RT_1_PI;
constexpr float RT_2_PI_F = RT_2_PI;

constexpr float RT_INFINITY_F = std::numeric_limits<float>::infinity();
constexpr float RT_NAN_F = std::numeric_limits<float>::quiet_NaN();

template<typename T>
constexpr T SQR(T x)
{
    return x * x;
}

template<typename T>
constexpr T pow4(T x)
{
    return SQR(SQR(x));
}

template<typename T>
constexpr const T& min(const T& a)
{
    return a;
}

template<typename T>
constexpr const T& min(const T& a, const T& b)
{
    return b < a ? b : a;
}

template<typename T, typename... ARGS>
constexpr const T& min(const T& a, const T& b, const ARGS&... args)
{
    return min(min(a, b), min(args...));
}

template<typename T>
constexpr const T& max(const T& a)
{
    return a;
}

template<typename T>
constexpr const T& max(const T& a, const T& b)
{
    return a < b ? b : a;
}

template<typename T, typename... ARGS>
constexpr const T& max(const T& a, const T& b, const ARGS&... args)
{
    return max(max(a, b), max(args...));
}

template<typename T>
constexpr const T& LIM(const T& val, const T& low, const T& high)
{
    return max(low, min(val, high));
}

template<typename T>
constexpr T LIM01(const T& a)
{
    return max(T(0), min(a, T(1)));
}

template<typename T>
constexpr T CLIP(const T& a)
{
    return LIM(a, static_cast<T>(0), static_cast<T>(MAXVAL));
}

template <typename T>
constexpr T SGN(const T& a)
{
    // returns -1 for a < 0, 0 for a = 0 and +1 for a > 0
    return (T(0) < a) - (a < T(0));
}

template<typename T>
constexpr T intp(T a, T b, T c)
{
    // calculate a * b + (1 - a) * c
    // following is valid:
    // intp(a, b+x, c+x) = intp(a, b, c) + x
    // intp(a, b*x, c*x) = intp(a, b, c) * x
    return a * (b - c) + c;
}

template<typename T>
inline T norm1(const T& x, const T& y)
{
    return std::abs(x) + std::abs(y);
}

template<typename T>
inline T norm2(const T& x, const T& y)
{
    return std::sqrt(x * x + y * y);
}

template< typename T >
inline T norminf(const T& x, const T& y)
{
    return max(std::abs(x), std::abs(y));
}

constexpr int float2uint16range(float d)
{
    // clips input to [0;65535] and rounds
    return CLIP(d) + 0.5f;
}

constexpr std::uint8_t uint16ToUint8Rounded(std::uint16_t i)
{
    return ((i + 128) - ((i + 128) >> 8)) >> 8;
}

template <typename T>
constexpr bool OOG(const T &val, const T &high=T(MAXVAL))
{
    return (val < T(0)) || (val > high);
}

template <typename T>
void setUnlessOOG(T &out, const T &val)
{
    if (!OOG(out)) {
        out = val;
    }
}


template <typename T>
bool invertMatrix(const std::array<std::array<T, 3>, 3> &in, std::array<std::array<T, 3>, 3> &out)
{
    const T res00 = in[1][1] * in[2][2] - in[2][1] * in[1][2];
    const T res10 = in[2][0] * in[1][2] - in[1][0] * in[2][2];
    const T res20 = in[1][0] * in[2][1] - in[2][0] * in[1][1];

    const T det = in[0][0] * res00 + in[0][1] * res10 + in[0][2] * res20;

    if (std::abs(det) < 1.0e-10) {
        return false;
    }

    out[0][0] = res00 / det;
    out[0][1] = (in[2][1] * in[0][2] - in[0][1] * in[2][2]) / det;
    out[0][2] = (in[0][1] * in[1][2] - in[1][1] * in[0][2]) / det;
    out[1][0] = res10 / det;
    out[1][1] = (in[0][0] * in[2][2] - in[2][0] * in[0][2]) / det;
    out[1][2] = (in[1][0] * in[0][2] - in[0][0] * in[1][2]) / det;
    out[2][0] = res20 / det;
    out[2][1] = (in[2][0] * in[0][1] - in[0][0] * in[2][1]) / det;
    out[2][2] = (in[0][0] * in[1][1] - in[1][0] * in[0][1]) / det;

    return true;
}


template <typename T>
std::array<std::array<T, 3>, 3> dotProduct(const std::array<std::array<T, 3>, 3> &a, const std::array<std::array<T, 3>, 3> &b)
{
    std::array<std::array<T, 3>, 3> res;

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            res[i][j] = 0;

            for (int k = 0; k < 3; ++k) {
                res[i][j] += a[i][k] * b[k][j];
            }
        }
    }

    return res;
}


template <typename T>
std::array<T, 3> dotProduct(const std::array<std::array<T, 3>, 3> &a, const std::array<T, 3> &b)
{
    std::array<T, 3> res;

    for (int i = 0; i < 3; ++i) {
        res[i] = 0;
        for (int k = 0; k < 3; ++k) {
            res[i] += a[i][k] * b[k];
        }
    }

    return res;
}

}


////////////////////////////////////////////////////////////////
//
//  this code was taken from http://shibatch.sourceforge.net/
//  Many thanks to the author of original version: Naoki Shibata
//
//   Copyright Naoki Shibata and contributors 2010 - 2021.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE.txt or copy at
//          http://www.boost.org/LICENSE_1_0.txt)
//
//  This version contains modifications made by Ingo Weyrich
//
////////////////////////////////////////////////////////////////

#ifndef _SLEEFC_
#define _SLEEFC_

#include <assert.h>
#include <stdint.h>
////////////////////////////////////////////////////////////////
//
//  opthelper.h includes some #defines which help to make optimizations easier and better readable
//
//  copyright (c) 2013  Ingo Weyrich
//
//  this is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.
//
//  This program is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU General Public License for more details.
//
//  You should have received a copy of the GNU General Public License
//  along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
////////////////////////////////////////////////////////////////

#ifndef OPTHELPER_H
    #define OPTHELPER_H

    #define pow_F(a,b) (xexpf(b*xlogf(a)))

    #ifdef __SSE2__
////////////////////////////////////////////////////////////////
//
//  this code was taken from http://shibatch.sourceforge.net/
//  Many thanks to the author of original version: Naoki Shibata
//
//   Copyright Naoki Shibata and contributors 2010 - 2021.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE.txt or copy at
//          http://www.boost.org/LICENSE_1_0.txt)
//
//  This version contains modifications made by Ingo Weyrich
//
////////////////////////////////////////////////////////////////


#ifndef SLEEFSSEAVX
#define SLEEFSSEAVX

#include <assert.h>
#ifdef __SSE2__
////////////////////////////////////////////////////////////////
//
//  this code was taken from http://shibatch.sourceforge.net/
//  Many thanks to the author of original version: Naoki Shibata
//
//   Copyright Naoki Shibata and contributors 2010 - 2021.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE.txt or copy at
//          http://www.boost.org/LICENSE_1_0.txt)
//
//  This version contains modifications made by Ingo Weyrich
//
////////////////////////////////////////////////////////////////

#ifndef __SSE2__
#error Please specify -msse2.
#endif

#ifdef __GNUC__
#define INLINE __inline
#else
#define INLINE inline
#endif

#include <x86intrin.h>

#include <stdint.h>

typedef __m128d vdouble;
typedef __m128i vint;
typedef __m128i vmask;

typedef __m128 vfloat;
typedef __m128i vint2;

//
#define LVF(x) _mm_load_ps((float*)&x)
#define LVFU(x) _mm_loadu_ps(&x)
#define STVF(x,y) _mm_store_ps(&x,y)
#define STVFU(x,y) _mm_storeu_ps(&x,y)
#define LVI(x) _mm_load_si128((__m128i*)&x)

#ifdef __AVX__
#define PERMUTEPS(a,mask) _mm_permute_ps(a,mask)
#else
#define PERMUTEPS(a,mask) _mm_shuffle_ps(a,a,mask)
#endif

static INLINE vfloat LC2VFU(float &a)
{
    // Load 8 floats from a and combine a[0],a[2],a[4] and a[6] into a vector of 4 floats
    vfloat a1 = _mm_loadu_ps( &a );
    vfloat a2 = _mm_loadu_ps( (&a) + 4 );
    return _mm_shuffle_ps(a1,a2,_MM_SHUFFLE( 2,0,2,0 ));
}


// Store a vector of 4 floats in a[0],a[2],a[4] and a[6]
#ifdef __SSE4_1__
// SSE4.1 => use _mm_blend_ps instead of _mm_set_epi32 and vself
#define STC2VFU(a,v) {\
                         __m128 TST1V = _mm_loadu_ps(&a);\
                         __m128 TST2V = _mm_unpacklo_ps(v,v);\
                         _mm_storeu_ps(&a, _mm_blend_ps(TST1V,TST2V,5));\
                         TST1V = _mm_loadu_ps((&a)+4);\
                         TST2V = _mm_unpackhi_ps(v,v);\
                         _mm_storeu_ps((&a)+4, _mm_blend_ps(TST1V,TST2V,5));\
                     }
#else
#define STC2VFU(a,v) {\
                         __m128 TST1V = _mm_loadu_ps(&a);\
                         __m128 TST2V = _mm_unpacklo_ps(v,v);\
                         vmask cmask = _mm_set_epi32(0xffffffff,0,0xffffffff,0);\
                         _mm_storeu_ps(&a, vself(cmask,TST1V,TST2V));\
                         TST1V = _mm_loadu_ps((&a)+4);\
                         TST2V = _mm_unpackhi_ps(v,v);\
                         _mm_storeu_ps((&a)+4, vself(cmask,TST1V,TST2V));\
                     }
#endif

#define ZEROV _mm_setzero_ps()
#define F2V(a) _mm_set1_ps((a))

static INLINE vint vrint_vi_vd(vdouble vd)
{
    return _mm_cvtpd_epi32(vd);
}
static INLINE vint vtruncate_vi_vd(vdouble vd)
{
    return _mm_cvttpd_epi32(vd);
}
static INLINE vdouble vcast_vd_vi(vint vi)
{
    return _mm_cvtepi32_pd(vi);
}
static INLINE vdouble vcast_vd_d(double d)
{
    return _mm_set_pd(d, d);
}
static INLINE vint vcast_vi_i(int i)
{
    return _mm_set_epi32(0, 0, i, i);
}

static INLINE vmask vreinterpret_vm_vd(vdouble vd)
{
    return (__m128i)vd;
}
static INLINE vdouble vreinterpret_vd_vm(vint vm)
{
    return (__m128d)vm;
}

static INLINE vmask vreinterpret_vm_vf(vfloat vf)
{
    return (__m128i)vf;
}
static INLINE vfloat vreinterpret_vf_vm(vmask vm)
{
    return (__m128)vm;
}

//

static INLINE vfloat vcast_vf_f(float f)
{
    return _mm_set_ps(f, f, f, f);
}

// Don't use intrinsics here. Newer gcc versions (>= 4.9, maybe also before 4.9) generate better code when not using intrinsics
// example: vaddf(vmulf(a,b),c) will generate an FMA instruction when build for chips with that feature only when vaddf and vmulf don't use intrinsics
static INLINE vfloat vaddf(vfloat x, vfloat y)
{
    return x + y;
}
static INLINE vfloat vsubf(vfloat x, vfloat y)
{
    return x - y;
}
static INLINE vfloat vmulf(vfloat x, vfloat y)
{
    return x * y;
}
static INLINE vfloat vdivf(vfloat x, vfloat y)
{
    return x / y;
}
// Also don't use intrinsic here: Some chips support FMA instructions with 3 and 4 operands
// 3 operands: a = a*b+c, b = a*b+c, c = a*b+c // destination has to be one of a,b,c
// 4 operands: d = a*b+c // destination does not have to be one of a,b,c
// gcc will use the one which fits best when not using intrinsics. With using intrinsics that's not possible
static INLINE vfloat vmlaf(vfloat x, vfloat y, vfloat z) {
    return x * y + z;
}
static INLINE vfloat vrecf(vfloat x)
{
    return vdivf(vcast_vf_f(1.0f), x);
}
static INLINE vfloat vsqrtf(vfloat x)
{
    return _mm_sqrt_ps(x);
}
static INLINE vfloat vmaxf(vfloat x, vfloat y)
{
    return _mm_max_ps(x, y);
}
static INLINE vfloat vminf(vfloat x, vfloat y)
{
    return _mm_min_ps(x, y);
}

//

static INLINE vdouble vadd(vdouble x, vdouble y)
{
    return _mm_add_pd(x, y);
}
static INLINE vdouble vsub(vdouble x, vdouble y)
{
    return _mm_sub_pd(x, y);
}
static INLINE vdouble vmul(vdouble x, vdouble y)
{
    return _mm_mul_pd(x, y);
}
static INLINE vdouble vdiv(vdouble x, vdouble y)
{
    return _mm_div_pd(x, y);
}
static INLINE vdouble vrec(vdouble x)
{
    return _mm_div_pd(_mm_set_pd(1, 1), x);
}
static INLINE vdouble vsqrt(vdouble x)
{
    return _mm_sqrt_pd(x);
}
static INLINE vdouble vmla(vdouble x, vdouble y, vdouble z)
{
    return vadd(vmul(x, y), z);
}

static INLINE vdouble vmax(vdouble x, vdouble y)
{
    return _mm_max_pd(x, y);
}
static INLINE vdouble vmin(vdouble x, vdouble y)
{
    return _mm_min_pd(x, y);
}

static INLINE vdouble vabs(vdouble d)
{
    return (__m128d)_mm_andnot_pd(_mm_set_pd(-0.0, -0.0), d);
}
static INLINE vdouble vneg(vdouble d)
{
    return (__m128d)_mm_xor_pd(_mm_set_pd(-0.0, -0.0), d);
}

//

static INLINE vint vaddi(vint x, vint y)
{
    return _mm_add_epi32(x, y);
}
static INLINE vint vsubi(vint x, vint y)
{
    return _mm_sub_epi32(x, y);
}

static INLINE vint vandi(vint x, vint y)
{
    return _mm_and_si128(x, y);
}
static INLINE vint vandnoti(vint x, vint y)
{
    return _mm_andnot_si128(x, y);
}
static INLINE vint vori(vint x, vint y)
{
    return _mm_or_si128(x, y);
}
static INLINE vint vxori(vint x, vint y)
{
    return _mm_xor_si128(x, y);
}

static INLINE vint vslli(vint x, int c)
{
    return _mm_slli_epi32(x, c);
}
static INLINE vint vsrli(vint x, int c)
{
    return _mm_srli_epi32(x, c);
}
static INLINE vint vsrai(vint x, int c)
{
    return _mm_srai_epi32(x, c);
}

//

static INLINE vmask vandm(vmask x, vmask y)
{
    return _mm_and_si128(x, y);
}
static INLINE vmask vandnotm(vmask x, vmask y)
{
    return _mm_andnot_si128(x, y);
}
static INLINE vmask vorm(vmask x, vmask y)
{
    return _mm_or_si128(x, y);
}
static INLINE vmask vxorm(vmask x, vmask y)
{
    return _mm_xor_si128(x, y);
}
static INLINE vmask vnotm(vmask x)
{
    return _mm_xor_si128(x, _mm_cmpeq_epi32(_mm_setzero_si128(), _mm_setzero_si128()));
}

static INLINE vmask vmask_eq(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmpeq_pd(x, y);
}
static INLINE vmask vmask_neq(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmpneq_pd(x, y);
}
static INLINE vmask vmask_lt(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmplt_pd(x, y);
}
static INLINE vmask vmask_le(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmple_pd(x, y);
}
static INLINE vmask vmask_gt(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmpgt_pd(x, y);
}
static INLINE vmask vmask_ge(vdouble x, vdouble y)
{
    return (__m128i)_mm_cmpge_pd(x, y);
}

static INLINE vmask vmaskf_eq(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmpeq_ps(x, y);
}
static INLINE vmask vmaskf_neq(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmpneq_ps(x, y);
}
static INLINE vmask vmaskf_lt(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmplt_ps(x, y);
}
static INLINE vmask vmaskf_le(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmple_ps(x, y);
}
static INLINE vmask vmaskf_gt(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmpgt_ps(x, y);
}
static INLINE vmask vmaskf_ge(vfloat x, vfloat y)
{
    return (__m128i)_mm_cmpge_ps(x, y);
}


static INLINE vmask vmaski_eq(vint x, vint y)
{
    __m128 s = (__m128)_mm_cmpeq_epi32(x, y);
    return (__m128i)_mm_shuffle_ps(s, s, _MM_SHUFFLE(1, 1, 0, 0));
}

static INLINE vdouble vsel(vmask mask, vdouble x, vdouble y)
{
    return (__m128d)vorm(vandm(mask, (__m128i)x), vandnotm(mask, (__m128i)y));
}

static INLINE vint vseli_lt(vdouble d0, vdouble d1, vint x, vint y)
{
    vmask mask = (vmask)_mm_cmpeq_ps(_mm_cvtpd_ps((vdouble)vmask_lt(d0, d1)), _mm_set_ps(0, 0, 0, 0));
    return vori(vandnoti(mask, x), vandi(mask, y));
}

//

static INLINE vint2 vcast_vi2_vm(vmask vm)
{
    return (vint2)vm;
}
static INLINE vmask vcast_vm_vi2(vint2 vi)
{
    return (vmask)vi;
}

static INLINE vint2 vrint_vi2_vf(vfloat vf)
{
    return _mm_cvtps_epi32(vf);
}
static INLINE vint2 vtruncate_vi2_vf(vfloat vf)
{
    return _mm_cvttps_epi32(vf);
}
static INLINE vfloat vcast_vf_vi2(vint2 vi)
{
    return _mm_cvtepi32_ps(vcast_vm_vi2(vi));
}
static INLINE vint2 vcast_vi2_i(int i)
{
    return _mm_set_epi32(i, i, i, i);
}

static INLINE vint2 vaddi2(vint2 x, vint2 y)
{
    return vaddi(x, y);
}
static INLINE vint2 vsubi2(vint2 x, vint2 y)
{
    return vsubi(x, y);
}

static INLINE vint2 vandi2(vint2 x, vint2 y)
{
    return vandi(x, y);
}
static INLINE vint2 vandnoti2(vint2 x, vint2 y)
{
    return vandnoti(x, y);
}
static INLINE vint2 vori2(vint2 x, vint2 y)
{
    return vori(x, y);
}
static INLINE vint2 vxori2(vint2 x, vint2 y)
{
    return vxori(x, y);
}

static INLINE vint2 vslli2(vint2 x, int c)
{
    return vslli(x, c);
}
static INLINE vint2 vsrli2(vint2 x, int c)
{
    return vsrli(x, c);
}
static INLINE vint2 vsrai2(vint2 x, int c)
{
    return vsrai(x, c);
}

static INLINE vmask vmaski2_eq(vint2 x, vint2 y)
{
    return _mm_cmpeq_epi32(x, y);
}
static INLINE vint2 vseli2(vmask m, vint2 x, vint2 y)
{
    return vorm(vandm(m, x), vandnotm(m, y));
}

//

static INLINE double vcast_d_vd(vdouble v)
{
    double s[2];
    _mm_storeu_pd(s, v);
    return s[0];
}

static INLINE float vcast_f_vf(vfloat v)
{
    float s[4];
    _mm_storeu_ps(s, v);
    return s[0];
}

static INLINE vmask vsignbit(vdouble d)
{
    return _mm_and_si128((__m128i)d, _mm_set_epi32(0x80000000, 0x0, 0x80000000, 0x0));
}

static INLINE vdouble vsign(vdouble d)
{
    return (__m128d)_mm_or_si128((__m128i)_mm_set_pd(1, 1), _mm_and_si128((__m128i)d, _mm_set_epi32(0x80000000, 0x0, 0x80000000, 0x0)));
}

static INLINE vdouble vmulsign(vdouble x, vdouble y)
{
    return (__m128d)vxori((__m128i)x, vsignbit(y));
}

static INLINE vmask vmask_isinf(vdouble d)
{
    return (vmask)_mm_cmpeq_pd(vabs(d), _mm_set_pd(INFINITY, INFINITY));
}

static INLINE vmask vmask_ispinf(vdouble d)
{
    return (vmask)_mm_cmpeq_pd(d, _mm_set_pd(INFINITY, INFINITY));
}

static INLINE vmask vmask_isminf(vdouble d)
{
    return (vmask)_mm_cmpeq_pd(d, _mm_set_pd(-INFINITY, -INFINITY));
}

static INLINE vmask vmask_isnan(vdouble d)
{
    return (vmask)_mm_cmpneq_pd(d, d);
}

static INLINE vdouble visinf(vdouble d)
{
    return (__m128d)_mm_and_si128(vmask_isinf(d), _mm_or_si128(vsignbit(d), (__m128i)_mm_set_pd(1, 1)));
}

static INLINE vdouble visinf2(vdouble d, vdouble m)
{
    return (__m128d)_mm_and_si128(vmask_isinf(d), _mm_or_si128(vsignbit(d), (__m128i)m));
}

//

static INLINE vdouble vpow2i(vint q)
{
    q = _mm_add_epi32(_mm_set_epi32(0x0, 0x0, 0x3ff, 0x3ff), q);
    q = (__m128i)_mm_shuffle_ps((__m128)q, (__m128)q, _MM_SHUFFLE(1, 3, 0, 3));
    return (__m128d)_mm_slli_epi32(q, 20);
}

static INLINE vdouble vldexp(vdouble x, vint q)
{
    vint m = _mm_srai_epi32(q, 31);
    m = _mm_slli_epi32(_mm_sub_epi32(_mm_srai_epi32(_mm_add_epi32(m, q), 9), m), 7);
    q = _mm_sub_epi32(q, _mm_slli_epi32(m, 2));
    vdouble y = vpow2i(m);
    return vmul(vmul(vmul(vmul(vmul(x, y), y), y), y), vpow2i(q));
}

static INLINE vint vilogbp1(vdouble d)
{
    vint m = vmask_lt(d, vcast_vd_d(4.9090934652977266E-91));
    d = vsel(m, vmul(vcast_vd_d(2.037035976334486E90), d), d);
    __m128i q = _mm_and_si128((__m128i)d, _mm_set_epi32(((1 << 12) - 1) << 20, 0, ((1 << 12) - 1) << 20, 0));
    q = _mm_srli_epi32(q, 20);
    q = vorm(vandm   (m, _mm_sub_epi32(q, _mm_set_epi32(300 + 0x3fe, 0, 300 + 0x3fe, 0))),
             vandnotm(m, _mm_sub_epi32(q, _mm_set_epi32(      0x3fe, 0,       0x3fe, 0))));
    q = (__m128i)_mm_shuffle_ps((__m128)q, (__m128)q, _MM_SHUFFLE(0, 0, 3, 1));
    return q;
}

static INLINE vdouble vupper(vdouble d)
{
    return (__m128d)_mm_and_si128((__m128i)d, _mm_set_epi32(0xffffffff, 0xf8000000, 0xffffffff, 0xf8000000));
}

//

typedef struct {
    vdouble x, y;
} vdouble2;

static INLINE vdouble2 dd(vdouble h, vdouble l)
{
    vdouble2 ret = {h, l};
    return ret;
}

static INLINE vdouble2 vsel2(vmask mask, vdouble2 x, vdouble2 y)
{
    return dd((__m128d)vorm(vandm(mask, (__m128i)x.x), vandnotm(mask, (__m128i)y.x)),
              (__m128d)vorm(vandm(mask, (__m128i)x.y), vandnotm(mask, (__m128i)y.y)));
}

static INLINE vdouble2 abs_d(vdouble2 x)
{
    return dd((__m128d)_mm_xor_pd(_mm_and_pd(_mm_set_pd(-0.0, -0.0), x.x), x.x),
              (__m128d)_mm_xor_pd(_mm_and_pd(_mm_set_pd(-0.0, -0.0), x.x), x.y));
}


#ifdef ENABLE_AVX
#endif

#ifdef __GNUC__
#define INLINE __inline
#else
#define INLINE inline
#endif

#define PI4_A .7853981554508209228515625
#define PI4_B .794662735614792836713604629039764404296875e-8
#define PI4_C .306161699786838294306516483068750264552437361480769e-16
#define M_4_PI 1.273239544735162542821171882678754627704620361328125

#define L2U .69314718055966295651160180568695068359375
#define L2L .28235290563031577122588448175013436025525412068e-12
#define R_LN2 1.442695040888963407359924681001892137426645954152985934135449406931

#define PI4_Af 0.78515625f
#define PI4_Bf 0.00024127960205078125f
#define PI4_Cf 6.3329935073852539062e-07f
#define PI4_Df 4.9604681473525147339e-10f

#define L2Uf 0.693145751953125f
#define L2Lf 1.428606765330187045e-06f
#define R_LN2f 1.442695040888963407359924681001892137426645954152985934135449406931f

#define INFINITYf ((float)librtprocess::RT_INFINITY)
#define NANf ((float)librtprocess::RT_NAN)

static INLINE vdouble vadd3(vdouble v0, vdouble v1, vdouble v2) {
  return vadd(vadd(v0, v1), v2);
}

static INLINE vdouble vadd4(vdouble v0, vdouble v1, vdouble v2, vdouble v3) {
  return vadd3(vadd(v0, v1), v2, v3);
}

static INLINE vdouble vadd5(vdouble v0, vdouble v1, vdouble v2, vdouble v3, vdouble v4) {
  return vadd4(vadd(v0, v1), v2, v3, v4);
}

static INLINE vdouble vadd6(vdouble v0, vdouble v1, vdouble v2, vdouble v3, vdouble v4, vdouble v5) {
  return vadd5(vadd(v0, v1), v2, v3, v4, v5);
}

static INLINE vdouble vadd7(vdouble v0, vdouble v1, vdouble v2, vdouble v3, vdouble v4, vdouble v5, vdouble v6) {
  return vadd6(vadd(v0, v1), v2, v3, v4, v5, v6);
}

static INLINE vdouble vsub3(vdouble v0, vdouble v1, vdouble v2) {
  return vsub(vsub(v0, v1), v2);
}

static INLINE vdouble vsub4(vdouble v0, vdouble v1, vdouble v2, vdouble v3) {
  return vsub3(vsub(v0, v1), v2, v3);
}

static INLINE vdouble vsub5(vdouble v0, vdouble v1, vdouble v2, vdouble v3, vdouble v4) {
  return vsub4(vsub(v0, v1), v2, v3, v4);
}

//

static INLINE vdouble2 normalize_d(vdouble2 t) {
  vdouble2 s;

  s.x = vadd(t.x, t.y);
  s.y = vadd(vsub(t.x, s.x), t.y);

  return s;
}

static INLINE vdouble2 scale_d(vdouble2 d, vdouble s) {
  vdouble2 r = {vmul(d.x, s), vmul(d.y, s)};
  return r;
}

static INLINE vdouble2 add_ss(vdouble x, vdouble y) {
  vdouble2 r;

  r.x = vadd(x, y);
  r.y = vadd(vsub(x, r.x), y);

  return r;
}

static INLINE vdouble2 add2_ss(vdouble x, vdouble y) {
  vdouble2 r;

  r.x = vadd(x, y);
  vdouble v = vsub(r.x, x);
  r.y = vadd(vsub(x, vsub(r.x, v)), vsub(y, v));

  return r;
}

static INLINE vdouble2 add_ds(vdouble2 x, vdouble y) {
  vdouble2 r;

  r.x = vadd(x.x, y);
  r.y = vadd3(vsub(x.x, r.x), y, x.y);

  return r;
}

static INLINE vdouble2 add2_ds(vdouble2 x, vdouble y) {
  vdouble2 r;

  r.x = vadd(x.x, y);
  vdouble v = vsub(r.x, x.x);
  r.y = vadd(vsub(x.x, vsub(r.x, v)), vsub(y, v));
  r.y = vadd(r.y, x.y);

  return r;
}

static INLINE vdouble2 add_sd(vdouble x, vdouble2 y) {
  vdouble2 r;

  r.x = vadd(x, y.x);
  r.y = vadd3(vsub(x, r.x), y.x, y.y);

  return r;
}

static INLINE vdouble2 add_dd(vdouble2 x, vdouble2 y) {
  // |x| >= |y|

  vdouble2 r;

  r.x = vadd(x.x, y.x);
  r.y = vadd4(vsub(x.x, r.x), y.x, x.y, y.y);

  return r;
}

static INLINE vdouble2 add2_dd(vdouble2 x, vdouble2 y) {
  vdouble2 r;

  r.x  = vadd(x.x, y.x);
  vdouble v = vsub(r.x, x.x);
  r.y = vadd(vsub(x.x, vsub(r.x, v)), vsub(y.x, v));
  r.y = vadd(r.y, vadd(x.y, y.y));

  return r;
}

static INLINE vdouble2 div_dd(vdouble2 n, vdouble2 d) {
  vdouble t = vrec(d.x);
  vdouble dh  = vupper(d.x), dl  = vsub(d.x,  dh);
  vdouble th  = vupper(t  ), tl  = vsub(t  ,  th);
  vdouble nhh = vupper(n.x), nhl = vsub(n.x, nhh);

  vdouble2 q;

  q.x = vmul(n.x, t);

  vdouble u = vadd5(vsub(vmul(nhh, th), q.x), vmul(nhh, tl), vmul(nhl, th), vmul(nhl, tl),
		    vmul(q.x, vsub5(vcast_vd_d(1), vmul(dh, th), vmul(dh, tl), vmul(dl, th), vmul(dl, tl))));

  q.y = vadd(vmul(t, vsub(n.y, vmul(q.x, d.y))), u);

  return q;
}

static INLINE vdouble2 mul_ss(vdouble x, vdouble y) {
  vdouble xh = vupper(x), xl = vsub(x, xh);
  vdouble yh = vupper(y), yl = vsub(y, yh);
  vdouble2 r;

  r.x = vmul(x, y);
  r.y = vadd5(vmul(xh, yh), vneg(r.x), vmul(xl, yh), vmul(xh, yl), vmul(xl, yl));

  return r;
}

static INLINE vdouble2 mul_ds(vdouble2 x, vdouble y) {
  vdouble xh = vupper(x.x), xl = vsub(x.x, xh);
  vdouble yh = vupper(y  ), yl = vsub(y  , yh);
  vdouble2 r;

  r.x = vmul(x.x, y);
  r.y = vadd6(vmul(xh, yh), vneg(r.x), vmul(xl, yh), vmul(xh, yl), vmul(xl, yl), vmul(x.y, y));

  return r;
}

static INLINE vdouble2 mul_dd(vdouble2 x, vdouble2 y) {
  vdouble xh = vupper(x.x), xl = vsub(x.x, xh);
  vdouble yh = vupper(y.x), yl = vsub(y.x, yh);
  vdouble2 r;

  r.x = vmul(x.x, y.x);
  r.y = vadd7(vmul(xh, yh), vneg(r.x), vmul(xl, yh), vmul(xh, yl), vmul(xl, yl), vmul(x.x, y.y), vmul(x.y, y.x));

  return r;
}

static INLINE vdouble2 squ_d(vdouble2 x) {
  vdouble xh = vupper(x.x), xl = vsub(x.x, xh);
  vdouble2 r;

  r.x = vmul(x.x, x.x);
  r.y = vadd5(vmul(xh, xh), vneg(r.x), vmul(vadd(xh, xh), xl), vmul(xl, xl), vmul(x.x, vadd(x.y, x.y)));

  return r;
}

static INLINE vdouble2 rec_s(vdouble d) {
  vdouble t = vrec(d);
  vdouble dh = vupper(d), dl = vsub(d, dh);
  vdouble th = vupper(t), tl = vsub(t, th);
  vdouble2 q;

  q.x = t;
  q.y = vmul(t, vsub5(vcast_vd_d(1), vmul(dh, th), vmul(dh, tl), vmul(dl, th), vmul(dl, tl)));

  return q;
}

static INLINE vdouble2 sqrt_d(vdouble2 d) {
  vdouble t = vsqrt(vadd(d.x, d.y));
  return scale_d(mul_dd(add2_dd(d, mul_ss(t, t)), rec_s(t)), vcast_vd_d(0.5));
}

//

static INLINE vdouble xldexp(vdouble x, vint q) { return vldexp(x, q); }

static INLINE vint xilogb(vdouble d) {
  vdouble e = vcast_vd_vi(vsubi(vilogbp1(vabs(d)), vcast_vi_i(1)));
  e = vsel(vmask_eq(d, vcast_vd_d(0)), vcast_vd_d(-2147483648.0), e);
  e = vsel(vmask_eq(vabs(d), vcast_vd_d(librtprocess::RT_INFINITY)), vcast_vd_d(2147483647), e);
  return vrint_vi_vd(e);
}

static INLINE vdouble xsin(vdouble d) {
  vint q;
  vdouble u, s;

  q = vrint_vi_vd(vmul(d, vcast_vd_d(librtprocess::RT_1_PI)));

  u = vcast_vd_vi(q);
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_A*4)));
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_B*4)));
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_C*4)));

  s = vmul(d, d);

  d = vsel(vmaski_eq(vandi(q, vcast_vi_i(1)), vcast_vi_i(1)), vneg(d), d);

  u = vcast_vd_d(-7.97255955009037868891952e-18);
  u = vmla(u, s, vcast_vd_d(2.81009972710863200091251e-15));
  u = vmla(u, s, vcast_vd_d(-7.64712219118158833288484e-13));
  u = vmla(u, s, vcast_vd_d(1.60590430605664501629054e-10));
  u = vmla(u, s, vcast_vd_d(-2.50521083763502045810755e-08));
  u = vmla(u, s, vcast_vd_d(2.75573192239198747630416e-06));
  u = vmla(u, s, vcast_vd_d(-0.000198412698412696162806809));
  u = vmla(u, s, vcast_vd_d(0.00833333333333332974823815));
  u = vmla(u, s, vcast_vd_d(-0.166666666666666657414808));

  u = vmla(s, vmul(u, d), d);

  return u;
}

static INLINE vdouble xcos(vdouble d) {
  vint q;
  vdouble u, s;

  q = vrint_vi_vd(vsub(vmul(d, vcast_vd_d(librtprocess::RT_1_PI)), vcast_vd_d(0.5)));
  q = vaddi(vaddi(q, q), vcast_vi_i(1));

  u = vcast_vd_vi(q);
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_A*2)));
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_B*2)));
  d = vadd(d, vmul(u, vcast_vd_d(-PI4_C*2)));

  s = vmul(d, d);

  d = vsel(vmaski_eq(vandi(q, vcast_vi_i(2)), vcast_vi_i(0)), vneg(d), d);

  u = vcast_vd_d(-7.97255955009037868891952e-18);
  u = vmla(u, s, vcast_vd_d(2.81009972710863200091251e-15));
  u = vmla(u, s, vcast_vd_d(-7.64712219118158833288484e-13));
  u = vmla(u, s, vcast_vd_d(1.60590430605664501629054e-10));
  u = vmla(u, s, vcast_vd_d(-2.50521083763502045810755e-08));
  u = vmla(u, s, vcast_vd_d(2.75573192239198747630416e-06));
  u = vmla(u, s, vcast_vd_d(-0.000198412698412696162806809));
  u = vmla(u, s, vcast_vd_d(0.00833333333333332974823815));
  u = vmla(u, s, vcast_vd_d(-0.166666666666666657414808));

  u = vmla(s, vmul(u, d), d);

  return u;
}

static INLINE vdouble2 xsincos(vdouble d) {
  vint q;
  vmask m;
  vdouble u, s, t, rx, ry;
  vdouble2 r;

  q = vrint_vi_vd(vmul(d, vcast_vd_d(librtprocess::RT_2_PI)));

  s = d;

  u = vcast_vd_vi(q);
  s = vmla(u, vcast_vd_d(-PI4_A*2), s);
  s = vmla(u, vcast_vd_d(-PI4_B*2), s);
  s = vmla(u, vcast_vd_d(-PI4_C*2), s);

  t = s;

  s = vmul(s, s);

  u = vcast_vd_d(1.58938307283228937328511e-10);
  u = vmla(u, s, vcast_vd_d(-2.50506943502539773349318e-08));
  u = vmla(u, s, vcast_vd_d(2.75573131776846360512547e-06));
  u = vmla(u, s, vcast_vd_d(-0.000198412698278911770864914));
  u = vmla(u, s, vcast_vd_d(0.0083333333333191845961746));
  u = vmla(u, s, vcast_vd_d(-0.166666666666666130709393));
  u = vmul(vmul(u, s), t);

  rx = vadd(t, u);

  u = vcast_vd_d(-1.13615350239097429531523e-11);
  u = vmla(u, s, vcast_vd_d(2.08757471207040055479366e-09));
  u = vmla(u, s, vcast_vd_d(-2.75573144028847567498567e-07));
  u = vmla(u, s, vcast_vd_d(2.48015872890001867311915e-05));
  u = vmla(u, s, vcast_vd_d(-0.00138888888888714019282329));
  u = vmla(u, s, vcast_vd_d(0.0416666666666665519592062));
  u = vmla(u, s, vcast_vd_d(-0.5));

  ry = vadd(vcast_vd_d(1), vmul(s, u));

  m = vmaski_eq(vandi(q, vcast_vi_i(1)), vcast_vi_i(0));
  r.x = vsel(m, rx, ry);
  r.y = vsel(m, ry, rx);

  m = vmaski_eq(vandi(q, vcast_vi_i(2)), vcast_vi_i(2));
  r.x = vreinterpret_vd_vm(vxorm(vandm(m, vreinterpret_vm_vd(vcast_vd_d(-0.0))), vreinterpret_vm_vd(r.x)));

  m = vmaski_eq(vandi(vaddi(q, vcast_vi_i(1)), vcast_vi_i(2)), vcast_vi_i(2));
  r.y = vreinterpret_vd_vm(vxorm(vandm(m, vreinterpret_vm_vd(vcast_vd_d(-0.0))), vreinterpret_vm_vd(r.y)));

  m = vmask_isinf(d);
  r.x = vsel(m, vcast_vd_d(librtprocess::RT_NAN), r.x);
  r.y = vsel(m, vcast_vd_d(librtprocess::RT_NAN), r.y);

  return r;
}

static INLINE vdouble xtan(vdouble d) {
  vint q;
  vdouble u, s, x;
  vmask m;

  q = vrint_vi_vd(vmul(d, vcast_vd_d(librtprocess::RT_2_PI)));

  u = vcast_vd_vi(q);
  x = vadd(d, vmul(u, vcast_vd_d(-PI4_A*2)));
  x = vadd(x, vmul(u, vcast_vd_d(-PI4_B*2)));
  x = vadd(x, vmul(u, vcast_vd_d(-PI4_C*2)));

  s = vmul(x, x);

  m = vmaski_eq(vandi(q, vcast_vi_i(1)), vcast_vi_i(1));
  x = vsel(m, vneg(x), x);

  u = vcast_vd_d(1.01419718511083373224408e-05);
  u = vmla(u, s, vcast_vd_d(-2.59519791585924697698614e-05));
  u = vmla(u, s, vcast_vd_d(5.23388081915899855325186e-05));
  u = vmla(u, s, vcast_vd_d(-3.05033014433946488225616e-05));
  u = vmla(u, s, vcast_vd_d(7.14707504084242744267497e-05));
  u = vmla(u, s, vcast_vd_d(8.09674518280159187045078e-05));
  u = vmla(u, s, vcast_vd_d(0.000244884931879331847054404));
  u = vmla(u, s, vcast_vd_d(0.000588505168743587154904506));
  u = vmla(u, s, vcast_vd_d(0.00145612788922812427978848));
  u = vmla(u, s, vcast_vd_d(0.00359208743836906619142924));
  u = vmla(u, s, vcast_vd_d(0.00886323944362401618113356));
  u = vmla(u, s, vcast_vd_d(0.0218694882853846389592078));
  u = vmla(u, s, vcast_vd_d(0.0539682539781298417636002));
  u = vmla(u, s, vcast_vd_d(0.133333333333125941821962));
  u = vmla(u, s, vcast_vd_d(0.333333333333334980164153));

  u = vmla(s, vmul(u, x), x);

  u = vsel(m, vrec(u), u);

  u = vsel(vmask_isinf(d), vcast_vd_d(librtprocess::RT_NAN), u);

  return u;
}

static INLINE vdouble atan2k(vdouble y, vdouble x) {
  vdouble s, t, u;
  vint q;
  vmask p;

  q = vseli_lt(x, vcast_vd_d(0), vcast_vi_i(-2), vcast_vi_i(0));
  x = vabs(x);

  q = vseli_lt(x, y, vaddi(q, vcast_vi_i(1)), q);
  p = vmask_lt(x, y);
  s = vsel (p, vneg(x), y);
  t = vmax (x, y);

  s = vdiv(s, t);
  t = vmul(s, s);

  u = vcast_vd_d(-1.88796008463073496563746e-05);
  u = vmla(u, t, vcast_vd_d(0.000209850076645816976906797));
  u = vmla(u, t, vcast_vd_d(-0.00110611831486672482563471));
  u = vmla(u, t, vcast_vd_d(0.00370026744188713119232403));
  u = vmla(u, t, vcast_vd_d(-0.00889896195887655491740809));
  u = vmla(u, t, vcast_vd_d(0.016599329773529201970117));
  u = vmla(u, t, vcast_vd_d(-0.0254517624932312641616861));
  u = vmla(u, t, vcast_vd_d(0.0337852580001353069993897));
  u = vmla(u, t, vcast_vd_d(-0.0407629191276836500001934));
  u = vmla(u, t, vcast_vd_d(0.0466667150077840625632675));
  u = vmla(u, t, vcast_vd_d(-0.0523674852303482457616113));
  u = vmla(u, t, vcast_vd_d(0.0587666392926673580854313));
  u = vmla(u, t, vcast_vd_d(-0.0666573579361080525984562));
  u = vmla(u, t, vcast_vd_d(0.0769219538311769618355029));
  u = vmla(u, t, vcast_vd_d(-0.090908995008245008229153));
  u = vmla(u, t, vcast_vd_d(0.111111105648261418443745));
  u = vmla(u, t, vcast_vd_d(-0.14285714266771329383765));
  u = vmla(u, t, vcast_vd_d(0.199999999996591265594148));
  u = vmla(u, t, vcast_vd_d(-0.333333333333311110369124));

  t = vadd(s, vmul(s, vmul(t, u)));
  t = vadd(t, vmul(vcast_vd_vi(q), vcast_vd_d(librtprocess::RT_PI/2)));

  return t;
}

static INLINE vdouble xatan2(vdouble y, vdouble x) {
  vdouble r = atan2k(vabs(y), x);

  r = vmulsign(r, x);
  r = vsel(vorm(vmask_isinf(x), vmask_eq(x, vcast_vd_d(0))), vsub(vcast_vd_d(librtprocess::RT_PI/2), visinf2(x, vmulsign(vcast_vd_d(librtprocess::RT_PI/2), x))), r);
  r = vsel(vmask_isinf(y), vsub(vcast_vd_d(librtprocess::RT_PI/2), visinf2(x, vmulsign(vcast_vd_d(librtprocess::RT_PI/4), x))), r);
  r = vsel(vmask_eq(y, vcast_vd_d(0)), vsel(vmask_eq(vsign(x), vcast_vd_d(-1.0)), vcast_vd_d(librtprocess::RT_PI), vcast_vd_d(0)), r);

  return vsel(vorm(vmask_isnan(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_NAN), vmulsign(r, y));
}

static INLINE vdouble xasin(vdouble d) {
  vdouble x, y;
  x = vadd(vcast_vd_d(1), d);
  y = vsub(vcast_vd_d(1), d);
  x = vmul(x, y);
  x = vsqrt(x);
  x = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), atan2k(vabs(d), x));
  return vmulsign(x, d);
}

static INLINE vdouble xacos(vdouble d) {
  vdouble x, y;
  x = vadd(vcast_vd_d(1), d);
  y = vsub(vcast_vd_d(1), d);
  x = vmul(x, y);
  x = vsqrt(x);
  x = vmulsign(atan2k(x, vabs(d)), d);
  y = (vdouble)vandm(vmask_lt(d, vcast_vd_d(0)), (vmask)vcast_vd_d(librtprocess::RT_PI));
  x = vadd(x, y);
  return x;
}

static INLINE vdouble xatan(vdouble s) {
  vdouble t, u;
  vint q;

  q = vseli_lt(s, vcast_vd_d(0), vcast_vi_i(2), vcast_vi_i(0));
  s = vabs(s);

  q = vseli_lt(vcast_vd_d(1), s, vaddi(q, vcast_vi_i(1)), q);
  s = vsel(vmask_lt(vcast_vd_d(1), s), vdiv(vcast_vd_d(1), s), s);

  t = vmul(s, s);

  u = vcast_vd_d(-1.88796008463073496563746e-05);
  u = vmla(u, t, vcast_vd_d(0.000209850076645816976906797));
  u = vmla(u, t, vcast_vd_d(-0.00110611831486672482563471));
  u = vmla(u, t, vcast_vd_d(0.00370026744188713119232403));
  u = vmla(u, t, vcast_vd_d(-0.00889896195887655491740809));
  u = vmla(u, t, vcast_vd_d(0.016599329773529201970117));
  u = vmla(u, t, vcast_vd_d(-0.0254517624932312641616861));
  u = vmla(u, t, vcast_vd_d(0.0337852580001353069993897));
  u = vmla(u, t, vcast_vd_d(-0.0407629191276836500001934));
  u = vmla(u, t, vcast_vd_d(0.0466667150077840625632675));
  u = vmla(u, t, vcast_vd_d(-0.0523674852303482457616113));
  u = vmla(u, t, vcast_vd_d(0.0587666392926673580854313));
  u = vmla(u, t, vcast_vd_d(-0.0666573579361080525984562));
  u = vmla(u, t, vcast_vd_d(0.0769219538311769618355029));
  u = vmla(u, t, vcast_vd_d(-0.090908995008245008229153));
  u = vmla(u, t, vcast_vd_d(0.111111105648261418443745));
  u = vmla(u, t, vcast_vd_d(-0.14285714266771329383765));
  u = vmla(u, t, vcast_vd_d(0.199999999996591265594148));
  u = vmla(u, t, vcast_vd_d(-0.333333333333311110369124));

  t = vadd(s, vmul(s, vmul(t, u)));

  t = vsel(vmaski_eq(vandi(q, vcast_vi_i(1)), vcast_vi_i(1)), vsub(vcast_vd_d(librtprocess::RT_PI/2), t), t);
  t = vsel(vmaski_eq(vandi(q, vcast_vi_i(2)), vcast_vi_i(2)), vneg(t), t);

  return t;
}

static INLINE vdouble xlog(vdouble d) {
  vdouble x, x2;
  vdouble t, m;
  vint e;

  e = vilogbp1(vmul(d, vcast_vd_d(0.7071)));
  m = vldexp(d, vsubi(vcast_vi_i(0), e));

  x = vdiv(vadd(vcast_vd_d(-1), m), vadd(vcast_vd_d(1), m));
  x2 = vmul(x, x);

  t = vcast_vd_d(0.148197055177935105296783);
  t = vmla(t, x2, vcast_vd_d(0.153108178020442575739679));
  t = vmla(t, x2, vcast_vd_d(0.181837339521549679055568));
  t = vmla(t, x2, vcast_vd_d(0.22222194152736701733275));
  t = vmla(t, x2, vcast_vd_d(0.285714288030134544449368));
  t = vmla(t, x2, vcast_vd_d(0.399999999989941956712869));
  t = vmla(t, x2, vcast_vd_d(0.666666666666685503450651));
  t = vmla(t, x2, vcast_vd_d(2));

  x = vadd(vmul(x, t), vmul(vcast_vd_d(0.693147180559945286226764), vcast_vd_vi(e)));

  x = vsel(vmask_ispinf(d), vcast_vd_d(librtprocess::RT_INFINITY), x);
  x = vsel(vmask_gt(vcast_vd_d(0), d), vcast_vd_d(librtprocess::RT_NAN), x);
  x = vsel(vmask_eq(d, vcast_vd_d(0)), vcast_vd_d(-librtprocess::RT_INFINITY), x);

  return x;
}

static INLINE vdouble xexp(vdouble d) {
  vint q = vrint_vi_vd(vmul(d, vcast_vd_d(R_LN2)));
  vdouble s, u;

  s = vadd(d, vmul(vcast_vd_vi(q), vcast_vd_d(-L2U)));
  s = vadd(s, vmul(vcast_vd_vi(q), vcast_vd_d(-L2L)));

  u = vcast_vd_d(2.08860621107283687536341e-09);
  u = vmla(u, s, vcast_vd_d(2.51112930892876518610661e-08));
  u = vmla(u, s, vcast_vd_d(2.75573911234900471893338e-07));
  u = vmla(u, s, vcast_vd_d(2.75572362911928827629423e-06));
  u = vmla(u, s, vcast_vd_d(2.4801587159235472998791e-05));
  u = vmla(u, s, vcast_vd_d(0.000198412698960509205564975));
  u = vmla(u, s, vcast_vd_d(0.00138888888889774492207962));
  u = vmla(u, s, vcast_vd_d(0.00833333333331652721664984));
  u = vmla(u, s, vcast_vd_d(0.0416666666666665047591422));
  u = vmla(u, s, vcast_vd_d(0.166666666666666851703837));
  u = vmla(u, s, vcast_vd_d(0.5));

  u = vadd(vcast_vd_d(1), vadd(s, vmul(vmul(s, s), u)));

  u = vldexp(u, q);

  u = vsel(vmask_isminf(d), vcast_vd_d(0), u);

  return u;
}

static INLINE vdouble2 logk(vdouble d) {
  vdouble2 x, x2;
  vdouble t, m;
  vint e;

  e = vilogbp1(vmul(d, vcast_vd_d(0.7071)));
  m = vldexp(d, vsubi(vcast_vi_i(0), e));

  x = div_dd(add2_ss(vcast_vd_d(-1), m), add2_ss(vcast_vd_d(1), m));
  x2 = squ_d(x);
  x2 = normalize_d(x2);

  t = vcast_vd_d(0.134601987501262130076155);
  t = vmla(t, x2.x, vcast_vd_d(0.132248509032032670243288));
  t = vmla(t, x2.x, vcast_vd_d(0.153883458318096079652524));
  t = vmla(t, x2.x, vcast_vd_d(0.181817427573705403298686));
  t = vmla(t, x2.x, vcast_vd_d(0.222222231326187414840781));
  t = vmla(t, x2.x, vcast_vd_d(0.285714285651261412873718));
  t = vmla(t, x2.x, vcast_vd_d(0.400000000000222439910458));
  t = vmla(t, x2.x, vcast_vd_d(0.666666666666666371239645));

  return add2_dd(mul_ds(dd(vcast_vd_d(0.693147180559945286226764), vcast_vd_d(2.319046813846299558417771e-17)),
		       vcast_vd_vi(e)),
		add2_dd(scale_d(x, vcast_vd_d(2)), mul_ds(mul_dd(x2, x), t)));
}

static INLINE vdouble expk(vdouble2 d) {
  vdouble u = vmul(vadd(d.x, d.y), vcast_vd_d(R_LN2));
  vint q = vrint_vi_vd(u);
  vdouble2 s, t;

  s = add2_ds(d, vmul(vcast_vd_vi(q), vcast_vd_d(-L2U)));
  s = add2_ds(s, vmul(vcast_vd_vi(q), vcast_vd_d(-L2L)));

  q = vrint_vi_vd(vmin(vmax(vcast_vd_d(-2047.49), u), vcast_vd_d(2047.49)));

  s = normalize_d(s);

  u = vcast_vd_d(2.51069683420950419527139e-08);
  u = vmla(u, s.x, vcast_vd_d(2.76286166770270649116855e-07));
  u = vmla(u, s.x, vcast_vd_d(2.75572496725023574143864e-06));
  u = vmla(u, s.x, vcast_vd_d(2.48014973989819794114153e-05));
  u = vmla(u, s.x, vcast_vd_d(0.000198412698809069797676111));
  u = vmla(u, s.x, vcast_vd_d(0.0013888888939977128960529));
  u = vmla(u, s.x, vcast_vd_d(0.00833333333332371417601081));
  u = vmla(u, s.x, vcast_vd_d(0.0416666666665409524128449));
  u = vmla(u, s.x, vcast_vd_d(0.166666666666666740681535));
  u = vmla(u, s.x, vcast_vd_d(0.500000000000000999200722));

  t = add_dd(s, mul_ds(squ_d(s), u));

  t = add_sd(vcast_vd_d(1), t);
  u = vadd(t.x, t.y);
  u = vldexp(u, q);

  return u;
}

static INLINE vdouble xpow(vdouble x, vdouble y) {
#if 1
  vmask yisint = vmask_eq(vcast_vd_vi(vrint_vi_vd(y)), y);
  vmask yisodd = vandm(vmaski_eq(vandi(vrint_vi_vd(y), vcast_vi_i(1)), vcast_vi_i(1)), yisint);

  vdouble result = expk(mul_ds(logk(vabs(x)), y));

  //result = vsel(vmask_isnan(result), vcast_vd_d(librtprocess::RT_INFINITY), result);

  result = vmul(result,
		vsel(vmask_gt(x, vcast_vd_d(0)),
		     vcast_vd_d(1),
		     vsel(yisint,
			  vsel(yisodd,
			       vcast_vd_d(-1),
			       vcast_vd_d(1)),
			  vcast_vd_d(librtprocess::RT_NAN))));

  vdouble efx = vreinterpret_vd_vm(vxorm(vreinterpret_vm_vd(vsub(vabs(x), vcast_vd_d(1))), vsignbit(y)));

  result = vsel(vmask_isinf(y),
		vsel(vmask_lt(efx, vcast_vd_d(0)),
		     vcast_vd_d(0),
		     vsel(vmask_eq(efx, vcast_vd_d(0)),
			  vcast_vd_d(1.0),
			  vcast_vd_d(librtprocess::RT_INFINITY))),
		result);

  result = vsel(vorm(vmask_isinf(x), vmask_eq(x, vcast_vd_d(0))),
		vmul(vsel(yisodd, vsign(x), vcast_vd_d(1)),
		     vsel(vmask_lt(vsel(vmask_eq(x, vcast_vd_d(0)), vneg(y), y), vcast_vd_d(0)),
			  vcast_vd_d(0),
			  vcast_vd_d(librtprocess::RT_INFINITY))),
		result);

  result = vsel(vorm(vmask_isnan(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_NAN), result);

  result = vsel(vorm(vmask_eq(y, vcast_vd_d(0)), vmask_eq(x, vcast_vd_d(1))), vcast_vd_d(1), result);

  return result;
#else
  return expk(mul_ds(logk(x), y));
#endif
}

static INLINE vdouble2 expk2(vdouble2 d) {
  vdouble u = vmul(vadd(d.x, d.y), vcast_vd_d(R_LN2));
  vint q = vrint_vi_vd(u);
  vdouble2 s, t;

  s = add2_ds(d, vmul(vcast_vd_vi(q), vcast_vd_d(-L2U)));
  s = add2_ds(s, vmul(vcast_vd_vi(q), vcast_vd_d(-L2L)));

  q = vrint_vi_vd(vmin(vmax(vcast_vd_d(-2047.49), u), vcast_vd_d(2047.49)));

  s = normalize_d(s);

  u = vcast_vd_d(2.51069683420950419527139e-08);
  u = vmla(u, s.x, vcast_vd_d(2.76286166770270649116855e-07));
  u = vmla(u, s.x, vcast_vd_d(2.75572496725023574143864e-06));
  u = vmla(u, s.x, vcast_vd_d(2.48014973989819794114153e-05));
  u = vmla(u, s.x, vcast_vd_d(0.000198412698809069797676111));
  u = vmla(u, s.x, vcast_vd_d(0.0013888888939977128960529));
  u = vmla(u, s.x, vcast_vd_d(0.00833333333332371417601081));
  u = vmla(u, s.x, vcast_vd_d(0.0416666666665409524128449));
  u = vmla(u, s.x, vcast_vd_d(0.166666666666666740681535));
  u = vmla(u, s.x, vcast_vd_d(0.500000000000000999200722));

  t = add_dd(s, mul_ds(squ_d(s), u));

  t = add_sd(vcast_vd_d(1), t);

  return dd(vldexp(t.x, q), vldexp(t.y, q));
}

static INLINE vdouble xsinh(vdouble x) {
  vdouble y = vabs(x);
  vdouble2 d = expk2(dd(y, vcast_vd_d(0)));
  d = add2_dd(d, div_dd(dd(vcast_vd_d(-1), vcast_vd_d(0)), d));
  y = vmul(vadd(d.x, d.y), vcast_vd_d(0.5));

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_INFINITY), y);
  y = vmulsign(y, x);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble xcosh(vdouble x) {
  vdouble2 d = expk2(dd(x, vcast_vd_d(0)));
  d = add2_dd(d, div_dd(dd(vcast_vd_d(1), vcast_vd_d(0)), d));
  vdouble y = vmul(vadd(d.x, d.y), vcast_vd_d(0.5));

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_INFINITY), y);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble xtanh(vdouble x) {
  vdouble y = vabs(x);
  vdouble2 d = expk2(dd(y, vcast_vd_d(0)));
  vdouble2 e = div_dd(dd(vcast_vd_d(1), vcast_vd_d(0)), d);
  d = div_dd(add2_dd(d, scale_d(e, vcast_vd_d(-1))), add2_dd(d, e));
  y = d.x + d.y;

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(1.0), y);
  y = vmulsign(y, x);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble2 logk2(vdouble2 d) {
  vdouble2 x, x2, m;
  vdouble t;
  vint e;

  d = normalize_d(d);
  e = vilogbp1(vmul(d.x, vcast_vd_d(0.7071)));
  m = scale_d(d, vldexp(vcast_vd_d(1), vsubi(vcast_vi_i(0), e)));

  x = div_dd(add2_ds(m, vcast_vd_d(-1)), add2_ds(m, vcast_vd_d(1)));
  x2 = squ_d(x);
  x2 = normalize_d(x2);

  t = vcast_vd_d(0.134601987501262130076155);
  t = vmla(t, x2.x, vcast_vd_d(0.132248509032032670243288));
  t = vmla(t, x2.x, vcast_vd_d(0.153883458318096079652524));
  t = vmla(t, x2.x, vcast_vd_d(0.181817427573705403298686));
  t = vmla(t, x2.x, vcast_vd_d(0.222222231326187414840781));
  t = vmla(t, x2.x, vcast_vd_d(0.285714285651261412873718));
  t = vmla(t, x2.x, vcast_vd_d(0.400000000000222439910458));
  t = vmla(t, x2.x, vcast_vd_d(0.666666666666666371239645));

  return add2_dd(mul_ds(dd(vcast_vd_d(0.693147180559945286226764), vcast_vd_d(2.319046813846299558417771e-17)),
		       vcast_vd_vi(e)),
		add2_dd(scale_d(x, vcast_vd_d(2)), mul_ds(mul_dd(x2, x), t)));
}

static INLINE vdouble xasinh(vdouble x) {
  vdouble y = vabs(x);
  vdouble2 d = logk2(add2_ds(sqrt_d(add2_ds(mul_ss(y, y),  vcast_vd_d(1))), y));
  y = vadd(d.x, d.y);

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_INFINITY), y);
  y = vmulsign(y, x);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble xacosh(vdouble x) {
  vdouble2 d = logk2(add2_ds(sqrt_d(add2_ds(mul_ss(x, x), vcast_vd_d(-1))), x));
  vdouble y = vadd(d.x, d.y);

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_INFINITY), y);
  y = vsel(vmask_eq(x, vcast_vd_d(1.0)), vcast_vd_d(0.0), y);
  y = vsel(vmask_lt(x, vcast_vd_d(1.0)), vcast_vd_d(librtprocess::RT_NAN), y);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble xatanh(vdouble x) {
  vdouble y = vabs(x);
  vdouble2 d = logk2(div_dd(add2_ss(vcast_vd_d(1), y), add2_ss(vcast_vd_d(1), -y)));
  y = vsel(vmask_gt(y, vcast_vd_d(1.0)), vcast_vd_d(librtprocess::RT_NAN), vsel(vmask_eq(y, vcast_vd_d(1.0)), vcast_vd_d(librtprocess::RT_INFINITY), vmul(vadd(d.x, d.y), vcast_vd_d(0.5))));

  y = vsel(vorm(vmask_isinf(x), vmask_isnan(y)), vcast_vd_d(librtprocess::RT_NAN), y);
  y = vmulsign(y, x);
  y = vsel(vmask_isnan(x), vcast_vd_d(librtprocess::RT_NAN), y);

  return y;
}

static INLINE vdouble xcbrt(vdouble d) {
  vdouble x, y, q = vcast_vd_d(1.0);
  vint e, qu, re;
  vdouble t;

  e = vilogbp1(vabs(d));
  d = vldexp(d, vsubi(vcast_vi_i(0), e));

  t = vadd(vcast_vd_vi(e), vcast_vd_d(6144));
  qu = vtruncate_vi_vd(vdiv(t, vcast_vd_d(3)));
  re = vtruncate_vi_vd(vsub(t, vmul(vcast_vd_vi(qu), vcast_vd_d(3))));

  q = vsel(vmaski_eq(re, vcast_vi_i(1)), vcast_vd_d(1.2599210498948731647672106), q);
  q = vsel(vmaski_eq(re, vcast_vi_i(2)), vcast_vd_d(1.5874010519681994747517056), q);
  q = vldexp(q, vsubi(qu, vcast_vi_i(2048)));

  q = vmulsign(q, d);

  d = vabs(d);

  x = vcast_vd_d(-0.640245898480692909870982);
  x = vmla(x, d, vcast_vd_d(2.96155103020039511818595));
  x = vmla(x, d, vcast_vd_d(-5.73353060922947843636166));
  x = vmla(x, d, vcast_vd_d(6.03990368989458747961407));
  x = vmla(x, d, vcast_vd_d(-3.85841935510444988821632));
  x = vmla(x, d, vcast_vd_d(2.2307275302496609725722));

  y = vmul(x, x); y = vmul(y, y); x = vsub(x, vmul(vmla(d, y, vneg(x)), vcast_vd_d(1.0 / 3.0)));
  y = vmul(vmul(d, x), x);
  y = vmul(vsub(y, vmul(vmul(vcast_vd_d(2.0 / 3.0), y), vmla(y, x, vcast_vd_d(-1.0)))), q);

  return y;
}

static INLINE vdouble xexp2(vdouble a) {
  vdouble u = expk(mul_ds(dd(vcast_vd_d(0.69314718055994528623), vcast_vd_d(2.3190468138462995584e-17)), a));
  u = vsel(vmask_ispinf(a), vcast_vd_d(librtprocess::RT_INFINITY), u);
  u = vsel(vmask_isminf(a), vcast_vd_d(0), u);
  return u;
}

static INLINE vdouble xexp10(vdouble a) {
  vdouble u = expk(mul_ds(dd(vcast_vd_d(2.3025850929940459011), vcast_vd_d(-2.1707562233822493508e-16)), a));
  u = vsel(vmask_ispinf(a), vcast_vd_d(librtprocess::RT_INFINITY), u);
  u = vsel(vmask_isminf(a), vcast_vd_d(0), u);
  return u;
}

static INLINE vdouble xexpm1(vdouble a) {
  vdouble2 d = add2_ds(expk2(dd(a, vcast_vd_d(0))), vcast_vd_d(-1.0));
  vdouble x = d.x + d.y;
  x = vsel(vmask_ispinf(a), vcast_vd_d(librtprocess::RT_INFINITY), x);
  x = vsel(vmask_isminf(a), vcast_vd_d(-1), x);
  return x;
}

static INLINE vdouble xlog10(vdouble a) {
  vdouble2 d = mul_dd(logk(a), dd(vcast_vd_d(0.43429448190325176116), vcast_vd_d(6.6494347733425473126e-17)));
  vdouble x = d.x + d.y;

  x = vsel(vmask_ispinf(a), vcast_vd_d(librtprocess::RT_INFINITY), x);
  x = vsel(vmask_gt(vcast_vd_d(0), a), vcast_vd_d(librtprocess::RT_NAN), x);
  x = vsel(vmask_eq(a, vcast_vd_d(0)), vcast_vd_d(-librtprocess::RT_INFINITY), x);

  return x;
}

static INLINE vdouble xlog1p(vdouble a) {
  vdouble2 d = logk2(add2_ss(a, vcast_vd_d(1)));
  vdouble x = d.x + d.y;

  x = vsel(vmask_ispinf(a), vcast_vd_d(librtprocess::RT_INFINITY), x);
  x = vsel(vmask_gt(vcast_vd_d(-1), a), vcast_vd_d(librtprocess::RT_NAN), x);
  x = vsel(vmask_eq(a, vcast_vd_d(-1)), vcast_vd_d(-librtprocess::RT_INFINITY), x);

  return x;
}

//

typedef struct {
  vfloat x, y;
} vfloat2;

static INLINE vfloat vabsf(vfloat f) { return (vfloat)vandnotm((vmask)vcast_vf_f(-0.0f), (vmask)f); }
static INLINE vfloat vnegf(vfloat f) { return (vfloat)vxorm((vmask)f, (vmask)vcast_vf_f(-0.0f)); }

#ifdef __SSE4_1__
	// only one instruction when using SSE4.1
	static INLINE vfloat vself(vmask mask, vfloat x, vfloat y) {
		return _mm_blendv_ps(y,x,(vfloat)mask);
	}

	static INLINE vint vselc(vmask mask, vint x, vint y) {
		return _mm_blendv_epi8(y,x,mask);
	}

#else
	// three instructions when using SSE2
	static INLINE vfloat vself(vmask mask, vfloat x, vfloat y) {
		return (vfloat)vorm(vandm(mask, (vmask)x), vandnotm(mask, (vmask)y));
	}

	static INLINE vint vselc(vmask mask, vint x, vint y) {
	    return vorm(vandm(mask, (vmask)x), vandnotm(mask, (vmask)y));
	}
#endif

static INLINE vfloat vselfzero(vmask mask, vfloat x) {
     // returns value of x if corresponding mask bits are 1, else returns 0
     // faster than vself(mask, x, ZEROV)
    return _mm_and_ps((vfloat)mask, x);
}
static INLINE vfloat vselfnotzero(vmask mask, vfloat x) {
    // returns value of x if corresponding mask bits are 0, else returns 0
    // faster than vself(mask, ZEROV, x)
    return _mm_andnot_ps((vfloat)mask, x);
}

static INLINE vint vselizero(vmask mask, vint x) {
     // returns value of x if corresponding mask bits are 1, else returns 0
     // faster than vselc(mask, x, ZEROV)
    return _mm_and_si128(mask, x);
}
static INLINE vint vselinotzero(vmask mask, vint x) {
    // returns value of x if corresponding mask bits are 0, else returns 0
    // faster than vselc(mask, ZEROV, x)
    return _mm_andnot_si128(mask, x);
}

static INLINE vint2 vseli2_lt(vfloat f0, vfloat f1, vint2 x, vint2 y) {
  vint2 m2 = vcast_vi2_vm(vmaskf_lt(f0, f1));
  return vori2(vandi2(m2, x), vandnoti2(m2, y));
}

static INLINE vmask vsignbitf(vfloat f) {
  return vandm((vmask)f, (vmask)vcast_vf_f(-0.0f));
}

static INLINE vfloat vmulsignf(vfloat x, vfloat y) {
  return (vfloat)vxorm((vmask)x, vsignbitf(y));
}

static INLINE vfloat vsignf(vfloat f) {
  return (vfloat)vorm((vmask)vcast_vf_f(1.0f), vandm((vmask)vcast_vf_f(-0.0f), (vmask)f));
}

static INLINE vmask vmaskf_isinf(vfloat d) { return vmaskf_eq(vabsf(d), vcast_vf_f(INFINITYf)); }
static INLINE vmask vmaskf_ispinf(vfloat d) { return vmaskf_eq(d, vcast_vf_f(INFINITYf)); }
static INLINE vmask vmaskf_isminf(vfloat d) { return vmaskf_eq(d, vcast_vf_f(-INFINITYf)); }
static INLINE vmask vmaskf_isnan(vfloat d) { return vmaskf_neq(d, d); }
// the following is equivalent to vorm(vmaskf_isnan(a), vmaskf_isnan(b)), but faster
static INLINE vmask vmaskf_isnan(vfloat a, vfloat b) { return (vmask)_mm_cmpunord_ps(a, b); }
static INLINE vfloat visinf2f(vfloat d, vfloat m) { return (vfloat)vandm(vmaskf_isinf(d), vorm(vsignbitf(d), (vmask)m)); }
static INLINE vfloat visinff(vfloat d) { return visinf2f(d, vcast_vf_f(1.0f)); }

static INLINE vint2 vilogbp1f(vfloat d) {
  vmask m = vmaskf_lt(d, vcast_vf_f(5.421010862427522E-20f));
  d = vself(m, vmulf(vcast_vf_f(1.8446744073709552E19f), d), d);
  vint2 q = vandi2(vsrli2(vcast_vi2_vm(vreinterpret_vm_vf(d)), 23), vcast_vi2_i(0xff));
  q = vsubi2(q, vseli2(m, vcast_vi2_i(64 + 0x7e), vcast_vi2_i(0x7e)));
  return q;
}

static INLINE vfloat vldexpf(vfloat x, vint2 q) {
  vfloat u;
  vint2 m = vsrai2(q, 31);
  m = vslli2(vsubi2(vsrai2(vaddi2(m, q), 6), m), 4);
  q = vsubi2(q, vslli2(m, 2));
  u = vreinterpret_vf_vm(vcast_vm_vi2(vslli2(vaddi2(m, vcast_vi2_i(0x7f)), 23)));
  x = vmulf(vmulf(vmulf(vmulf(x, u), u), u), u);
  u = vreinterpret_vf_vm(vcast_vm_vi2(vslli2(vaddi2(q, vcast_vi2_i(0x7f)), 23)));
  return vmulf(x, u);
}

static INLINE vfloat xsinf(vfloat d) {
  vint2 q;
  vfloat u, s;

  q = vrint_vi2_vf(vmulf(d, vcast_vf_f((float)librtprocess::RT_1_PI)));

  u = vcast_vf_vi2(q);
  d = vmlaf(u, vcast_vf_f(-PI4_Af*4), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Bf*4), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Cf*4), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Df*4), d);

  s = vmulf(d, d);

  d = vself(vmaski2_eq(vandi2(q, vcast_vi2_i(1)), vcast_vi2_i(1)), vnegf(d), d);

  u = vcast_vf_f(2.6083159809786593541503e-06f);
  u = vmlaf(u, s, vcast_vf_f(-0.0001981069071916863322258f));
  u = vmlaf(u, s, vcast_vf_f(0.00833307858556509017944336f));
  u = vmlaf(u, s, vcast_vf_f(-0.166666597127914428710938f));

  u = vmlaf(s, vmulf(u, d), d);

  return u;
}

static INLINE vfloat xcosf(vfloat d) {
  vint2 q;
  vfloat u, s;

  q = vrint_vi2_vf(vsubf(vmulf(d, vcast_vf_f((float)librtprocess::RT_1_PI)), vcast_vf_f(0.5f)));
  q = vaddi2(vaddi2(q, q), vcast_vi2_i(1));

  u = vcast_vf_vi2(q);
  d = vmlaf(u, vcast_vf_f(-PI4_Af*2), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Bf*2), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Cf*2), d);
  d = vmlaf(u, vcast_vf_f(-PI4_Df*2), d);

  s = vmulf(d, d);

  d = vself(vmaski2_eq(vandi2(q, vcast_vi2_i(2)), vcast_vi2_i(2)), d, vnegf(d));

  u = vcast_vf_f(2.6083159809786593541503e-06f);
  u = vmlaf(u, s, vcast_vf_f(-0.0001981069071916863322258f));
  u = vmlaf(u, s, vcast_vf_f(0.00833307858556509017944336f));
  u = vmlaf(u, s, vcast_vf_f(-0.166666597127914428710938f));

  u = vmlaf(s, vmulf(u, d), d);

  return u;
}

static INLINE vfloat2 xsincosf(vfloat d) {
  vint2 q;
  vmask m;
  vfloat u, s, t, rx, ry;
  vfloat2 r;

  q = vrint_vi2_vf(vmulf(d, vcast_vf_f((float)librtprocess::RT_2_PI)));

  s = d;

  u = vcast_vf_vi2(q);
  s = vmlaf(u, vcast_vf_f(-PI4_Af*2), s);
  s = vmlaf(u, vcast_vf_f(-PI4_Bf*2), s);
  s = vmlaf(u, vcast_vf_f(-PI4_Cf*2), s);
  s = vmlaf(u, vcast_vf_f(-PI4_Df*2), s);

  t = s;

  s = vmulf(s, s);

  u = vcast_vf_f(-0.000195169282960705459117889f);
  u = vmlaf(u, s, vcast_vf_f(0.00833215750753879547119141f));
  u = vmlaf(u, s, vcast_vf_f(-0.166666537523269653320312f));
  u = vmulf(vmulf(u, s), t);

  rx = vaddf(t, u);

  u = vcast_vf_f(-2.71811842367242206819355e-07f);
  u = vmlaf(u, s, vcast_vf_f(2.47990446951007470488548e-05f));
  u = vmlaf(u, s, vcast_vf_f(-0.00138888787478208541870117f));
  u = vmlaf(u, s, vcast_vf_f(0.0416666641831398010253906f));
  u = vmlaf(u, s, vcast_vf_f(-0.5));

  ry = vaddf(vcast_vf_f(1), vmulf(s, u));

  m = vmaski2_eq(vandi2(q, vcast_vi2_i(1)), vcast_vi2_i(0));
  r.x = vself(m, rx, ry);
  r.y = vself(m, ry, rx);

  m = vmaski2_eq(vandi2(q, vcast_vi2_i(2)), vcast_vi2_i(2));
  r.x = vreinterpret_vf_vm(vxorm(vandm(m, vreinterpret_vm_vf(vcast_vf_f(-0.0))), vreinterpret_vm_vf(r.x)));

  m = vmaski2_eq(vandi2(vaddi2(q, vcast_vi2_i(1)), vcast_vi2_i(2)), vcast_vi2_i(2));
  r.y = vreinterpret_vf_vm(vxorm(vandm(m, vreinterpret_vm_vf(vcast_vf_f(-0.0))), vreinterpret_vm_vf(r.y)));

  m = vmaskf_isinf(d);
  r.x = vself(m, vcast_vf_f(librtprocess::RT_NAN), r.x);
  r.y = vself(m, vcast_vf_f(librtprocess::RT_NAN), r.y);

  return r;
}

static INLINE vfloat xtanf(vfloat d) {
  vint2 q;
  vmask m;
  vfloat u, s, x;

  q = vrint_vi2_vf(vmulf(d, vcast_vf_f((float)(2 * librtprocess::RT_1_PI))));

  x = d;

  u = vcast_vf_vi2(q);
  x = vmlaf(u, vcast_vf_f(-PI4_Af*2), x);
  x = vmlaf(u, vcast_vf_f(-PI4_Bf*2), x);
  x = vmlaf(u, vcast_vf_f(-PI4_Cf*2), x);
  x = vmlaf(u, vcast_vf_f(-PI4_Df*2), x);

  s = vmulf(x, x);

  m = vmaski2_eq(vandi2(q, vcast_vi2_i(1)), vcast_vi2_i(1));
  x = vself(m, vnegf(x), x);

  u = vcast_vf_f(0.00927245803177356719970703f);
  u = vmlaf(u, s, vcast_vf_f(0.00331984995864331722259521f));
  u = vmlaf(u, s, vcast_vf_f(0.0242998078465461730957031f));
  u = vmlaf(u, s, vcast_vf_f(0.0534495301544666290283203f));
  u = vmlaf(u, s, vcast_vf_f(0.133383005857467651367188f));
  u = vmlaf(u, s, vcast_vf_f(0.333331853151321411132812f));

  u = vmlaf(s, vmulf(u, x), x);

  u = vself(m, vrecf(u), u);

  u = vself(vmaskf_isinf(d), vcast_vf_f(NANf), u);

  return u;
}

static INLINE vfloat xatanf(vfloat s) {
  vfloat t, u;
  vint2 q;

  q = vseli2_lt(s, vcast_vf_f(0.0f), vcast_vi2_i(2), vcast_vi2_i(0));
  s = vabsf(s);

  q = vseli2_lt(vcast_vf_f(1.0f), s, vaddi2(q, vcast_vi2_i(1)), q);
  s = vself(vmaskf_lt(vcast_vf_f(1.0f), s), vdivf(vcast_vf_f(1.0f), s), s);

  t = vmulf(s, s);

  u = vcast_vf_f(0.00282363896258175373077393f);
  u = vmlaf(u, t, vcast_vf_f(-0.0159569028764963150024414f));
  u = vmlaf(u, t, vcast_vf_f(0.0425049886107444763183594f));
  u = vmlaf(u, t, vcast_vf_f(-0.0748900920152664184570312f));
  u = vmlaf(u, t, vcast_vf_f(0.106347933411598205566406f));
  u = vmlaf(u, t, vcast_vf_f(-0.142027363181114196777344f));
  u = vmlaf(u, t, vcast_vf_f(0.199926957488059997558594f));
  u = vmlaf(u, t, vcast_vf_f(-0.333331018686294555664062f));

  t = vaddf(s, vmulf(s, vmulf(t, u)));

  t = vself(vmaski2_eq(vandi2(q, vcast_vi2_i(1)), vcast_vi2_i(1)), vsubf(vcast_vf_f((float)(librtprocess::RT_PI/2)), t), t);
  t = vself(vmaski2_eq(vandi2(q, vcast_vi2_i(2)), vcast_vi2_i(2)), vnegf(t), t);

  return t;
}

static INLINE vfloat atan2kf(vfloat y, vfloat x) {
  vfloat s, t, u;
  vint2 q;
  vmask p;

  q = vseli2_lt(x, vcast_vf_f(0.0f), vcast_vi2_i(-2), vcast_vi2_i(0));
  x = vabsf(x);

  q = vseli2_lt(x, y, vaddi2(q, vcast_vi2_i(1)), q);
  p = vmaskf_lt(x, y);
  s = vself(p, vnegf(x), y);
  t = vmaxf(x, y);

  s = vdivf(s, t);
  t = vmulf(s, s);

  u = vcast_vf_f(0.00282363896258175373077393f);
  u = vmlaf(u, t, vcast_vf_f(-0.0159569028764963150024414f));
  u = vmlaf(u, t, vcast_vf_f(0.0425049886107444763183594f));
  u = vmlaf(u, t, vcast_vf_f(-0.0748900920152664184570312f));
  u = vmlaf(u, t, vcast_vf_f(0.106347933411598205566406f));
  u = vmlaf(u, t, vcast_vf_f(-0.142027363181114196777344f));
  u = vmlaf(u, t, vcast_vf_f(0.199926957488059997558594f));
  u = vmlaf(u, t, vcast_vf_f(-0.333331018686294555664062f));

  t = vaddf(s, vmulf(s, vmulf(t, u)));
  t = vaddf(t, vmulf(vcast_vf_vi2(q), vcast_vf_f((float)(librtprocess::RT_PI/2))));

  return t;
}

static INLINE vfloat xatan2f(vfloat y, vfloat x) {
  vfloat r = atan2kf(vabsf(y), x);

  r = vmulsignf(r, x);
  r = vself(vorm(vmaskf_isinf(x), vmaskf_eq(x, vcast_vf_f(0.0f))), vsubf(vcast_vf_f((float)(librtprocess::RT_PI/2)), visinf2f(x, vmulsignf(vcast_vf_f((float)(librtprocess::RT_PI/2)), x))), r);
  r = vself(vmaskf_isinf(y), vsubf(vcast_vf_f((float)(librtprocess::RT_PI/2)), visinf2f(x, vmulsignf(vcast_vf_f((float)(librtprocess::RT_PI/4)), x))), r);
  r = vself(vmaskf_eq(y, vcast_vf_f(0.0f)), vselfzero(vmaskf_eq(vsignf(x), vcast_vf_f(-1.0f)), vcast_vf_f((float)librtprocess::RT_PI)), r);

  return vself(vmaskf_isnan(x, y), vcast_vf_f(NANf), vmulsignf(r, y));
}

static INLINE vfloat xasinf(vfloat d) {
  vfloat x, y;
  x = vaddf(vcast_vf_f(1.0f), d);
  y = vsubf(vcast_vf_f(1.0f), d);
  x = vmulf(x, y);
  x = vsqrtf(x);
  x = vself(vmaskf_isnan(x), vcast_vf_f(NANf), atan2kf(vabsf(d), x));
  return vmulsignf(x, d);
}

static INLINE vfloat xacosf(vfloat d) {
  vfloat x, y;
  x = vaddf(vcast_vf_f(1.0f), d);
  y = vsubf(vcast_vf_f(1.0f), d);
  x = vmulf(x, y);
  x = vsqrtf(x);
  x = vmulsignf(atan2kf(x, vabsf(d)), d);
  y = (vfloat)vandm(vmaskf_lt(d, vcast_vf_f(0.0f)), (vmask)vcast_vf_f((float)librtprocess::RT_PI));
  x = vaddf(x, y);
  return x;
}

static INLINE vfloat xlogf(vfloat d) {
  vfloat x, x2, t, m;
  vint2 e;

  e = vilogbp1f(vmulf(d, vcast_vf_f(0.7071f)));
  m = vldexpf(d, vsubi2(vcast_vi2_i(0), e));

  x = vdivf(vaddf(vcast_vf_f(-1.0f), m), vaddf(vcast_vf_f(1.0f), m));
  x2 = vmulf(x, x);

  t = vcast_vf_f(0.2371599674224853515625f);
  t = vmlaf(t, x2, vcast_vf_f(0.285279005765914916992188f));
  t = vmlaf(t, x2, vcast_vf_f(0.400005519390106201171875f));
  t = vmlaf(t, x2, vcast_vf_f(0.666666567325592041015625f));
  t = vmlaf(t, x2, vcast_vf_f(2.0f));

  x = vaddf(vmulf(x, t), vmulf(vcast_vf_f(0.693147180559945286226764f), vcast_vf_vi2(e)));

  x = vself(vmaskf_ispinf(d), vcast_vf_f(INFINITYf), x);
  x = vself(vmaskf_gt(vcast_vf_f(0), d), vcast_vf_f(NANf), x);
  x = vself(vmaskf_eq(d, vcast_vf_f(0)), vcast_vf_f(-INFINITYf), x);

  return x;
}

static INLINE vfloat xlogf0(vfloat d) {
  vfloat x, x2, t, m;
  vint2 e;

  e = vilogbp1f(vmulf(d, vcast_vf_f(0.7071f)));
  m = vldexpf(d, vsubi2(vcast_vi2_i(0), e));

  x = vdivf(vaddf(vcast_vf_f(-1.0f), m), vaddf(vcast_vf_f(1.0f), m));
  x2 = vmulf(x, x);

  t = vcast_vf_f(0.2371599674224853515625f);
  t = vmlaf(t, x2, vcast_vf_f(0.285279005765914916992188f));
  t = vmlaf(t, x2, vcast_vf_f(0.400005519390106201171875f));
  t = vmlaf(t, x2, vcast_vf_f(0.666666567325592041015625f));
  t = vmlaf(t, x2, vcast_vf_f(2.0f));

  x = vaddf(vmulf(x, t), vmulf(vcast_vf_f(0.693147180559945286226764f), vcast_vf_vi2(e)));

  x = vself(vmaskf_ispinf(d), vcast_vf_f(0), x);
  x = vself(vmaskf_gt(vcast_vf_f(0), d), vcast_vf_f(0), x);
  x = vself(vmaskf_eq(d, vcast_vf_f(0)), vcast_vf_f(0), x);

  return x;
}

static INLINE vfloat xlogfNoCheck(vfloat d) { // this version does not check input values. Use it only when you know the input values are > 0 e.g. when filling a lookup table
  vfloat x, x2, t, m;
  vint2 e;

  e = vilogbp1f(vmulf(d, vcast_vf_f(0.7071f)));
  m = vldexpf(d, vsubi2(vcast_vi2_i(0), e));

  x = vdivf(vaddf(vcast_vf_f(-1.0f), m), vaddf(vcast_vf_f(1.0f), m));
  x2 = vmulf(x, x);

  t = vcast_vf_f(0.2371599674224853515625f);
  t = vmlaf(t, x2, vcast_vf_f(0.285279005765914916992188f));
  t = vmlaf(t, x2, vcast_vf_f(0.400005519390106201171875f));
  t = vmlaf(t, x2, vcast_vf_f(0.666666567325592041015625f));
  t = vmlaf(t, x2, vcast_vf_f(2.0f));

  return vaddf(vmulf(x, t), vmulf(vcast_vf_f(0.693147180559945286226764f), vcast_vf_vi2(e)));

}

static INLINE vfloat xexpf(vfloat d) {
  vint2 q = vrint_vi2_vf(vmulf(d, vcast_vf_f(R_LN2f)));
  vfloat s, u;

  s = vmlaf(vcast_vf_vi2(q), vcast_vf_f(-L2Uf),d);
  s = vmlaf(vcast_vf_vi2(q), vcast_vf_f(-L2Lf),s);

  u = vcast_vf_f(0.00136324646882712841033936f);
  u = vmlaf(u, s, vcast_vf_f(0.00836596917361021041870117f));
  u = vmlaf(u, s, vcast_vf_f(0.0416710823774337768554688f));
  u = vmlaf(u, s, vcast_vf_f(0.166665524244308471679688f));
  u = vmlaf(u, s, vcast_vf_f(0.499999850988388061523438f));

  u = vaddf(vcast_vf_f(1.0f), vmlaf(vmulf(s, s), u, s));

  u = vldexpf(u, q);

  // -104.0
  return vselfnotzero(vmaskf_gt(vcast_vf_f(-104.f), d), u);
}

static INLINE vfloat xexpfNoCheck(vfloat d) { // this version does not check input values. Use it only when you know the input values are > -104.f e.g. when filling a lookup table
  vint2 q = vrint_vi2_vf(vmulf(d, vcast_vf_f(R_LN2f)));
  vfloat s, u;

  s = vmlaf(vcast_vf_vi2(q), vcast_vf_f(-L2Uf),d);
  s = vmlaf(vcast_vf_vi2(q), vcast_vf_f(-L2Lf),s);

  u = vcast_vf_f(0.00136324646882712841033936f);
  u = vmlaf(u, s, vcast_vf_f(0.00836596917361021041870117f));
  u = vmlaf(u, s, vcast_vf_f(0.0416710823774337768554688f));
  u = vmlaf(u, s, vcast_vf_f(0.166665524244308471679688f));
  u = vmlaf(u, s, vcast_vf_f(0.499999850988388061523438f));

  u = vaddf(vcast_vf_f(1.0f), vmlaf(vmulf(s, s), u, s));

  return vldexpf(u, q);
}

static INLINE vfloat xcbrtf(vfloat d) {
  vfloat x, y, q = vcast_vf_f(1.0), t;
  vint2 e, qu, re;

  e = vilogbp1f(vabsf(d));
  d = vldexpf(d, vsubi2(vcast_vi2_i(0), e));

  t = vaddf(vcast_vf_vi2(e), vcast_vf_f(6144));
  qu = vtruncate_vi2_vf(vdivf(t, vcast_vf_f(3)));
  re = vtruncate_vi2_vf(vsubf(t, vmulf(vcast_vf_vi2(qu), vcast_vf_f(3))));

  q = vself(vmaski2_eq(re, vcast_vi2_i(1)), vcast_vf_f(1.2599210498948731647672106f), q);
  q = vself(vmaski2_eq(re, vcast_vi2_i(2)), vcast_vf_f(1.5874010519681994747517056f), q);
  q = vldexpf(q, vsubi2(qu, vcast_vi2_i(2048)));

  q = vmulsignf(q, d);
  d = vabsf(d);

  x = vcast_vf_f(-0.601564466953277587890625f);
  x = vmlaf(x, d, vcast_vf_f(2.8208892345428466796875f));
  x = vmlaf(x, d, vcast_vf_f(-5.532182216644287109375f));
  x = vmlaf(x, d, vcast_vf_f(5.898262500762939453125f));
  x = vmlaf(x, d, vcast_vf_f(-3.8095417022705078125f));
  x = vmlaf(x, d, vcast_vf_f(2.2241256237030029296875f));

  y = vmulf(vmulf(d, x), x);
  y = vmulf(vsubf(y, vmulf(vmulf(vcast_vf_f(2.0f / 3.0f), y), vmlaf(y, x, vcast_vf_f(-1.0f)))), q);

  return y;
}

static INLINE vfloat LIMV( vfloat a, vfloat b, vfloat c ) {
return vmaxf( b, vminf(a,c));
}

static INLINE vfloat SQRV(vfloat a){
	return a * a;
}

static inline void vswap( vmask condition, vfloat &a, vfloat &b) {
    // conditional swap the elements of two vfloats
    vfloat temp = vself(condition, a, b); // the values which fit to condition
    a = vself(condition, b, a); // the values which fit to inverted condition
    b = temp;
}

static inline float vhadd( vfloat a ) {
    // returns a[0] + a[1] + a[2] + a[3]
    a += _mm_movehl_ps(a, a);
    return _mm_cvtss_f32(_mm_add_ss(a, _mm_shuffle_ps(a, a, 1)));
}

static INLINE vfloat vmul2f(vfloat a){
    // fastest way to multiply by 2
	return a + a;
}

static INLINE vfloat vintpf(vfloat a, vfloat b, vfloat c) {
    // calculate a * b + (1 - a) * c (interpolate two values)
    // following is valid:
    // vintpf(a, b+x, c+x) = vintpf(a, b, c) + x
    // vintpf(a, b*x, c*x) = vintpf(a, b, c) * x
    return a * (b-c) + c;
}

static INLINE vfloat vdup(vfloat a){
    // returns { a[0],a[0],a[1],a[1] }
    return _mm_unpacklo_ps( a, a );
}

static INLINE vfloat vaddc2vfu(float &a)
{
    // loads a[0]..a[7] and returns { a[0]+a[1], a[2]+a[3], a[4]+a[5], a[6]+a[7] }
    vfloat a1 = _mm_loadu_ps( &a );
    vfloat a2 = _mm_loadu_ps( (&a) + 4 );
    return _mm_shuffle_ps(a1,a2,_MM_SHUFFLE( 2,0,2,0 )) + _mm_shuffle_ps(a1,a2,_MM_SHUFFLE( 3,1,3,1 ));
}

static INLINE vfloat vadivapb (vfloat a, vfloat b) {
    return a / (a+b);
}

static INLINE void vconvertrgbrgbrgbrgb2rrrrggggbbbb (const float * src, vfloat &rv, vfloat &gv, vfloat &bv) { // cool function name, isn't it ? :P
    // converts a sequence of 4 float RGB triplets to 3 red, green and blue quadruples
    rv = _mm_setr_ps(src[0],src[3],src[6],src[9]);
    gv = _mm_setr_ps(src[1],src[4],src[7],src[10]);
    bv = _mm_setr_ps(src[2],src[5],src[8],src[11]);
}

#endif // __SSE2__
#endif // SLEEFSSEAVX

    #endif

    #ifdef __GNUC__
        #define RESTRICT    __restrict__
        #define LIKELY(x)   __builtin_expect (!!(x), 1)
        #define UNLIKELY(x) __builtin_expect (!!(x), 0)
        #define ALIGNED64 __attribute__ ((aligned (64)))
        #define ALIGNED16 __attribute__ ((aligned (16)))
    #else
        #define RESTRICT
        #define LIKELY(x)    (x)
        #define UNLIKELY(x)  (x)
        #define ALIGNED64
        #define ALIGNED16
    #endif
#endif


#define PI4_A .7853981554508209228515625
#define PI4_B .794662735614792836713604629039764404296875e-8
#define PI4_C .306161699786838294306516483068750264552437361480769e-16
#define M_4_PI 1.273239544735162542821171882678754627704620361328125

#define L2U .69314718055966295651160180568695068359375
#define L2L .28235290563031577122588448175013436025525412068e-12
#define R_LN2 1.442695040888963407359924681001892137426645954152985934135449406931

__inline int64_t doubleToRawLongBits(double d) {
  union {
    double f;
    int64_t i;
  } tmp;
  tmp.f = d;
  return tmp.i;
}

__inline double longBitsToDouble(int64_t i) {
  union {
    double f;
    int64_t i;
  } tmp;
  tmp.i = i;
  return tmp.f;
}

__inline double xfabs(double x) {
  return longBitsToDouble(0x7fffffffffffffffLL & doubleToRawLongBits(x));
}

__inline double mulsign(double x, double y) {
  return longBitsToDouble(doubleToRawLongBits(x) ^ (doubleToRawLongBits(y) & (1LL << 63)));
}

__inline double sign(double d) { return mulsign(1, d); }
__inline double mla(double x, double y, double z) { return x * y + z; }
__inline double xrint(double x) { return x < 0 ? (int)(x - 0.5) : (int)(x + 0.5); }

__inline int xisnan(double x) { return x != x; }
__inline int xisinf(double x) { return x == librtprocess::RT_INFINITY || x == -librtprocess::RT_INFINITY; }
__inline int xisminf(double x) { return x == -librtprocess::RT_INFINITY; }
__inline int xispinf(double x) { return x == librtprocess::RT_INFINITY; }

__inline double ldexpk(double x, int q) {
  double u;
  int m;
  m = q >> 31;
  m = (((m + q) >> 9) - m) << 7;
  q = q - (m << 2);
  u = longBitsToDouble(((int64_t)(m + 0x3ff)) << 52);
  double u2 = u*u;
  u2 = u2 * u2;
  x = x * u2;
  u = longBitsToDouble(((int64_t)(q + 0x3ff)) << 52);
  return x * u;
}

__inline double xldexp(double x, int q) { return ldexpk(x, q); }

__inline int ilogbp1(double d) {
  int m = d < 4.9090934652977266E-91;
  d = m ? 2.037035976334486E90 * d : d;
  int q = (doubleToRawLongBits(d) >> 52) & 0x7ff;
  q = m ? q - (300 + 0x03fe) : q - 0x03fe;
  return q;
}

__inline int xilogb(double d) {
  int e = ilogbp1(xfabs(d)) - 1;
  e = d == 0 ? (-2147483647 - 1) : e;
  e = d == librtprocess::RT_INFINITY || d == -librtprocess::RT_INFINITY ? 2147483647 : e;
  return e;
}

__inline double upper(double d) {
  return longBitsToDouble(doubleToRawLongBits(d) & 0xfffffffff8000000LL);
}

typedef struct {
  double x, y;
} double2;

typedef struct {
  float x, y;
} float2;

__inline double2 dd(double h, double l) {
  double2 ret;
  ret.x = h; ret.y = l;
  return ret;
}

__inline double2 normalize_d(double2 t) {
  double2 s;

  s.x = t.x + t.y;
  s.y = t.x - s.x + t.y;

  return s;
}

__inline double2 scale_d(double2 d, double s) {
  double2 r;

  r.x = d.x * s;
  r.y = d.y * s;

  return r;
}

__inline double2 add2_ss(double x, double y) {
  double2 r;

  r.x = x + y;
  double v = r.x - x;
  r.y = (x - (r.x - v)) + (y - v);

  return r;
}

__inline double2 add_ds(double2 x, double y) {
  // |x| >= |y|

  double2 r;

  assert(xisnan(x.x) || xisnan(y) || xfabs(x.x) >= xfabs(y));

  r.x = x.x + y;
  r.y = x.x - r.x + y + x.y;

  return r;
}

__inline double2 add2_ds(double2 x, double y) {
  // |x| >= |y|

  double2 r;

  r.x  = x.x + y;
  double v = r.x - x.x;
  r.y = (x.x - (r.x - v)) + (y - v);
  r.y += x.y;

  return r;
}

__inline double2 add_sd(double x, double2 y) {
  // |x| >= |y|

  double2 r;

  assert(xisnan(x) || xisnan(y.x) || xfabs(x) >= xfabs(y.x));

  r.x = x + y.x;
  r.y = x - r.x + y.x + y.y;

  return r;
}

__inline double2 add_dd(double2 x, double2 y) {
  // |x| >= |y|

  double2 r;

  assert(xisnan(x.x) || xisnan(y.x) || xfabs(x.x) >= xfabs(y.x));

  r.x = x.x + y.x;
  r.y = x.x - r.x + y.x + x.y + y.y;

  return r;
}

__inline double2 add2_dd(double2 x, double2 y) {
  double2 r;

  r.x  = x.x + y.x;
  double v = r.x - x.x;
  r.y = (x.x - (r.x - v)) + (y.x - v);
  r.y += x.y + y.y;

  return r;
}

__inline double2 div_dd(double2 n, double2 d) {
  double t = 1.0 / d.x;
  double dh  = upper(d.x), dl  = d.x - dh;
  double th  = upper(t  ), tl  = t   - th;
  double nhh = upper(n.x), nhl = n.x - nhh;

  double2 q;

  q.x = n.x * t;

  double u = -q.x + nhh * th + nhh * tl + nhl * th + nhl * tl +
    q.x * (1 - dh * th - dh * tl - dl * th - dl * tl);

  q.y = t * (n.y - q.x * d.y) + u;

  return q;
}

__inline double2 mul_ss(double x, double y) {
  double xh = upper(x), xl = x - xh;
  double yh = upper(y), yl = y - yh;
  double2 r;

  r.x = x * y;
  r.y = xh * yh - r.x + xl * yh + xh * yl + xl * yl;

  return r;
}

__inline double2 mul_ds(double2 x, double y) {
  double xh = upper(x.x), xl = x.x - xh;
  double yh = upper(y  ), yl = y   - yh;
  double2 r;

  r.x = x.x * y;
  r.y = xh * yh - r.x + xl * yh + xh * yl + xl * yl + x.y * y;

  return r;
}

__inline double2 mul_dd(double2 x, double2 y) {
  double xh = upper(x.x), xl = x.x - xh;
  double yh = upper(y.x), yl = y.x - yh;
  double2 r;

  r.x = x.x * y.x;
  r.y = xh * yh - r.x + xl * yh + xh * yl + xl * yl + x.x * y.y + x.y * y.x;

  return r;
}

__inline double2 squ_d(double2 x) {
  double xh = upper(x.x), xl = x.x - xh;
  double2 r;

  r.x = x.x * x.x;
  r.y = xh * xh - r.x + (xh + xh) * xl + xl * xl + x.x * (x.y + x.y);

  return r;
}

__inline double2 rec_s(double d) {
  double t = 1.0 / d;
  double dh = upper(d), dl = d - dh;
  double th = upper(t), tl = t - th;
  double2 q;

  q.x = t;
  q.y = t * (1 - dh * th - dh * tl - dl * th - dl * tl);

  return q;
}

__inline double2 sqrt_d(double2 d) {
  double t = sqrt(d.x + d.y);
  return scale_d(mul_dd(add2_dd(d, mul_ss(t, t)), rec_s(t)), 0.5);
}

__inline double atan2k(double y, double x) {
  double s, t, u;
  int q = 0;

  if (x < 0) { x = -x; q = -2; }
  if (y > x) { t = x; x = y; y = -t; q += 1; }

  s = y / x;
  t = s * s;

  u = -1.88796008463073496563746e-05;
  u = u * t + (0.000209850076645816976906797);
  u = u * t + (-0.00110611831486672482563471);
  u = u * t + (0.00370026744188713119232403);
  u = u * t + (-0.00889896195887655491740809);
  u = u * t + (0.016599329773529201970117);
  u = u * t + (-0.0254517624932312641616861);
  u = u * t + (0.0337852580001353069993897);
  u = u * t + (-0.0407629191276836500001934);
  u = u * t + (0.0466667150077840625632675);
  u = u * t + (-0.0523674852303482457616113);
  u = u * t + (0.0587666392926673580854313);
  u = u * t + (-0.0666573579361080525984562);
  u = u * t + (0.0769219538311769618355029);
  u = u * t + (-0.090908995008245008229153);
  u = u * t + (0.111111105648261418443745);
  u = u * t + (-0.14285714266771329383765);
  u = u * t + (0.199999999996591265594148);
  u = u * t + (-0.333333333333311110369124);

  t = u * t * s + s;
  t = q * (librtprocess::RT_PI_2) + t;

  return t;
}

__inline double xatan2(double y, double x) {
  double r = atan2k(xfabs(y), x);

  r = mulsign(r, x);
  if (xisinf(x) || x == 0) r = librtprocess::RT_PI_2 - (xisinf(x) ? (sign(x) * (librtprocess::RT_PI_2)) : 0);
  if (xisinf(y)          ) r = librtprocess::RT_PI_2 - (xisinf(x) ? (sign(x) * (librtprocess::RT_PI*1/4)) : 0);
  if (             y == 0) r = (sign(x) == -1 ? librtprocess::RT_PI : 0);

  return xisnan(x) || xisnan(y) ? librtprocess::RT_NAN : mulsign(r, y);
}

__inline double xasin(double d) {
  return mulsign(atan2k(xfabs(d), sqrt((1+d)*(1-d))), d);
}

__inline double xacos(double d) {
  return mulsign(atan2k(sqrt((1+d)*(1-d)), xfabs(d)), d) + (d < 0 ? librtprocess::RT_PI : 0);
}

__inline double xatan(double s) {
  double t, u;
  int q = 0;

  if (s < 0) { s = -s; q = 2; }
  if (s > 1) { s = 1.0 / s; q |= 1; }

  t = s * s;

  u = -1.88796008463073496563746e-05;
  u = u * t + (0.000209850076645816976906797);
  u = u * t + (-0.00110611831486672482563471);
  u = u * t + (0.00370026744188713119232403);
  u = u * t + (-0.00889896195887655491740809);
  u = u * t + (0.016599329773529201970117);
  u = u * t + (-0.0254517624932312641616861);
  u = u * t + (0.0337852580001353069993897);
  u = u * t + (-0.0407629191276836500001934);
  u = u * t + (0.0466667150077840625632675);
  u = u * t + (-0.0523674852303482457616113);
  u = u * t + (0.0587666392926673580854313);
  u = u * t + (-0.0666573579361080525984562);
  u = u * t + (0.0769219538311769618355029);
  u = u * t + (-0.090908995008245008229153);
  u = u * t + (0.111111105648261418443745);
  u = u * t + (-0.14285714266771329383765);
  u = u * t + (0.199999999996591265594148);
  u = u * t + (-0.333333333333311110369124);

  t = s + s * (t * u);

  if ((q & 1) != 0) t = 1.570796326794896557998982 - t;
  if ((q & 2) != 0) t = -t;

  return t;
}

__inline double xsin(double d) {
  int q;
  double u, s;

  q = (int)xrint(d * librtprocess::RT_1_PI);

  d = mla(q, -PI4_A*4, d);
  d = mla(q, -PI4_B*4, d);
  d = mla(q, -PI4_C*4, d);

  s = d * d;

  if ((q & 1) != 0) d = -d;

  u = -7.97255955009037868891952e-18;
  u = mla(u, s, 2.81009972710863200091251e-15);
  u = mla(u, s, -7.64712219118158833288484e-13);
  u = mla(u, s, 1.60590430605664501629054e-10);
  u = mla(u, s, -2.50521083763502045810755e-08);
  u = mla(u, s, 2.75573192239198747630416e-06);
  u = mla(u, s, -0.000198412698412696162806809);
  u = mla(u, s, 0.00833333333333332974823815);
  u = mla(u, s, -0.166666666666666657414808);

  u = mla(s, u * d, d);

  return u;
}

__inline double xcos(double d) {
  int q;
  double u, s;

  q = 1 + 2*(int)xrint(d * librtprocess::RT_1_PI - 0.5);

  d = mla(q, -PI4_A*2, d);
  d = mla(q, -PI4_B*2, d);
  d = mla(q, -PI4_C*2, d);

  s = d * d;

  if ((q & 2) == 0) d = -d;

  u = -7.97255955009037868891952e-18;
  u = mla(u, s, 2.81009972710863200091251e-15);
  u = mla(u, s, -7.64712219118158833288484e-13);
  u = mla(u, s, 1.60590430605664501629054e-10);
  u = mla(u, s, -2.50521083763502045810755e-08);
  u = mla(u, s, 2.75573192239198747630416e-06);
  u = mla(u, s, -0.000198412698412696162806809);
  u = mla(u, s, 0.00833333333333332974823815);
  u = mla(u, s, -0.166666666666666657414808);

  u = mla(s, u * d, d);

  return u;
}

__inline double2 xsincos(double d) {
  int q;
  double u, s, t;
  double2 r;

  q = (int)xrint(d * (2 * librtprocess::RT_1_PI));

  s = d;

  s = mla(-q, PI4_A*2, s);
  s = mla(-q, PI4_B*2, s);
  s = mla(-q, PI4_C*2, s);

  t = s;

  s = s * s;

  u = 1.58938307283228937328511e-10;
  u = mla(u, s, -2.50506943502539773349318e-08);
  u = mla(u, s, 2.75573131776846360512547e-06);
  u = mla(u, s, -0.000198412698278911770864914);
  u = mla(u, s, 0.0083333333333191845961746);
  u = mla(u, s, -0.166666666666666130709393);
  u = u * s * t;

  r.x = t + u;

  u = -1.13615350239097429531523e-11;
  u = mla(u, s, 2.08757471207040055479366e-09);
  u = mla(u, s, -2.75573144028847567498567e-07);
  u = mla(u, s, 2.48015872890001867311915e-05);
  u = mla(u, s, -0.00138888888888714019282329);
  u = mla(u, s, 0.0416666666666665519592062);
  u = mla(u, s, -0.5);

  r.y = u * s + 1;

  if ((q & 1) != 0) { s = r.y; r.y = r.x; r.x = s; }
  if ((q & 2) != 0) { r.x = -r.x; }
  if (((q+1) & 2) != 0) { r.y = -r.y; }

  if (xisinf(d)) { r.x = r.y = librtprocess::RT_NAN; }

  return r;
}

__inline double xtan(double d) {
  int q;
  double u, s, x;

  q = (int)xrint(d * (2 * librtprocess::RT_1_PI));

  x = mla(q, -PI4_A*2, d);
  x = mla(q, -PI4_B*2, x);
  x = mla(q, -PI4_C*2, x);

  s = x * x;

  if ((q & 1) != 0) x = -x;

  u = 1.01419718511083373224408e-05;
  u = mla(u, s, -2.59519791585924697698614e-05);
  u = mla(u, s, 5.23388081915899855325186e-05);
  u = mla(u, s, -3.05033014433946488225616e-05);
  u = mla(u, s, 7.14707504084242744267497e-05);
  u = mla(u, s, 8.09674518280159187045078e-05);
  u = mla(u, s, 0.000244884931879331847054404);
  u = mla(u, s, 0.000588505168743587154904506);
  u = mla(u, s, 0.00145612788922812427978848);
  u = mla(u, s, 0.00359208743836906619142924);
  u = mla(u, s, 0.00886323944362401618113356);
  u = mla(u, s, 0.0218694882853846389592078);
  u = mla(u, s, 0.0539682539781298417636002);
  u = mla(u, s, 0.133333333333125941821962);
  u = mla(u, s, 0.333333333333334980164153);

  u = mla(s, u * x, x);

  if ((q & 1) != 0) u = 1.0 / u;

  if (xisinf(d)) u = librtprocess::RT_NAN;

  return u;
}

__inline double xlog(double d) {
  double x, x2, t, m;
  int e;

  e = ilogbp1(d * 0.7071);
  m = ldexpk(d, -e);

  x = (m-1) / (m+1);
  x2 = x * x;

  t = 0.148197055177935105296783;
  t = mla(t, x2, 0.153108178020442575739679);
  t = mla(t, x2, 0.181837339521549679055568);
  t = mla(t, x2, 0.22222194152736701733275);
  t = mla(t, x2, 0.285714288030134544449368);
  t = mla(t, x2, 0.399999999989941956712869);
  t = mla(t, x2, 0.666666666666685503450651);
  t = mla(t, x2, 2);

  x = x * t + 0.693147180559945286226764 * e;

  if (xisinf(d)) x = librtprocess::RT_INFINITY;
  if (d < 0) x = librtprocess::RT_NAN;
  if (d == 0) x = -librtprocess::RT_INFINITY;

  return x;
}

__inline double xexp(double d) {
  int q = (int)xrint(d * R_LN2);
  double s, u;

  s = mla(q, -L2U, d);
  s = mla(q, -L2L, s);

  u = 2.08860621107283687536341e-09;
  u = mla(u, s, 2.51112930892876518610661e-08);
  u = mla(u, s, 2.75573911234900471893338e-07);
  u = mla(u, s, 2.75572362911928827629423e-06);
  u = mla(u, s, 2.4801587159235472998791e-05);
  u = mla(u, s, 0.000198412698960509205564975);
  u = mla(u, s, 0.00138888888889774492207962);
  u = mla(u, s, 0.00833333333331652721664984);
  u = mla(u, s, 0.0416666666666665047591422);
  u = mla(u, s, 0.166666666666666851703837);
  u = mla(u, s, 0.5);

  u = s * s * u + s + 1;
  u = ldexpk(u, q);

  if (xisminf(d)) u = 0;

  return u;
}

__inline double2 logk(double d) {
  double2 x, x2;
  double m, t;
  int e;

  e = ilogbp1(d * 0.7071);
  m = ldexpk(d, -e);

  x = div_dd(add2_ss(-1, m), add2_ss(1, m));
  x2 = squ_d(x);

  t = 0.134601987501262130076155;
  t = mla(t, x2.x, 0.132248509032032670243288);
  t = mla(t, x2.x, 0.153883458318096079652524);
  t = mla(t, x2.x, 0.181817427573705403298686);
  t = mla(t, x2.x, 0.222222231326187414840781);
  t = mla(t, x2.x, 0.285714285651261412873718);
  t = mla(t, x2.x, 0.400000000000222439910458);
  t = mla(t, x2.x, 0.666666666666666371239645);

  return add2_dd(mul_ds(dd(0.693147180559945286226764, 2.319046813846299558417771e-17), e),
		 add2_dd(scale_d(x, 2), mul_ds(mul_dd(x2, x), t)));
}

__inline double expk(double2 d) {
  int q = (int)rint((d.x + d.y) * R_LN2);
  double2 s, t;
  double u;

  s = add2_ds(d, q * -L2U);
  s = add2_ds(s, q * -L2L);

  s = normalize_d(s);

  u = 2.51069683420950419527139e-08;
  u = mla(u, s.x, 2.76286166770270649116855e-07);
  u = mla(u, s.x, 2.75572496725023574143864e-06);
  u = mla(u, s.x, 2.48014973989819794114153e-05);
  u = mla(u, s.x, 0.000198412698809069797676111);
  u = mla(u, s.x, 0.0013888888939977128960529);
  u = mla(u, s.x, 0.00833333333332371417601081);
  u = mla(u, s.x, 0.0416666666665409524128449);
  u = mla(u, s.x, 0.166666666666666740681535);
  u = mla(u, s.x, 0.500000000000000999200722);

  t = add_dd(s, mul_ds(squ_d(s), u));

  t = add_sd(1, t);
  return ldexpk(t.x + t.y, q);
}

__inline double xpow(double x, double y) {
  int yisint = (int)y == y;
  int yisodd = (1 & (int)y) != 0 && yisint;

  double result = expk(mul_ds(logk(xfabs(x)), y));

  result = xisnan(result) ? librtprocess::RT_INFINITY : result;
  result *=  (x >= 0 ? 1 : (!yisint ? librtprocess::RT_NAN : (yisodd ? -1 : 1)));

  double efx = mulsign(xfabs(x) - 1, y);
  if (xisinf(y)) result = efx < 0 ? 0.0 : (efx == 0 ? 1.0 : librtprocess::RT_INFINITY);
  if (xisinf(x) || x == 0) result = (yisodd ? sign(x) : 1) * ((x == 0 ? -y : y) < 0 ? 0 : librtprocess::RT_INFINITY);
  if (xisnan(x) || xisnan(y)) result = librtprocess::RT_NAN;
  if (y == 0 || x == 1) result = 1;

  return result;
}

__inline double2 expk2(double2 d) {
  int q = (int)rint((d.x + d.y) * R_LN2);
  double2 s, t;
  double u;

  s = add2_ds(d, q * -L2U);
  s = add2_ds(s, q * -L2L);

  s = normalize_d(s);

  u = 2.51069683420950419527139e-08;
  u = mla(u, s.x, 2.76286166770270649116855e-07);
  u = mla(u, s.x, 2.75572496725023574143864e-06);
  u = mla(u, s.x, 2.48014973989819794114153e-05);
  u = mla(u, s.x, 0.000198412698809069797676111);
  u = mla(u, s.x, 0.0013888888939977128960529);
  u = mla(u, s.x, 0.00833333333332371417601081);
  u = mla(u, s.x, 0.0416666666665409524128449);
  u = mla(u, s.x, 0.166666666666666740681535);
  u = mla(u, s.x, 0.500000000000000999200722);

  t = add_dd(s, mul_ds(squ_d(s), u));

  t = add_sd(1, t);
  return dd(ldexpk(t.x, q), ldexpk(t.y, q));
}

__inline double xsinh(double x) {
  double y = xfabs(x);
  double2 d = expk2(dd(y, 0));
  d = add2_dd(d, div_dd(dd(-1, 0), d));
  y = (d.x + d.y) * 0.5;

  y = xisinf(x) || xisnan(y) ? librtprocess::RT_INFINITY : y;
  y = mulsign(y, x);
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

__inline double xcosh(double x) {
  double2 d = expk2(dd(x, 0));
  d = add2_dd(d, div_dd(dd(1, 0), d));
  double y = (d.x + d.y) * 0.5;

  y = xisinf(x) || xisnan(y) ? librtprocess::RT_INFINITY : y;
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

__inline double xtanh(double x) {
  double y = xfabs(x);
  double2 d = expk2(dd(y, 0));
  double2 e = div_dd(dd(1, 0), d);
  d = div_dd(add2_dd(d, scale_d(e, -1)), add2_dd(d, e));
  y = d.x + d.y;

  y = xisinf(x) || xisnan(y) ? 1.0 : y;
  y = mulsign(y, x);
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

__inline double2 logk2(double2 d) {
  double2 x, x2, m;
  double t;
  int e;

  d = normalize_d(d);
  e = ilogbp1(d.x * 0.7071);
  m = scale_d(d, ldexpk(1, -e));

  x = div_dd(add2_ds(m, -1), add2_ds(m, 1));
  x2 = squ_d(x);

  t = 0.134601987501262130076155;
  t = mla(t, x2.x, 0.132248509032032670243288);
  t = mla(t, x2.x, 0.153883458318096079652524);
  t = mla(t, x2.x, 0.181817427573705403298686);
  t = mla(t, x2.x, 0.222222231326187414840781);
  t = mla(t, x2.x, 0.285714285651261412873718);
  t = mla(t, x2.x, 0.400000000000222439910458);
  t = mla(t, x2.x, 0.666666666666666371239645);

  return add2_dd(mul_ds(dd(0.693147180559945286226764, 2.319046813846299558417771e-17), e),
		 add2_dd(scale_d(x, 2), mul_ds(mul_dd(x2, x), t)));
}

__inline double xasinh(double x) {
  double y = xfabs(x);
  double2 d = logk2(add2_ds(sqrt_d(add2_ds(mul_ss(y, y),  1)), y));
  y = d.x + d.y;

  y = xisinf(x) || xisnan(y) ? librtprocess::RT_INFINITY : y;
  y = mulsign(y, x);
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

__inline double xacosh(double x) {
  double2 d = logk2(add2_ds(sqrt_d(add2_ds(mul_ss(x, x), -1)), x));
  double y = d.x + d.y;

  y = xisinf(x) || xisnan(y) ? librtprocess::RT_INFINITY : y;
  y = x == 1.0 ? 0.0 : y;
  y = x < 1.0 ? librtprocess::RT_NAN : y;
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

__inline double xatanh(double x) {
  double y = xfabs(x);
  double2 d = logk2(div_dd(add2_ss(1, y), add2_ss(1, -y)));
  y = y > 1.0 ? librtprocess::RT_NAN : (y == 1.0 ? librtprocess::RT_INFINITY : (d.x + d.y) * 0.5);

  y = xisinf(x) || xisnan(y) ? librtprocess::RT_NAN : y;
  y = mulsign(y, x);
  y = xisnan(x) ? librtprocess::RT_NAN : y;

  return y;
}

//

__inline double xfma(double x, double y, double z) {
  union {
    double f;
    long long int i;
  } tmp;

  tmp.f = x;
  tmp.i = (tmp.i + 0x4000000) & 0xfffffffff8000000LL;
  double xh = tmp.f, xl = x - xh;

  tmp.f = y;
  tmp.i = (tmp.i + 0x4000000) & 0xfffffffff8000000LL;
  double yh = tmp.f, yl = y - yh;

  double h = x * y;
  double l = xh * yh - h + xl * yh + xh * yl + xl * yl;

  double h2, l2, v;

  h2 = h + z;
  v = h2 - h;
  l2 = (h - (h2 - v)) + (z - v) + l;

  return h2 + l2;
}

__inline double xsqrt(double d) { // max error : 0.5 ulp
  double q = 1;

  if (d < 8.636168555094445E-78) {
    d *= 1.157920892373162E77;
    q = 2.9387358770557188E-39;
  }

  // http://en.wikipedia.org/wiki/Fast_inverse_square_root
  double x = longBitsToDouble(0x5fe6ec85e7de30da - (doubleToRawLongBits(d + 1e-320) >> 1));

  x = x * (1.5 - 0.5 * d * x * x);
  x = x * (1.5 - 0.5 * d * x * x);
  x = x * (1.5 - 0.5 * d * x * x);

  // You can change xfma to fma if fma is correctly implemented
  x = xfma(d * x, d * x, -d) * (x * -0.5) + d * x;

  return d == librtprocess::RT_INFINITY ? librtprocess::RT_INFINITY : x * q;
}

__inline double xcbrt(double d) { // max error : 2 ulps
  double x, y, q = 1.0;
  int e, r;

  e = ilogbp1(d);
  d = ldexpk(d, -e);
  r = (e + 6144) % 3;
  q = (r == 1) ? 1.2599210498948731647672106 : q;
  q = (r == 2) ? 1.5874010519681994747517056 : q;
  q = ldexpk(q, (e + 6144) / 3 - 2048);

  q = mulsign(q, d);
  d = xfabs(d);

  x = -0.640245898480692909870982;
  x = x * d + 2.96155103020039511818595;
  x = x * d + -5.73353060922947843636166;
  x = x * d + 6.03990368989458747961407;
  x = x * d + -3.85841935510444988821632;
  x = x * d + 2.2307275302496609725722;

  y = x * x; y = y * y; x -= (d * y - x) * (1.0 / 3.0);
  y = d * x * x;
  y = (y - (2.0 / 3.0) * y * (y * x - 1)) * q;

  return y;
}

__inline double xexp2(double a) {
  double u = expk(mul_ds(dd(0.69314718055994528623, 2.3190468138462995584e-17), a));
  if (xispinf(a)) u = librtprocess::RT_INFINITY;
  if (xisminf(a)) u = 0;
  return u;
}

__inline double xexp10(double a) {
  double u = expk(mul_ds(dd(2.3025850929940459011, -2.1707562233822493508e-16), a));
  if (xispinf(a)) u = librtprocess::RT_INFINITY;
  if (xisminf(a)) u = 0;
  return u;
}

__inline double xexpm1(double a) {
  double2 d = add2_ds(expk2(dd(a, 0)), -1.0);
  double x = d.x + d.y;
  if (xispinf(a)) x = librtprocess::RT_INFINITY;
  if (xisminf(a)) x = -1;
  return x;
}

__inline double xlog10(double a) {
  double2 d = mul_dd(logk(a), dd(0.43429448190325176116, 6.6494347733425473126e-17));
  double x = d.x + d.y;

  if (xisinf(a)) x = librtprocess::RT_INFINITY;
  if (a < 0) x = librtprocess::RT_NAN;
  if (a == 0) x = -librtprocess::RT_INFINITY;

  return x;
}

__inline double xlog1p(double a) {
  double2 d = logk2(add2_ss(a, 1));
  double x = d.x + d.y;

  if (xisinf(a)) x = librtprocess::RT_INFINITY;
  if (a < -1) x = librtprocess::RT_NAN;
  if (a == -1) x = -librtprocess::RT_INFINITY;

  return x;
}

///////////////////////////////////////////

#define PI4_Af 0.78515625f
#define PI4_Bf 0.00024127960205078125f
#define PI4_Cf 6.3329935073852539062e-07f
#define PI4_Df 4.9604681473525147339e-10f

#define L2Uf 0.693145751953125f
#define L2Lf 1.428606765330187045e-06f

#define R_LN2f 1.442695040888963407359924681001892137426645954152985934135449406931f

__inline int32_t floatToRawIntBits(float d) {
  union {
    float f;
    int32_t i;
  } tmp;
  tmp.f = d;
  return tmp.i;
}

__inline float intBitsToFloat(int32_t i) {
  union {
    float f;
    int32_t i;
  } tmp;
  tmp.i = i;
  return tmp.f;
}

__inline float xfabsf(float x) {
  return intBitsToFloat(0x7fffffffL & floatToRawIntBits(x));
}

__inline float mulsignf(float x, float y) {
  return intBitsToFloat(floatToRawIntBits(x) ^ (floatToRawIntBits(y) & (1 << 31)));
}

__inline float signf(float d) { return copysign(1, d); }
__inline float mlaf(float x, float y, float z) { return x * y + z; }

__inline int xisnanf(float x) { return x != x; }
__inline int xisinff(float x) { return x == librtprocess::RT_INFINITY_F || x == -librtprocess::RT_INFINITY_F; }
__inline int xisminff(float x) { return x == -librtprocess::RT_INFINITY_F; }
__inline int xispinff(float x) { return x == librtprocess::RT_INFINITY_F; }

__inline int ilogbp1f(float d) {
  int m = d < 5.421010862427522E-20f;
  d = m ? 1.8446744073709552E19f * d : d;
  int q = (floatToRawIntBits(d) >> 23) & 0xff;
  q = m ? q - (64 + 0x7e) : q - 0x7e;
  return q;
}

__inline float ldexpkf(float x, int q) {
  float u;
  int m;
  m = q >> 31;
  m = (((m + q) >> 6) - m) << 4;
  q = q - (m << 2);
  u = intBitsToFloat(((int32_t)(m + 0x7f)) << 23);
  u = u * u;
  x = x * u * u;
  u = intBitsToFloat(((int32_t)(q + 0x7f)) << 23);
  return x * u;
}

__inline float xcbrtf(float d) { // max error : 2 ulps
  float x, y, q = 1.0f;
  int e, r;

  e = ilogbp1f(d);
  d = ldexpkf(d, -e);
  r = (e + 6144) % 3;
  q = (r == 1) ? 1.2599210498948731647672106f : q;
  q = (r == 2) ? 1.5874010519681994747517056f : q;
  q = ldexpkf(q, (e + 6144) / 3 - 2048);

  q = mulsignf(q, d);
  d = xfabsf(d);

  x = -0.601564466953277587890625f;
  x = mlaf(x, d, 2.8208892345428466796875f);
  x = mlaf(x, d, -5.532182216644287109375f);
  x = mlaf(x, d, 5.898262500762939453125f);
  x = mlaf(x, d, -3.8095417022705078125f);
  x = mlaf(x, d, 2.2241256237030029296875f);

  y = d * x * x;
  y = (y - (2.0f / 3.0f) * y * (y * x - 1.0f)) * q;

  return y;
}

__inline float xsinf(float d) {
  int q;
  float u, s;

  q = rint(d * librtprocess::RT_1_PI_F);

  d = mlaf(q, -PI4_Af*4, d);
  d = mlaf(q, -PI4_Bf*4, d);
  d = mlaf(q, -PI4_Cf*4, d);
  d = mlaf(q, -PI4_Df*4, d);

  s = d * d;

  if ((q & 1) != 0) d = -d;

  u = 2.6083159809786593541503e-06f;
  u = mlaf(u, s, -0.0001981069071916863322258f);
  u = mlaf(u, s, 0.00833307858556509017944336f);
  u = mlaf(u, s, -0.166666597127914428710938f);

  u = mlaf(s, u * d, d);

  return u;
}

__inline float xcosf(float d) {
#ifdef __SSE2__
  // faster than scalar version
  return xcosf(_mm_set_ss(d))[0];
#else
  int q;
  float u, s;

  q = 1 + 2*rint(d * librtprocess::RT_1_PI_F - 0.5f);

  d = mlaf(q, -PI4_Af*2, d);
  d = mlaf(q, -PI4_Bf*2, d);
  d = mlaf(q, -PI4_Cf*2, d);
  d = mlaf(q, -PI4_Df*2, d);

  s = d * d;

  if ((q & 2) == 0) d = -d;

  u = 2.6083159809786593541503e-06f;
  u = mlaf(u, s, -0.0001981069071916863322258f);
  u = mlaf(u, s, 0.00833307858556509017944336f);
  u = mlaf(u, s, -0.166666597127914428710938f);

  u = mlaf(s, u * d, d);

  return u;
#endif
}

__inline float2 xsincosf(float d) {
#ifdef __SSE2__
  // faster than scalar version
    vfloat2 res = xsincosf(_mm_set_ss(d));
    return {res.x[0], res.y[0]};
#else
  int q;
  float u, s, t;
  float2 r;

  q = rint(d * librtprocess::RT_2_PI_F);

  s = d;

  s = mlaf(q, -PI4_Af*2, s);
  s = mlaf(q, -PI4_Bf*2, s);
  s = mlaf(q, -PI4_Cf*2, s);
  s = mlaf(q, -PI4_Df*2, s);

  t = s;

  s = s * s;

  u = -0.000195169282960705459117889f;
  u = mlaf(u, s, 0.00833215750753879547119141f);
  u = mlaf(u, s, -0.166666537523269653320312f);
  u = u * s * t;

  r.x = t + u;

  u = -2.71811842367242206819355e-07f;
  u = mlaf(u, s, 2.47990446951007470488548e-05f);
  u = mlaf(u, s, -0.00138888787478208541870117f);
  u = mlaf(u, s, 0.0416666641831398010253906f);
  u = mlaf(u, s, -0.5f);

  r.y = u * s + 1;

  if ((q & 1) != 0) { s = r.y; r.y = r.x; r.x = s; }
  if ((q & 2) != 0) { r.x = -r.x; }
  if (((q+1) & 2) != 0) { r.y = -r.y; }

  if (xisinff(d)) { r.x = r.y = librtprocess::RT_NAN_F; }

  return r;
#endif
}

__inline float xtanf(float d) {
  int q;
  float u, s, x;

  q = rint(d * (float)(2 * librtprocess::RT_1_PI));

  x = d;

  x = mlaf(q, -PI4_Af*2, x);
  x = mlaf(q, -PI4_Bf*2, x);
  x = mlaf(q, -PI4_Cf*2, x);
  x = mlaf(q, -PI4_Df*2, x);

  s = x * x;

  if ((q & 1) != 0) x = -x;

  u = 0.00927245803177356719970703f;
  u = mlaf(u, s, 0.00331984995864331722259521f);
  u = mlaf(u, s, 0.0242998078465461730957031f);
  u = mlaf(u, s, 0.0534495301544666290283203f);
  u = mlaf(u, s, 0.133383005857467651367188f);
  u = mlaf(u, s, 0.333331853151321411132812f);

  u = mlaf(s, u * x, x);

  if ((q & 1) != 0) u = 1.0f / u;

  if (xisinff(d)) u = librtprocess::RT_NAN_F;

  return u;
}

__inline float xatanf(float s) {
  float t, u;
  int q = 0;

  if (s < 0) { s = -s; q = 2; }
  if (s > 1) { s = 1.0f / s; q |= 1; }

  t = s * s;

  u = 0.00282363896258175373077393f;
  u = mlaf(u, t, -0.0159569028764963150024414f);
  u = mlaf(u, t, 0.0425049886107444763183594f);
  u = mlaf(u, t, -0.0748900920152664184570312f);
  u = mlaf(u, t, 0.106347933411598205566406f);
  u = mlaf(u, t, -0.142027363181114196777344f);
  u = mlaf(u, t, 0.199926957488059997558594f);
  u = mlaf(u, t, -0.333331018686294555664062f);

  t = s + s * (t * u);

  if ((q & 1) != 0) t = 1.570796326794896557998982f - t;
  if ((q & 2) != 0) t = -t;

  return t;
}

__inline float atan2kf(float y, float x) {
  float s, t, u;
  float q = 0.f;

  if (x < 0) { x = -x; q = -2.f; }
  if (y > x) { t = x; x = y; y = -t; q += 1.f; }

  s = y / x;
  t = s * s;

  u = 0.00282363896258175373077393f;
  u = mlaf(u, t, -0.0159569028764963150024414f);
  u = mlaf(u, t, 0.0425049886107444763183594f);
  u = mlaf(u, t, -0.0748900920152664184570312f);
  u = mlaf(u, t, 0.106347933411598205566406f);
  u = mlaf(u, t, -0.142027363181114196777344f);
  u = mlaf(u, t, 0.199926957488059997558594f);
  u = mlaf(u, t, -0.333331018686294555664062f);

  t = u * t;
  t = mlaf(t,s,s);
  return mlaf(q,(float)(librtprocess::RT_PI_F_2),t);
}

__inline float xatan2f(float y, float x) {
  float r = atan2kf(xfabsf(y), x);

  r = mulsignf(r, x);
  if (xisinff(x) || x == 0) r = librtprocess::RT_PI_F/2 - (xisinff(x) ? (signf(x) * (float)(librtprocess::RT_PI_F*.5f)) : 0);
  if (xisinff(y)          ) r = librtprocess::RT_PI_F/2 - (xisinff(x) ? (signf(x) * (float)(librtprocess::RT_PI_F*.25f)) : 0);
  if (              y == 0) r = (signf(x) == -1 ? librtprocess::RT_PI_F : 0);

  return xisnanf(x) || xisnanf(y) ? librtprocess::RT_NAN_F : mulsignf(r, y);
}

__inline float xasinf(float d) {
  return mulsignf(atan2kf(fabsf(d), sqrtf((1.0f+d)*(1.0f-d))), d);
}

__inline float xacosf(float d) {
  return mulsignf(atan2kf(sqrtf((1.0f+d)*(1.0f-d)), fabsf(d)), d) + (d < 0 ? (float)librtprocess::RT_PI : 0.0f);
}

__inline float xlogf(float d) {
  float x, x2, t, m;
  int e;

  e = ilogbp1f(d * 0.7071f);
  m = ldexpkf(d, -e);

  x = (m-1.0f) / (m+1.0f);
  x2 = x * x;

  t = 0.2371599674224853515625f;
  t = mlaf(t, x2, 0.285279005765914916992188f);
  t = mlaf(t, x2, 0.400005519390106201171875f);
  t = mlaf(t, x2, 0.666666567325592041015625f);
  t = mlaf(t, x2, 2.0f);

  x = x * t + 0.693147180559945286226764f * e;

  if (xisinff(d)) x = librtprocess::RT_INFINITY_F;
  if (d < 0) x = librtprocess::RT_NAN_F;
  if (d == 0) x = -librtprocess::RT_INFINITY_F;

  return x;
}

__inline float xexpf(float d) {
  if(d<=-104.0f) return 0.0f;

  int q = rint(d * R_LN2f);
  float s, u;

  s = mlaf(q, -L2Uf, d);
  s = mlaf(q, -L2Lf, s);

  u = 0.00136324646882712841033936f;
  u = mlaf(u, s, 0.00836596917361021041870117f);
  u = mlaf(u, s, 0.0416710823774337768554688f);
  u = mlaf(u, s, 0.166665524244308471679688f);
  u = mlaf(u, s, 0.499999850988388061523438f);

  u = mlaf( s, mlaf(s,u,1.f),1.f);
  return ldexpkf(u, q);

}

__inline float xmul2f(float d) {
	union {
		float floatval;
		int intval;
	} uflint;
	uflint.floatval = d;
	if (uflint.intval & 0x7FFFFFFF) { // if f==0 do nothing
		uflint.intval += 1 << 23; // add 1 to the exponent
	}
	return uflint.floatval;
}

__inline float xdiv2f(float d) {
	union {
		float floatval;
		int intval;
	} uflint;
	uflint.floatval = d;
	if (uflint.intval & 0x7FFFFFFF) { // if f==0 do nothing
		uflint.intval -= 1 << 23; // sub 1 from the exponent
		}
	return uflint.floatval;
}

__inline float xdivf( float d, int n){
	union {
		float floatval;
		int intval;
	} uflint;
	uflint.floatval = d;
	if (uflint.intval & 0x7FFFFFFF) { // if f==0 do nothing
		uflint.intval -= n << 23; // add n to the exponent
		}
	return uflint.floatval;
}



#endif

/*
 *  This file is part of RawTherapee.
 *
 *  Copyright (c) 2004-2010 Gabor Horvath <hgabor@rawtherapee.com>
 *
 *  RawTherapee is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  RawTherapee is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with RawTherapee.  If not, see <http://www.gnu.org/licenses/>.
 *
 *  These median implementations from Flössie and Ingo Weyrich are inspired by this work:
 *
 *  http://ndevilla.free.fr/median/median.pdf
 *  http://pages.ripco.net/~jgamble/nw.html
 *  https://github.com/hoytech/Algorithm-Networksort-Chooser
 *
 *  Instead of using the PIX_SORT and PIX_SWAP macros we use std::min() and std::max()
 *  because it turned out that it generates much faster (branch free) code on machines which support SSE
 *
 */

#pragma once

#include <array>
#include <algorithm>


#if defined __GNUC__ && __GNUC__>=6 && defined __SSE2__
    #pragma GCC diagnostic ignored "-Wignored-attributes"
#endif

template<typename T, std::size_t N>
inline T median(std::array<T, N> array)
{
    const typename std::array<T, N>::iterator middle = array.begin() + N / 2;
    std::nth_element(array.begin(), middle, array.end());

    return
        (N % 2)
            ? *middle
            : ((*middle + *std::max_element(array.begin(), middle)) / static_cast<T>(2));
}

template<typename T>
inline T median(std::array<T, 3> array)
{
    return std::max(std::min(array[0], array[1]), std::min(array[2], std::max(array[0], array[1])));
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 3> array)
{
    return vmaxf(vminf(array[0], array[1]), vminf(array[2], vmaxf(array[0], array[1])));
}
#endif


template<typename T>
inline T median(std::array<T, 4> array)
{
    float val1 = std::max(std::min(array[0], array[1]), std::min(array[2], array[3]));
    float val2 = std::min(std::max(array[0], array[1]), std::max(array[2], array[3]));
    return (val1 + val2) / 2.f;
}

template<typename T>
inline T median(std::array<T, 5> array)
{
    T tmp = std::min(array[0], array[1]);
    array[1] = std::max(array[0], array[1]);
    array[0] = tmp;
    tmp = std::min(array[3], array[4]);
    array[4] = std::max(array[3], array[4]);
    array[3] = std::max(array[0], tmp);
    array[1] = std::min(array[1], array[4]);
    tmp = std::min(array[1], array[2]);
    array[2] = std::max(array[1], array[2]);
    array[1] = tmp;
    tmp = std::min(array[2], array[3]);
    return std::max(array[1], tmp);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 5> array)
{
    vfloat tmp = vminf(array[0], array[1]);
    array[1] = vmaxf(array[0], array[1]);
    array[0] = tmp;
    tmp = vminf(array[3], array[4]);
    array[4] = vmaxf(array[3], array[4]);
    array[3] = vmaxf(array[0], tmp);
    array[1] = vminf(array[1], array[4]);
    tmp = vminf(array[1], array[2]);
    array[2] = vmaxf(array[1], array[2]);
    array[1] = tmp;
    tmp = vminf(array[2], array[3]);
    return vmaxf(array[1], tmp);
}
#endif

template<typename T>
inline T median(std::array<T, 7> array)
{
    T tmp = std::min(array[0], array[5]);
    array[5] = std::max(array[0], array[5]);
    array[0] = tmp;
    tmp = std::min(array[0], array[3]);
    array[3] = std::max(array[0], array[3]);
    array[0] = tmp;
    tmp = std::min(array[1], array[6]);
    array[6] = std::max(array[1], array[6]);
    array[1] = tmp;
    tmp = std::min(array[2], array[4]);
    array[4] = std::max(array[2], array[4]);
    array[2] = tmp;
    array[1] = std::max(array[0], array[1]);
    tmp = std::min(array[3], array[5]);
    array[5] = std::max(array[3], array[5]);
    array[3] = tmp;
    tmp = std::min(array[2], array[6]);
    array[6] = std::max(array[2], array[6]);
    array[3] = std::max(tmp, array[3]);
    array[3] = std::min(array[3], array[6]);
    tmp = std::min(array[4], array[5]);
    array[4] = std::max(array[1], tmp);
    tmp = std::min(array[1], tmp);
    array[3] = std::max(tmp, array[3]);
    return std::min(array[3], array[4]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 7> array)
{
    vfloat tmp = vminf(array[0], array[5]);
    array[5] = vmaxf(array[0], array[5]);
    array[0] = tmp;
    tmp = vminf(array[0], array[3]);
    array[3] = vmaxf(array[0], array[3]);
    array[0] = tmp;
    tmp = vminf(array[1], array[6]);
    array[6] = vmaxf(array[1], array[6]);
    array[1] = tmp;
    tmp = vminf(array[2], array[4]);
    array[4] = vmaxf(array[2], array[4]);
    array[2] = tmp;
    array[1] = vmaxf(array[0], array[1]);
    tmp = vminf(array[3], array[5]);
    array[5] = vmaxf(array[3], array[5]);
    array[3] = tmp;
    tmp = vminf(array[2], array[6]);
    array[6] = vmaxf(array[2], array[6]);
    array[3] = vmaxf(tmp, array[3]);
    array[3] = vminf(array[3], array[6]);
    tmp = vminf(array[4], array[5]);
    array[4] = vmaxf(array[1], tmp);
    tmp = vminf(array[1], tmp);
    array[3] = vmaxf(tmp, array[3]);
    return vminf(array[3], array[4]);
}
#endif

template<typename T>
inline T median(std::array<T, 9> array)
{
    T tmp = std::min(array[1], array[2]);
    array[2] = std::max(array[1], array[2]);
    array[1] = tmp;
    tmp = std::min(array[4], array[5]);
    array[5] = std::max(array[4], array[5]);
    array[4] = tmp;
    tmp = std::min(array[7], array[8]);
    array[8] = std::max(array[7], array[8]);
    array[7] = tmp;
    tmp = std::min(array[0], array[1]);
    array[1] = std::max(array[0], array[1]);
    array[0] = tmp;
    tmp = std::min(array[3], array[4]);
    array[4] = std::max(array[3], array[4]);
    array[3] = tmp;
    tmp = std::min(array[6], array[7]);
    array[7] = std::max(array[6], array[7]);
    array[6] = tmp;
    tmp = std::min(array[1], array[2]);
    array[2] = std::max(array[1], array[2]);
    array[1] = tmp;
    tmp = std::min(array[4], array[5]);
    array[5] = std::max(array[4], array[5]);
    array[4] = tmp;
    tmp = std::min(array[7], array[8]);
    array[8] = std::max(array[7], array[8]);
    array[3] = std::max(array[0], array[3]);
    array[5] = std::min(array[5], array[8]);
    array[7] = std::max(array[4], tmp);
    tmp = std::min(array[4], tmp);
    array[6] = std::max(array[3], array[6]);
    array[4] = std::max(array[1], tmp);
    array[2] = std::min(array[2], array[5]);
    array[4] = std::min(array[4], array[7]);
    tmp = std::min(array[4], array[2]);
    array[2] = std::max(array[4], array[2]);
    array[4] = std::max(array[6], tmp);
    return std::min(array[4], array[2]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 9> array)
{
    vfloat tmp = vminf(array[1], array[2]);
    array[2] = vmaxf(array[1], array[2]);
    array[1] = tmp;
    tmp = vminf(array[4], array[5]);
    array[5] = vmaxf(array[4], array[5]);
    array[4] = tmp;
    tmp = vminf(array[7], array[8]);
    array[8] = vmaxf(array[7], array[8]);
    array[7] = tmp;
    tmp = vminf(array[0], array[1]);
    array[1] = vmaxf(array[0], array[1]);
    array[0] = tmp;
    tmp = vminf(array[3], array[4]);
    array[4] = vmaxf(array[3], array[4]);
    array[3] = tmp;
    tmp = vminf(array[6], array[7]);
    array[7] = vmaxf(array[6], array[7]);
    array[6] = tmp;
    tmp = vminf(array[1], array[2]);
    array[2] = vmaxf(array[1], array[2]);
    array[1] = tmp;
    tmp = vminf(array[4], array[5]);
    array[5] = vmaxf(array[4], array[5]);
    array[4] = tmp;
    tmp = vminf(array[7], array[8]);
    array[8] = vmaxf(array[7], array[8]);
    array[3] = vmaxf(array[0], array[3]);
    array[5] = vminf(array[5], array[8]);
    array[7] = vmaxf(array[4], tmp);
    tmp = vminf(array[4], tmp);
    array[6] = vmaxf(array[3], array[6]);
    array[4] = vmaxf(array[1], tmp);
    array[2] = vminf(array[2], array[5]);
    array[4] = vminf(array[4], array[7]);
    tmp = vminf(array[4], array[2]);
    array[2] = vmaxf(array[4], array[2]);
    array[4] = vmaxf(array[6], tmp);
    return vminf(array[4], array[2]);
}
#endif

template<typename T>
inline T median(std::array<T, 13> array)
{
    T tmp = std::min(array[1], array[7]);
    array[7] = std::max(array[1], array[7]);
    array[1] = tmp;
    tmp = std::min(array[9], array[11]);
    array[11] = std::max(array[9], array[11]);
    array[9] = tmp;
    tmp = std::min(array[3], array[4]);
    array[4] = std::max(array[3], array[4]);
    array[3] = tmp;
    tmp = std::min(array[5], array[8]);
    array[8] = std::max(array[5], array[8]);
    array[5] = tmp;
    tmp = std::min(array[0], array[12]);
    array[12] = std::max(array[0], array[12]);
    array[0] = tmp;
    tmp = std::min(array[2], array[6]);
    array[6] = std::max(array[2], array[6]);
    array[2] = tmp;
    tmp = std::min(array[0], array[1]);
    array[1] = std::max(array[0], array[1]);
    array[0] = tmp;
    tmp = std::min(array[2], array[3]);
    array[3] = std::max(array[2], array[3]);
    array[2] = tmp;
    tmp = std::min(array[4], array[6]);
    array[6] = std::max(array[4], array[6]);
    array[4] = tmp;
    tmp = std::min(array[8], array[11]);
    array[11] = std::max(array[8], array[11]);
    array[8] = tmp;
    tmp = std::min(array[7], array[12]);
    array[12] = std::max(array[7], array[12]);
    array[7] = tmp;
    tmp = std::min(array[5], array[9]);
    array[9] = std::max(array[5], array[9]);
    array[5] = tmp;
    tmp = std::min(array[0], array[2]);
    array[2] = std::max(array[0], array[2]);
    array[0] = tmp;
    tmp = std::min(array[3], array[7]);
    array[7] = std::max(array[3], array[7]);
    array[3] = tmp;
    tmp = std::min(array[10], array[11]);
    array[11] = std::max(array[10], array[11]);
    array[10] = tmp;
    tmp = std::min(array[1], array[4]);
    array[4] = std::max(array[1], array[4]);
    array[1] = tmp;
    tmp = std::min(array[6], array[12]);
    array[12] = std::max(array[6], array[12]);
    array[6] = tmp;
    tmp = std::min(array[7], array[8]);
    array[8] = std::max(array[7], array[8]);
    array[7] = tmp;
    array[11] = std::min(array[11], array[12]);
    tmp = std::min(array[4], array[9]);
    array[9] = std::max(array[4], array[9]);
    array[4] = tmp;
    tmp = std::min(array[6], array[10]);
    array[10] = std::max(array[6], array[10]);
    array[6] = tmp;
    tmp = std::min(array[3], array[4]);
    array[4] = std::max(array[3], array[4]);
    array[3] = tmp;
    tmp = std::min(array[5], array[6]);
    array[6] = std::max(array[5], array[6]);
    array[5] = tmp;
    array[8] = std::min(array[8], array[9]);
    array[10] = std::min(array[10], array[11]);
    tmp = std::min(array[1], array[7]);
    array[7] = std::max(array[1], array[7]);
    array[1] = tmp;
    tmp = std::min(array[2], array[6]);
    array[6] = std::max(array[2], array[6]);
    array[2] = tmp;
    array[3] = std::max(array[1], array[3]);
    tmp = std::min(array[4], array[7]);
    array[7] = std::max(array[4], array[7]);
    array[4] = tmp;
    array[8] = std::min(array[8], array[10]);
    array[5] = std::max(array[0], array[5]);
    array[5] = std::max(array[2], array[5]);
    tmp = std::min(array[6], array[8]);
    array[8] = std::max(array[6], array[8]);
    array[5] = std::max(array[3], array[5]);
    array[7] = std::min(array[7], array[8]);
    array[6] = std::max(array[4], tmp);
    tmp = std::min(array[4], tmp);
    array[5] = std::max(tmp, array[5]);
    array[6] = std::min(array[6], array[7]);
    return std::max(array[5], array[6]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 13> array)
{
    vfloat tmp = vminf(array[1], array[7]);
    array[7] = vmaxf(array[1], array[7]);
    array[1] = tmp;
    tmp = vminf(array[9], array[11]);
    array[11] = vmaxf(array[9], array[11]);
    array[9] = tmp;
    tmp = vminf(array[3], array[4]);
    array[4] = vmaxf(array[3], array[4]);
    array[3] = tmp;
    tmp = vminf(array[5], array[8]);
    array[8] = vmaxf(array[5], array[8]);
    array[5] = tmp;
    tmp = vminf(array[0], array[12]);
    array[12] = vmaxf(array[0], array[12]);
    array[0] = tmp;
    tmp = vminf(array[2], array[6]);
    array[6] = vmaxf(array[2], array[6]);
    array[2] = tmp;
    tmp = vminf(array[0], array[1]);
    array[1] = vmaxf(array[0], array[1]);
    array[0] = tmp;
    tmp = vminf(array[2], array[3]);
    array[3] = vmaxf(array[2], array[3]);
    array[2] = tmp;
    tmp = vminf(array[4], array[6]);
    array[6] = vmaxf(array[4], array[6]);
    array[4] = tmp;
    tmp = vminf(array[8], array[11]);
    array[11] = vmaxf(array[8], array[11]);
    array[8] = tmp;
    tmp = vminf(array[7], array[12]);
    array[12] = vmaxf(array[7], array[12]);
    array[7] = tmp;
    tmp = vminf(array[5], array[9]);
    array[9] = vmaxf(array[5], array[9]);
    array[5] = tmp;
    tmp = vminf(array[0], array[2]);
    array[2] = vmaxf(array[0], array[2]);
    array[0] = tmp;
    tmp = vminf(array[3], array[7]);
    array[7] = vmaxf(array[3], array[7]);
    array[3] = tmp;
    tmp = vminf(array[10], array[11]);
    array[11] = vmaxf(array[10], array[11]);
    array[10] = tmp;
    tmp = vminf(array[1], array[4]);
    array[4] = vmaxf(array[1], array[4]);
    array[1] = tmp;
    tmp = vminf(array[6], array[12]);
    array[12] = vmaxf(array[6], array[12]);
    array[6] = tmp;
    tmp = vminf(array[7], array[8]);
    array[8] = vmaxf(array[7], array[8]);
    array[7] = tmp;
    array[11] = vminf(array[11], array[12]);
    tmp = vminf(array[4], array[9]);
    array[9] = vmaxf(array[4], array[9]);
    array[4] = tmp;
    tmp = vminf(array[6], array[10]);
    array[10] = vmaxf(array[6], array[10]);
    array[6] = tmp;
    tmp = vminf(array[3], array[4]);
    array[4] = vmaxf(array[3], array[4]);
    array[3] = tmp;
    tmp = vminf(array[5], array[6]);
    array[6] = vmaxf(array[5], array[6]);
    array[5] = tmp;
    array[8] = vminf(array[8], array[9]);
    array[10] = vminf(array[10], array[11]);
    tmp = vminf(array[1], array[7]);
    array[7] = vmaxf(array[1], array[7]);
    array[1] = tmp;
    tmp = vminf(array[2], array[6]);
    array[6] = vmaxf(array[2], array[6]);
    array[2] = tmp;
    array[3] = vmaxf(array[1], array[3]);
    tmp = vminf(array[4], array[7]);
    array[7] = vmaxf(array[4], array[7]);
    array[4] = tmp;
    array[8] = vminf(array[8], array[10]);
    array[5] = vmaxf(array[0], array[5]);
    array[5] = vmaxf(array[2], array[5]);
    tmp = vminf(array[6], array[8]);
    array[8] = vmaxf(array[6], array[8]);
    array[5] = vmaxf(array[3], array[5]);
    array[7] = vminf(array[7], array[8]);
    array[6] = vmaxf(array[4], tmp);
    tmp = vminf(array[4], tmp);
    array[5] = vmaxf(tmp, array[5]);
    array[6] = vminf(array[6], array[7]);
    return vmaxf(array[5], array[6]);
}
#endif

template<typename T>
inline T median(std::array<T, 25> array)
{
    T tmp = std::min(array[0], array[1]);
    array[1] = std::max(array[0], array[1]);
    array[0] = tmp;
    tmp = std::min(array[3], array[4]);
    array[4] = std::max(array[3], array[4]);
    array[3] = tmp;
    tmp = std::min(array[2], array[4]);
    array[4] = std::max(array[2], array[4]);
    array[2] = std::min(tmp, array[3]);
    array[3] = std::max(tmp, array[3]);
    tmp = std::min(array[6], array[7]);
    array[7] = std::max(array[6], array[7]);
    array[6] = tmp;
    tmp = std::min(array[5], array[7]);
    array[7] = std::max(array[5], array[7]);
    array[5] = std::min(tmp, array[6]);
    array[6] = std::max(tmp, array[6]);
    tmp = std::min(array[9], array[10]);
    array[10] = std::max(array[9], array[10]);
    array[9] = tmp;
    tmp = std::min(array[8], array[10]);
    array[10] = std::max(array[8], array[10]);
    array[8] = std::min(tmp, array[9]);
    array[9] = std::max(tmp, array[9]);
    tmp = std::min(array[12], array[13]);
    array[13] = std::max(array[12], array[13]);
    array[12] = tmp;
    tmp = std::min(array[11], array[13]);
    array[13] = std::max(array[11], array[13]);
    array[11] = std::min(tmp, array[12]);
    array[12] = std::max(tmp, array[12]);
    tmp = std::min(array[15], array[16]);
    array[16] = std::max(array[15], array[16]);
    array[15] = tmp;
    tmp = std::min(array[14], array[16]);
    array[16] = std::max(array[14], array[16]);
    array[14] = std::min(tmp, array[15]);
    array[15] = std::max(tmp, array[15]);
    tmp = std::min(array[18], array[19]);
    array[19] = std::max(array[18], array[19]);
    array[18] = tmp;
    tmp = std::min(array[17], array[19]);
    array[19] = std::max(array[17], array[19]);
    array[17] = std::min(tmp, array[18]);
    array[18] = std::max(tmp, array[18]);
    tmp = std::min(array[21], array[22]);
    array[22] = std::max(array[21], array[22]);
    array[21] = tmp;
    tmp = std::min(array[20], array[22]);
    array[22] = std::max(array[20], array[22]);
    array[20] = std::min(tmp, array[21]);
    array[21] = std::max(tmp, array[21]);
    tmp = std::min(array[23], array[24]);
    array[24] = std::max(array[23], array[24]);
    array[23] = tmp;
    tmp = std::min(array[2], array[5]);
    array[5] = std::max(array[2], array[5]);
    array[2] = tmp;
    tmp = std::min(array[3], array[6]);
    array[6] = std::max(array[3], array[6]);
    array[3] = tmp;
    tmp = std::min(array[0], array[6]);
    array[6] = std::max(array[0], array[6]);
    array[0] = std::min(tmp, array[3]);
    array[3] = std::max(tmp, array[3]);
    tmp = std::min(array[4], array[7]);
    array[7] = std::max(array[4], array[7]);
    array[4] = tmp;
    tmp = std::min(array[1], array[7]);
    array[7] = std::max(array[1], array[7]);
    array[1] = std::min(tmp, array[4]);
    array[4] = std::max(tmp, array[4]);
    tmp = std::min(array[11], array[14]);
    array[14] = std::max(array[11], array[14]);
    array[11] = tmp;
    tmp = std::min(array[8], array[14]);
    array[14] = std::max(array[8], array[14]);
    array[8] = std::min(tmp, array[11]);
    array[11] = std::max(tmp, array[11]);
    tmp = std::min(array[12], array[15]);
    array[15] = std::max(array[12], array[15]);
    array[12] = tmp;
    tmp = std::min(array[9], array[15]);
    array[15] = std::max(array[9], array[15]);
    array[9] = std::min(tmp, array[12]);
    array[12] = std::max(tmp, array[12]);
    tmp = std::min(array[13], array[16]);
    array[16] = std::max(array[13], array[16]);
    array[13] = tmp;
    tmp = std::min(array[10], array[16]);
    array[16] = std::max(array[10], array[16]);
    array[10] = std::min(tmp, array[13]);
    array[13] = std::max(tmp, array[13]);
    tmp = std::min(array[20], array[23]);
    array[23] = std::max(array[20], array[23]);
    array[20] = tmp;
    tmp = std::min(array[17], array[23]);
    array[23] = std::max(array[17], array[23]);
    array[17] = std::min(tmp, array[20]);
    array[20] = std::max(tmp, array[20]);
    tmp = std::min(array[21], array[24]);
    array[24] = std::max(array[21], array[24]);
    array[21] = tmp;
    tmp = std::min(array[18], array[24]);
    array[24] = std::max(array[18], array[24]);
    array[18] = std::min(tmp, array[21]);
    array[21] = std::max(tmp, array[21]);
    tmp = std::min(array[19], array[22]);
    array[22] = std::max(array[19], array[22]);
    array[19] = tmp;
    array[17] = std::max(array[8], array[17]);
    tmp = std::min(array[9], array[18]);
    array[18] = std::max(array[9], array[18]);
    array[9] = tmp;
    tmp = std::min(array[0], array[18]);
    array[18] = std::max(array[0], array[18]);
    array[9] = std::max(tmp, array[9]);
    tmp = std::min(array[10], array[19]);
    array[19] = std::max(array[10], array[19]);
    array[10] = tmp;
    tmp = std::min(array[1], array[19]);
    array[19] = std::max(array[1], array[19]);
    array[1] = std::min(tmp, array[10]);
    array[10] = std::max(tmp, array[10]);
    tmp = std::min(array[11], array[20]);
    array[20] = std::max(array[11], array[20]);
    array[11] = tmp;
    tmp = std::min(array[2], array[20]);
    array[20] = std::max(array[2], array[20]);
    array[11] = std::max(tmp, array[11]);
    tmp = std::min(array[12], array[21]);
    array[21] = std::max(array[12], array[21]);
    array[12] = tmp;
    tmp = std::min(array[3], array[21]);
    array[21] = std::max(array[3], array[21]);
    array[3] = std::min(tmp, array[12]);
    array[12] = std::max(tmp, array[12]);
    tmp = std::min(array[13], array[22]);
    array[22] = std::max(array[13], array[22]);
    array[4] = std::min(array[4], array[22]);
    array[13] = std::max(array[4], tmp);
    tmp = std::min(array[4], tmp);
    array[4] = tmp;
    tmp = std::min(array[14], array[23]);
    array[23] = std::max(array[14], array[23]);
    array[14] = tmp;
    tmp = std::min(array[5], array[23]);
    array[23] = std::max(array[5], array[23]);
    array[5] = std::min(tmp, array[14]);
    array[14] = std::max(tmp, array[14]);
    tmp = std::min(array[15], array[24]);
    array[24] = std::max(array[15], array[24]);
    array[15] = tmp;
    array[6] = std::min(array[6], array[24]);
    tmp = std::min(array[6], array[15]);
    array[15] = std::max(array[6], array[15]);
    array[6] = tmp;
    tmp = std::min(array[7], array[16]);
    array[7] = std::min(tmp, array[19]);
    tmp = std::min(array[13], array[21]);
    array[15] = std::min(array[15], array[23]);
    tmp = std::min(array[7], tmp);
    array[7] = std::min(tmp, array[15]);
    array[9] = std::max(array[1], array[9]);
    array[11] = std::max(array[3], array[11]);
    array[17] = std::max(array[5], array[17]);
    array[17] = std::max(array[11], array[17]);
    array[17] = std::max(array[9], array[17]);
    tmp = std::min(array[4], array[10]);
    array[10] = std::max(array[4], array[10]);
    array[4] = tmp;
    tmp = std::min(array[6], array[12]);
    array[12] = std::max(array[6], array[12]);
    array[6] = tmp;
    tmp = std::min(array[7], array[14]);
    array[14] = std::max(array[7], array[14]);
    array[7] = tmp;
    tmp = std::min(array[4], array[6]);
    array[6] = std::max(array[4], array[6]);
    array[7] = std::max(tmp, array[7]);
    tmp = std::min(array[12], array[14]);
    array[14] = std::max(array[12], array[14]);
    array[12] = tmp;
    array[10] = std::min(array[10], array[14]);
    tmp = std::min(array[6], array[7]);
    array[7] = std::max(array[6], array[7]);
    array[6] = tmp;
    tmp = std::min(array[10], array[12]);
    array[12] = std::max(array[10], array[12]);
    array[10] = std::max(array[6], tmp);
    tmp = std::min(array[6], tmp);
    array[17] = std::max(tmp, array[17]);
    tmp = std::min(array[12], array[17]);
    array[17] = std::max(array[12], array[17]);
    array[12] = tmp;
    array[7] = std::min(array[7], array[17]);
    tmp = std::min(array[7], array[10]);
    array[10] = std::max(array[7], array[10]);
    array[7] = tmp;
    tmp = std::min(array[12], array[18]);
    array[18] = std::max(array[12], array[18]);
    array[12] = std::max(array[7], tmp);
    array[10] = std::min(array[10], array[18]);
    tmp = std::min(array[12], array[20]);
    array[20] = std::max(array[12], array[20]);
    array[12] = tmp;
    tmp = std::min(array[10], array[20]);
    return std::max(tmp, array[12]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 25> array)
{
    vfloat tmp = vminf(array[0], array[1]);
    array[1] = vmaxf(array[0], array[1]);
    array[0] = tmp;
    tmp = vminf(array[3], array[4]);
    array[4] = vmaxf(array[3], array[4]);
    array[3] = tmp;
    tmp = vminf(array[2], array[4]);
    array[4] = vmaxf(array[2], array[4]);
    array[2] = vminf(tmp, array[3]);
    array[3] = vmaxf(tmp, array[3]);
    tmp = vminf(array[6], array[7]);
    array[7] = vmaxf(array[6], array[7]);
    array[6] = tmp;
    tmp = vminf(array[5], array[7]);
    array[7] = vmaxf(array[5], array[7]);
    array[5] = vminf(tmp, array[6]);
    array[6] = vmaxf(tmp, array[6]);
    tmp = vminf(array[9], array[10]);
    array[10] = vmaxf(array[9], array[10]);
    array[9] = tmp;
    tmp = vminf(array[8], array[10]);
    array[10] = vmaxf(array[8], array[10]);
    array[8] = vminf(tmp, array[9]);
    array[9] = vmaxf(tmp, array[9]);
    tmp = vminf(array[12], array[13]);
    array[13] = vmaxf(array[12], array[13]);
    array[12] = tmp;
    tmp = vminf(array[11], array[13]);
    array[13] = vmaxf(array[11], array[13]);
    array[11] = vminf(tmp, array[12]);
    array[12] = vmaxf(tmp, array[12]);
    tmp = vminf(array[15], array[16]);
    array[16] = vmaxf(array[15], array[16]);
    array[15] = tmp;
    tmp = vminf(array[14], array[16]);
    array[16] = vmaxf(array[14], array[16]);
    array[14] = vminf(tmp, array[15]);
    array[15] = vmaxf(tmp, array[15]);
    tmp = vminf(array[18], array[19]);
    array[19] = vmaxf(array[18], array[19]);
    array[18] = tmp;
    tmp = vminf(array[17], array[19]);
    array[19] = vmaxf(array[17], array[19]);
    array[17] = vminf(tmp, array[18]);
    array[18] = vmaxf(tmp, array[18]);
    tmp = vminf(array[21], array[22]);
    array[22] = vmaxf(array[21], array[22]);
    array[21] = tmp;
    tmp = vminf(array[20], array[22]);
    array[22] = vmaxf(array[20], array[22]);
    array[20] = vminf(tmp, array[21]);
    array[21] = vmaxf(tmp, array[21]);
    tmp = vminf(array[23], array[24]);
    array[24] = vmaxf(array[23], array[24]);
    array[23] = tmp;
    tmp = vminf(array[2], array[5]);
    array[5] = vmaxf(array[2], array[5]);
    array[2] = tmp;
    tmp = vminf(array[3], array[6]);
    array[6] = vmaxf(array[3], array[6]);
    array[3] = tmp;
    tmp = vminf(array[0], array[6]);
    array[6] = vmaxf(array[0], array[6]);
    array[0] = vminf(tmp, array[3]);
    array[3] = vmaxf(tmp, array[3]);
    tmp = vminf(array[4], array[7]);
    array[7] = vmaxf(array[4], array[7]);
    array[4] = tmp;
    tmp = vminf(array[1], array[7]);
    array[7] = vmaxf(array[1], array[7]);
    array[1] = vminf(tmp, array[4]);
    array[4] = vmaxf(tmp, array[4]);
    tmp = vminf(array[11], array[14]);
    array[14] = vmaxf(array[11], array[14]);
    array[11] = tmp;
    tmp = vminf(array[8], array[14]);
    array[14] = vmaxf(array[8], array[14]);
    array[8] = vminf(tmp, array[11]);
    array[11] = vmaxf(tmp, array[11]);
    tmp = vminf(array[12], array[15]);
    array[15] = vmaxf(array[12], array[15]);
    array[12] = tmp;
    tmp = vminf(array[9], array[15]);
    array[15] = vmaxf(array[9], array[15]);
    array[9] = vminf(tmp, array[12]);
    array[12] = vmaxf(tmp, array[12]);
    tmp = vminf(array[13], array[16]);
    array[16] = vmaxf(array[13], array[16]);
    array[13] = tmp;
    tmp = vminf(array[10], array[16]);
    array[16] = vmaxf(array[10], array[16]);
    array[10] = vminf(tmp, array[13]);
    array[13] = vmaxf(tmp, array[13]);
    tmp = vminf(array[20], array[23]);
    array[23] = vmaxf(array[20], array[23]);
    array[20] = tmp;
    tmp = vminf(array[17], array[23]);
    array[23] = vmaxf(array[17], array[23]);
    array[17] = vminf(tmp, array[20]);
    array[20] = vmaxf(tmp, array[20]);
    tmp = vminf(array[21], array[24]);
    array[24] = vmaxf(array[21], array[24]);
    array[21] = tmp;
    tmp = vminf(array[18], array[24]);
    array[24] = vmaxf(array[18], array[24]);
    array[18] = vminf(tmp, array[21]);
    array[21] = vmaxf(tmp, array[21]);
    tmp = vminf(array[19], array[22]);
    array[22] = vmaxf(array[19], array[22]);
    array[19] = tmp;
    array[17] = vmaxf(array[8], array[17]);
    tmp = vminf(array[9], array[18]);
    array[18] = vmaxf(array[9], array[18]);
    array[9] = tmp;
    tmp = vminf(array[0], array[18]);
    array[18] = vmaxf(array[0], array[18]);
    array[9] = vmaxf(tmp, array[9]);
    tmp = vminf(array[10], array[19]);
    array[19] = vmaxf(array[10], array[19]);
    array[10] = tmp;
    tmp = vminf(array[1], array[19]);
    array[19] = vmaxf(array[1], array[19]);
    array[1] = vminf(tmp, array[10]);
    array[10] = vmaxf(tmp, array[10]);
    tmp = vminf(array[11], array[20]);
    array[20] = vmaxf(array[11], array[20]);
    array[11] = tmp;
    tmp = vminf(array[2], array[20]);
    array[20] = vmaxf(array[2], array[20]);
    array[11] = vmaxf(tmp, array[11]);
    tmp = vminf(array[12], array[21]);
    array[21] = vmaxf(array[12], array[21]);
    array[12] = tmp;
    tmp = vminf(array[3], array[21]);
    array[21] = vmaxf(array[3], array[21]);
    array[3] = vminf(tmp, array[12]);
    array[12] = vmaxf(tmp, array[12]);
    tmp = vminf(array[13], array[22]);
    array[22] = vmaxf(array[13], array[22]);
    array[4] = vminf(array[4], array[22]);
    array[13] = vmaxf(array[4], tmp);
    tmp = vminf(array[4], tmp);
    array[4] = tmp;
    tmp = vminf(array[14], array[23]);
    array[23] = vmaxf(array[14], array[23]);
    array[14] = tmp;
    tmp = vminf(array[5], array[23]);
    array[23] = vmaxf(array[5], array[23]);
    array[5] = vminf(tmp, array[14]);
    array[14] = vmaxf(tmp, array[14]);
    tmp = vminf(array[15], array[24]);
    array[24] = vmaxf(array[15], array[24]);
    array[15] = tmp;
    array[6] = vminf(array[6], array[24]);
    tmp = vminf(array[6], array[15]);
    array[15] = vmaxf(array[6], array[15]);
    array[6] = tmp;
    tmp = vminf(array[7], array[16]);
    array[7] = vminf(tmp, array[19]);
    tmp = vminf(array[13], array[21]);
    array[15] = vminf(array[15], array[23]);
    tmp = vminf(array[7], tmp);
    array[7] = vminf(tmp, array[15]);
    array[9] = vmaxf(array[1], array[9]);
    array[11] = vmaxf(array[3], array[11]);
    array[17] = vmaxf(array[5], array[17]);
    array[17] = vmaxf(array[11], array[17]);
    array[17] = vmaxf(array[9], array[17]);
    tmp = vminf(array[4], array[10]);
    array[10] = vmaxf(array[4], array[10]);
    array[4] = tmp;
    tmp = vminf(array[6], array[12]);
    array[12] = vmaxf(array[6], array[12]);
    array[6] = tmp;
    tmp = vminf(array[7], array[14]);
    array[14] = vmaxf(array[7], array[14]);
    array[7] = tmp;
    tmp = vminf(array[4], array[6]);
    array[6] = vmaxf(array[4], array[6]);
    array[7] = vmaxf(tmp, array[7]);
    tmp = vminf(array[12], array[14]);
    array[14] = vmaxf(array[12], array[14]);
    array[12] = tmp;
    array[10] = vminf(array[10], array[14]);
    tmp = vminf(array[6], array[7]);
    array[7] = vmaxf(array[6], array[7]);
    array[6] = tmp;
    tmp = vminf(array[10], array[12]);
    array[12] = vmaxf(array[10], array[12]);
    array[10] = vmaxf(array[6], tmp);
    tmp = vminf(array[6], tmp);
    array[17] = vmaxf(tmp, array[17]);
    tmp = vminf(array[12], array[17]);
    array[17] = vmaxf(array[12], array[17]);
    array[12] = tmp;
    array[7] = vminf(array[7], array[17]);
    tmp = vminf(array[7], array[10]);
    array[10] = vmaxf(array[7], array[10]);
    array[7] = tmp;
    tmp = vminf(array[12], array[18]);
    array[18] = vmaxf(array[12], array[18]);
    array[12] = vmaxf(array[7], tmp);
    array[10] = vminf(array[10], array[18]);
    tmp = vminf(array[12], array[20]);
    array[20] = vmaxf(array[12], array[20]);
    array[12] = tmp;
    tmp = vminf(array[10], array[20]);
    return vmaxf(tmp, array[12]);
}
#endif

template<typename T>
inline T median(std::array<T, 49> array)
{
    T tmp = std::min(array[0], array[32]);
    array[32] = std::max(array[0], array[32]);
    array[0] = tmp;
    tmp = std::min(array[1], array[33]);
    array[33] = std::max(array[1], array[33]);
    array[1] = tmp;
    tmp = std::min(array[2], array[34]);
    array[34] = std::max(array[2], array[34]);
    array[2] = tmp;
    tmp = std::min(array[3], array[35]);
    array[35] = std::max(array[3], array[35]);
    array[3] = tmp;
    tmp = std::min(array[4], array[36]);
    array[36] = std::max(array[4], array[36]);
    array[4] = tmp;
    tmp = std::min(array[5], array[37]);
    array[37] = std::max(array[5], array[37]);
    array[5] = tmp;
    tmp = std::min(array[6], array[38]);
    array[38] = std::max(array[6], array[38]);
    array[6] = tmp;
    tmp = std::min(array[7], array[39]);
    array[39] = std::max(array[7], array[39]);
    array[7] = tmp;
    tmp = std::min(array[8], array[40]);
    array[40] = std::max(array[8], array[40]);
    array[8] = tmp;
    tmp = std::min(array[9], array[41]);
    array[41] = std::max(array[9], array[41]);
    array[9] = tmp;
    tmp = std::min(array[10], array[42]);
    array[42] = std::max(array[10], array[42]);
    array[10] = tmp;
    tmp = std::min(array[11], array[43]);
    array[43] = std::max(array[11], array[43]);
    array[11] = tmp;
    tmp = std::min(array[12], array[44]);
    array[44] = std::max(array[12], array[44]);
    array[12] = tmp;
    tmp = std::min(array[13], array[45]);
    array[45] = std::max(array[13], array[45]);
    array[13] = tmp;
    tmp = std::min(array[14], array[46]);
    array[46] = std::max(array[14], array[46]);
    array[14] = tmp;
    tmp = std::min(array[15], array[47]);
    array[47] = std::max(array[15], array[47]);
    array[15] = tmp;
    tmp = std::min(array[16], array[48]);
    array[48] = std::max(array[16], array[48]);
    array[16] = tmp;
    tmp = std::min(array[0], array[16]);
    array[16] = std::max(array[0], array[16]);
    array[0] = tmp;
    tmp = std::min(array[1], array[17]);
    array[17] = std::max(array[1], array[17]);
    array[1] = tmp;
    tmp = std::min(array[2], array[18]);
    array[18] = std::max(array[2], array[18]);
    array[2] = tmp;
    tmp = std::min(array[3], array[19]);
    array[19] = std::max(array[3], array[19]);
    array[3] = tmp;
    tmp = std::min(array[4], array[20]);
    array[20] = std::max(array[4], array[20]);
    array[4] = tmp;
    tmp = std::min(array[5], array[21]);
    array[21] = std::max(array[5], array[21]);
    array[5] = tmp;
    tmp = std::min(array[6], array[22]);
    array[22] = std::max(array[6], array[22]);
    array[6] = tmp;
    tmp = std::min(array[7], array[23]);
    array[23] = std::max(array[7], array[23]);
    array[7] = tmp;
    tmp = std::min(array[8], array[24]);
    array[24] = std::max(array[8], array[24]);
    array[8] = tmp;
    tmp = std::min(array[9], array[25]);
    array[25] = std::max(array[9], array[25]);
    array[9] = tmp;
    tmp = std::min(array[10], array[26]);
    array[26] = std::max(array[10], array[26]);
    array[10] = tmp;
    tmp = std::min(array[11], array[27]);
    array[27] = std::max(array[11], array[27]);
    array[11] = tmp;
    tmp = std::min(array[12], array[28]);
    array[28] = std::max(array[12], array[28]);
    array[12] = tmp;
    tmp = std::min(array[13], array[29]);
    array[29] = std::max(array[13], array[29]);
    array[13] = tmp;
    tmp = std::min(array[14], array[30]);
    array[30] = std::max(array[14], array[30]);
    array[14] = tmp;
    tmp = std::min(array[15], array[31]);
    array[31] = std::max(array[15], array[31]);
    array[15] = tmp;
    tmp = std::min(array[32], array[48]);
    array[48] = std::max(array[32], array[48]);
    array[32] = tmp;
    tmp = std::min(array[16], array[32]);
    array[32] = std::max(array[16], array[32]);
    array[16] = tmp;
    tmp = std::min(array[17], array[33]);
    array[33] = std::max(array[17], array[33]);
    array[17] = tmp;
    tmp = std::min(array[18], array[34]);
    array[34] = std::max(array[18], array[34]);
    array[18] = tmp;
    tmp = std::min(array[19], array[35]);
    array[35] = std::max(array[19], array[35]);
    array[19] = tmp;
    tmp = std::min(array[20], array[36]);
    array[36] = std::max(array[20], array[36]);
    array[20] = tmp;
    tmp = std::min(array[21], array[37]);
    array[37] = std::max(array[21], array[37]);
    array[21] = tmp;
    tmp = std::min(array[22], array[38]);
    array[38] = std::max(array[22], array[38]);
    array[22] = tmp;
    tmp = std::min(array[23], array[39]);
    array[39] = std::max(array[23], array[39]);
    array[23] = tmp;
    tmp = std::min(array[24], array[40]);
    array[40] = std::max(array[24], array[40]);
    array[24] = tmp;
    tmp = std::min(array[25], array[41]);
    array[41] = std::max(array[25], array[41]);
    array[25] = tmp;
    tmp = std::min(array[26], array[42]);
    array[42] = std::max(array[26], array[42]);
    array[26] = tmp;
    tmp = std::min(array[27], array[43]);
    array[43] = std::max(array[27], array[43]);
    array[27] = tmp;
    tmp = std::min(array[28], array[44]);
    array[44] = std::max(array[28], array[44]);
    array[28] = tmp;
    tmp = std::min(array[29], array[45]);
    array[45] = std::max(array[29], array[45]);
    array[29] = tmp;
    tmp = std::min(array[30], array[46]);
    array[46] = std::max(array[30], array[46]);
    array[30] = tmp;
    tmp = std::min(array[31], array[47]);
    array[47] = std::max(array[31], array[47]);
    array[31] = tmp;
    tmp = std::min(array[0], array[8]);
    array[8] = std::max(array[0], array[8]);
    array[0] = tmp;
    tmp = std::min(array[1], array[9]);
    array[9] = std::max(array[1], array[9]);
    array[1] = tmp;
    tmp = std::min(array[2], array[10]);
    array[10] = std::max(array[2], array[10]);
    array[2] = tmp;
    tmp = std::min(array[3], array[11]);
    array[11] = std::max(array[3], array[11]);
    array[3] = tmp;
    tmp = std::min(array[4], array[12]);
    array[12] = std::max(array[4], array[12]);
    array[4] = tmp;
    tmp = std::min(array[5], array[13]);
    array[13] = std::max(array[5], array[13]);
    array[5] = tmp;
    tmp = std::min(array[6], array[14]);
    array[14] = std::max(array[6], array[14]);
    array[6] = tmp;
    tmp = std::min(array[7], array[15]);
    array[15] = std::max(array[7], array[15]);
    array[7] = tmp;
    tmp = std::min(array[16], array[24]);
    array[24] = std::max(array[16], array[24]);
    array[16] = tmp;
    tmp = std::min(array[17], array[25]);
    array[25] = std::max(array[17], array[25]);
    array[17] = tmp;
    tmp = std::min(array[18], array[26]);
    array[26] = std::max(array[18], array[26]);
    array[18] = tmp;
    tmp = std::min(array[19], array[27]);
    array[27] = std::max(array[19], array[27]);
    array[19] = tmp;
    tmp = std::min(array[20], array[28]);
    array[28] = std::max(array[20], array[28]);
    array[20] = tmp;
    tmp = std::min(array[21], array[29]);
    array[29] = std::max(array[21], array[29]);
    array[21] = tmp;
    tmp = std::min(array[22], array[30]);
    array[30] = std::max(array[22], array[30]);
    array[22] = tmp;
    tmp = std::min(array[23], array[31]);
    array[31] = std::max(array[23], array[31]);
    array[23] = tmp;
    tmp = std::min(array[32], array[40]);
    array[40] = std::max(array[32], array[40]);
    array[32] = tmp;
    tmp = std::min(array[33], array[41]);
    array[41] = std::max(array[33], array[41]);
    array[33] = tmp;
    tmp = std::min(array[34], array[42]);
    array[42] = std::max(array[34], array[42]);
    array[34] = tmp;
    tmp = std::min(array[35], array[43]);
    array[43] = std::max(array[35], array[43]);
    array[35] = tmp;
    tmp = std::min(array[36], array[44]);
    array[44] = std::max(array[36], array[44]);
    array[36] = tmp;
    tmp = std::min(array[37], array[45]);
    array[45] = std::max(array[37], array[45]);
    array[37] = tmp;
    tmp = std::min(array[38], array[46]);
    array[46] = std::max(array[38], array[46]);
    array[38] = tmp;
    tmp = std::min(array[39], array[47]);
    array[47] = std::max(array[39], array[47]);
    array[39] = tmp;
    tmp = std::min(array[8], array[32]);
    array[32] = std::max(array[8], array[32]);
    array[8] = tmp;
    tmp = std::min(array[9], array[33]);
    array[33] = std::max(array[9], array[33]);
    array[9] = tmp;
    tmp = std::min(array[10], array[34]);
    array[34] = std::max(array[10], array[34]);
    array[10] = tmp;
    tmp = std::min(array[11], array[35]);
    array[35] = std::max(array[11], array[35]);
    array[11] = tmp;
    tmp = std::min(array[12], array[36]);
    array[36] = std::max(array[12], array[36]);
    array[12] = tmp;
    tmp = std::min(array[13], array[37]);
    array[37] = std::max(array[13], array[37]);
    array[13] = tmp;
    tmp = std::min(array[14], array[38]);
    array[38] = std::max(array[14], array[38]);
    array[14] = tmp;
    tmp = std::min(array[15], array[39]);
    array[39] = std::max(array[15], array[39]);
    array[15] = tmp;
    tmp = std::min(array[24], array[48]);
    array[48] = std::max(array[24], array[48]);
    array[24] = tmp;
    tmp = std::min(array[8], array[16]);
    array[16] = std::max(array[8], array[16]);
    array[8] = tmp;
    tmp = std::min(array[9], array[17]);
    array[17] = std::max(array[9], array[17]);
    array[9] = tmp;
    tmp = std::min(array[10], array[18]);
    array[18] = std::max(array[10], array[18]);
    array[10] = tmp;
    tmp = std::min(array[11], array[19]);
    array[19] = std::max(array[11], array[19]);
    array[11] = tmp;
    tmp = std::min(array[12], array[20]);
    array[20] = std::max(array[12], array[20]);
    array[12] = tmp;
    tmp = std::min(array[13], array[21]);
    array[21] = std::max(array[13], array[21]);
    array[13] = tmp;
    tmp = std::min(array[14], array[22]);
    array[22] = std::max(array[14], array[22]);
    array[14] = tmp;
    tmp = std::min(array[15], array[23]);
    array[23] = std::max(array[15], array[23]);
    array[15] = tmp;
    tmp = std::min(array[24], array[32]);
    array[32] = std::max(array[24], array[32]);
    array[24] = tmp;
    tmp = std::min(array[25], array[33]);
    array[33] = std::max(array[25], array[33]);
    array[25] = tmp;
    tmp = std::min(array[26], array[34]);
    array[34] = std::max(array[26], array[34]);
    array[26] = tmp;
    tmp = std::min(array[27], array[35]);
    array[35] = std::max(array[27], array[35]);
    array[27] = tmp;
    tmp = std::min(array[28], array[36]);
    array[36] = std::max(array[28], array[36]);
    array[28] = tmp;
    tmp = std::min(array[29], array[37]);
    array[37] = std::max(array[29], array[37]);
    array[29] = tmp;
    tmp = std::min(array[30], array[38]);
    array[38] = std::max(array[30], array[38]);
    array[30] = tmp;
    tmp = std::min(array[31], array[39]);
    array[39] = std::max(array[31], array[39]);
    array[31] = tmp;
    tmp = std::min(array[40], array[48]);
    array[48] = std::max(array[40], array[48]);
    array[40] = tmp;
    tmp = std::min(array[0], array[4]);
    array[4] = std::max(array[0], array[4]);
    array[0] = tmp;
    tmp = std::min(array[1], array[5]);
    array[5] = std::max(array[1], array[5]);
    array[1] = tmp;
    tmp = std::min(array[2], array[6]);
    array[6] = std::max(array[2], array[6]);
    array[2] = tmp;
    tmp = std::min(array[3], array[7]);
    array[7] = std::max(array[3], array[7]);
    array[3] = tmp;
    tmp = std::min(array[8], array[12]);
    array[12] = std::max(array[8], array[12]);
    array[8] = tmp;
    tmp = std::min(array[9], array[13]);
    array[13] = std::max(array[9], array[13]);
    array[9] = tmp;
    tmp = std::min(array[10], array[14]);
    array[14] = std::max(array[10], array[14]);
    array[10] = tmp;
    tmp = std::min(array[11], array[15]);
    array[15] = std::max(array[11], array[15]);
    array[11] = tmp;
    tmp = std::min(array[16], array[20]);
    array[20] = std::max(array[16], array[20]);
    array[16] = tmp;
    tmp = std::min(array[17], array[21]);
    array[21] = std::max(array[17], array[21]);
    array[17] = tmp;
    tmp = std::min(array[18], array[22]);
    array[22] = std::max(array[18], array[22]);
    array[18] = tmp;
    tmp = std::min(array[19], array[23]);
    array[23] = std::max(array[19], array[23]);
    array[19] = tmp;
    tmp = std::min(array[24], array[28]);
    array[28] = std::max(array[24], array[28]);
    array[24] = tmp;
    tmp = std::min(array[25], array[29]);
    array[29] = std::max(array[25], array[29]);
    array[25] = tmp;
    tmp = std::min(array[26], array[30]);
    array[30] = std::max(array[26], array[30]);
    array[26] = tmp;
    tmp = std::min(array[27], array[31]);
    array[31] = std::max(array[27], array[31]);
    array[27] = tmp;
    tmp = std::min(array[32], array[36]);
    array[36] = std::max(array[32], array[36]);
    array[32] = tmp;
    tmp = std::min(array[33], array[37]);
    array[37] = std::max(array[33], array[37]);
    array[33] = tmp;
    tmp = std::min(array[34], array[38]);
    array[38] = std::max(array[34], array[38]);
    array[34] = tmp;
    tmp = std::min(array[35], array[39]);
    array[39] = std::max(array[35], array[39]);
    array[35] = tmp;
    tmp = std::min(array[40], array[44]);
    array[44] = std::max(array[40], array[44]);
    array[40] = tmp;
    tmp = std::min(array[41], array[45]);
    array[45] = std::max(array[41], array[45]);
    array[41] = tmp;
    tmp = std::min(array[42], array[46]);
    array[46] = std::max(array[42], array[46]);
    array[42] = tmp;
    tmp = std::min(array[43], array[47]);
    array[47] = std::max(array[43], array[47]);
    array[43] = tmp;
    tmp = std::min(array[4], array[32]);
    array[32] = std::max(array[4], array[32]);
    array[4] = tmp;
    tmp = std::min(array[5], array[33]);
    array[33] = std::max(array[5], array[33]);
    array[5] = tmp;
    tmp = std::min(array[6], array[34]);
    array[34] = std::max(array[6], array[34]);
    array[6] = tmp;
    tmp = std::min(array[7], array[35]);
    array[35] = std::max(array[7], array[35]);
    array[7] = tmp;
    tmp = std::min(array[12], array[40]);
    array[40] = std::max(array[12], array[40]);
    array[12] = tmp;
    tmp = std::min(array[13], array[41]);
    array[41] = std::max(array[13], array[41]);
    array[13] = tmp;
    tmp = std::min(array[14], array[42]);
    array[42] = std::max(array[14], array[42]);
    array[14] = tmp;
    tmp = std::min(array[15], array[43]);
    array[43] = std::max(array[15], array[43]);
    array[15] = tmp;
    tmp = std::min(array[20], array[48]);
    array[48] = std::max(array[20], array[48]);
    array[20] = tmp;
    tmp = std::min(array[4], array[16]);
    array[16] = std::max(array[4], array[16]);
    array[4] = tmp;
    tmp = std::min(array[5], array[17]);
    array[17] = std::max(array[5], array[17]);
    array[5] = tmp;
    tmp = std::min(array[6], array[18]);
    array[18] = std::max(array[6], array[18]);
    array[6] = tmp;
    tmp = std::min(array[7], array[19]);
    array[19] = std::max(array[7], array[19]);
    array[7] = tmp;
    tmp = std::min(array[12], array[24]);
    array[24] = std::max(array[12], array[24]);
    array[12] = tmp;
    tmp = std::min(array[13], array[25]);
    array[25] = std::max(array[13], array[25]);
    array[13] = tmp;
    tmp = std::min(array[14], array[26]);
    array[26] = std::max(array[14], array[26]);
    array[14] = tmp;
    tmp = std::min(array[15], array[27]);
    array[27] = std::max(array[15], array[27]);
    array[15] = tmp;
    tmp = std::min(array[20], array[32]);
    array[32] = std::max(array[20], array[32]);
    array[20] = tmp;
    tmp = std::min(array[21], array[33]);
    array[33] = std::max(array[21], array[33]);
    array[21] = tmp;
    tmp = std::min(array[22], array[34]);
    array[34] = std::max(array[22], array[34]);
    array[22] = tmp;
    tmp = std::min(array[23], array[35]);
    array[35] = std::max(array[23], array[35]);
    array[23] = tmp;
    tmp = std::min(array[28], array[40]);
    array[40] = std::max(array[28], array[40]);
    array[28] = tmp;
    tmp = std::min(array[29], array[41]);
    array[41] = std::max(array[29], array[41]);
    array[29] = tmp;
    tmp = std::min(array[30], array[42]);
    array[42] = std::max(array[30], array[42]);
    array[30] = tmp;
    tmp = std::min(array[31], array[43]);
    array[43] = std::max(array[31], array[43]);
    array[31] = tmp;
    tmp = std::min(array[36], array[48]);
    array[48] = std::max(array[36], array[48]);
    array[36] = tmp;
    tmp = std::min(array[4], array[8]);
    array[8] = std::max(array[4], array[8]);
    array[4] = tmp;
    tmp = std::min(array[5], array[9]);
    array[9] = std::max(array[5], array[9]);
    array[5] = tmp;
    tmp = std::min(array[6], array[10]);
    array[10] = std::max(array[6], array[10]);
    array[6] = tmp;
    tmp = std::min(array[7], array[11]);
    array[11] = std::max(array[7], array[11]);
    array[7] = tmp;
    tmp = std::min(array[12], array[16]);
    array[16] = std::max(array[12], array[16]);
    array[12] = tmp;
    tmp = std::min(array[13], array[17]);
    array[17] = std::max(array[13], array[17]);
    array[13] = tmp;
    tmp = std::min(array[14], array[18]);
    array[18] = std::max(array[14], array[18]);
    array[14] = tmp;
    tmp = std::min(array[15], array[19]);
    array[19] = std::max(array[15], array[19]);
    array[15] = tmp;
    tmp = std::min(array[20], array[24]);
    array[24] = std::max(array[20], array[24]);
    array[20] = tmp;
    tmp = std::min(array[21], array[25]);
    array[25] = std::max(array[21], array[25]);
    array[21] = tmp;
    tmp = std::min(array[22], array[26]);
    array[26] = std::max(array[22], array[26]);
    array[22] = tmp;
    tmp = std::min(array[23], array[27]);
    array[27] = std::max(array[23], array[27]);
    array[23] = tmp;
    tmp = std::min(array[28], array[32]);
    array[32] = std::max(array[28], array[32]);
    array[28] = tmp;
    tmp = std::min(array[29], array[33]);
    array[33] = std::max(array[29], array[33]);
    array[29] = tmp;
    tmp = std::min(array[30], array[34]);
    array[34] = std::max(array[30], array[34]);
    array[30] = tmp;
    tmp = std::min(array[31], array[35]);
    array[35] = std::max(array[31], array[35]);
    array[31] = tmp;
    tmp = std::min(array[36], array[40]);
    array[40] = std::max(array[36], array[40]);
    array[36] = tmp;
    tmp = std::min(array[37], array[41]);
    array[41] = std::max(array[37], array[41]);
    array[37] = tmp;
    tmp = std::min(array[38], array[42]);
    array[42] = std::max(array[38], array[42]);
    array[38] = tmp;
    tmp = std::min(array[39], array[43]);
    array[43] = std::max(array[39], array[43]);
    array[39] = tmp;
    tmp = std::min(array[44], array[48]);
    array[48] = std::max(array[44], array[48]);
    array[44] = tmp;
    tmp = std::min(array[0], array[2]);
    array[2] = std::max(array[0], array[2]);
    array[0] = tmp;
    tmp = std::min(array[1], array[3]);
    array[3] = std::max(array[1], array[3]);
    array[1] = tmp;
    tmp = std::min(array[4], array[6]);
    array[6] = std::max(array[4], array[6]);
    array[4] = tmp;
    tmp = std::min(array[5], array[7]);
    array[7] = std::max(array[5], array[7]);
    array[5] = tmp;
    tmp = std::min(array[8], array[10]);
    array[10] = std::max(array[8], array[10]);
    array[8] = tmp;
    tmp = std::min(array[9], array[11]);
    array[11] = std::max(array[9], array[11]);
    array[9] = tmp;
    tmp = std::min(array[12], array[14]);
    array[14] = std::max(array[12], array[14]);
    array[12] = tmp;
    tmp = std::min(array[13], array[15]);
    array[15] = std::max(array[13], array[15]);
    array[13] = tmp;
    tmp = std::min(array[16], array[18]);
    array[18] = std::max(array[16], array[18]);
    array[16] = tmp;
    tmp = std::min(array[17], array[19]);
    array[19] = std::max(array[17], array[19]);
    array[17] = tmp;
    tmp = std::min(array[20], array[22]);
    array[22] = std::max(array[20], array[22]);
    array[20] = tmp;
    tmp = std::min(array[21], array[23]);
    array[23] = std::max(array[21], array[23]);
    array[21] = tmp;
    tmp = std::min(array[24], array[26]);
    array[26] = std::max(array[24], array[26]);
    array[24] = tmp;
    tmp = std::min(array[25], array[27]);
    array[27] = std::max(array[25], array[27]);
    array[25] = tmp;
    tmp = std::min(array[28], array[30]);
    array[30] = std::max(array[28], array[30]);
    array[28] = tmp;
    tmp = std::min(array[29], array[31]);
    array[31] = std::max(array[29], array[31]);
    array[29] = tmp;
    tmp = std::min(array[32], array[34]);
    array[34] = std::max(array[32], array[34]);
    array[32] = tmp;
    tmp = std::min(array[33], array[35]);
    array[35] = std::max(array[33], array[35]);
    array[33] = tmp;
    tmp = std::min(array[36], array[38]);
    array[38] = std::max(array[36], array[38]);
    array[36] = tmp;
    tmp = std::min(array[37], array[39]);
    array[39] = std::max(array[37], array[39]);
    array[37] = tmp;
    tmp = std::min(array[40], array[42]);
    array[42] = std::max(array[40], array[42]);
    array[40] = tmp;
    tmp = std::min(array[41], array[43]);
    array[43] = std::max(array[41], array[43]);
    array[41] = tmp;
    tmp = std::min(array[44], array[46]);
    array[46] = std::max(array[44], array[46]);
    array[44] = tmp;
    tmp = std::min(array[45], array[47]);
    array[47] = std::max(array[45], array[47]);
    array[45] = tmp;
    tmp = std::min(array[2], array[32]);
    array[32] = std::max(array[2], array[32]);
    array[2] = tmp;
    tmp = std::min(array[3], array[33]);
    array[33] = std::max(array[3], array[33]);
    array[3] = tmp;
    tmp = std::min(array[6], array[36]);
    array[36] = std::max(array[6], array[36]);
    array[6] = tmp;
    tmp = std::min(array[7], array[37]);
    array[37] = std::max(array[7], array[37]);
    array[7] = tmp;
    tmp = std::min(array[10], array[40]);
    array[40] = std::max(array[10], array[40]);
    array[10] = tmp;
    tmp = std::min(array[11], array[41]);
    array[41] = std::max(array[11], array[41]);
    array[11] = tmp;
    tmp = std::min(array[14], array[44]);
    array[44] = std::max(array[14], array[44]);
    array[14] = tmp;
    tmp = std::min(array[15], array[45]);
    array[45] = std::max(array[15], array[45]);
    array[15] = tmp;
    tmp = std::min(array[18], array[48]);
    array[48] = std::max(array[18], array[48]);
    array[18] = tmp;
    tmp = std::min(array[2], array[16]);
    array[16] = std::max(array[2], array[16]);
    array[2] = tmp;
    tmp = std::min(array[3], array[17]);
    array[17] = std::max(array[3], array[17]);
    array[3] = tmp;
    tmp = std::min(array[6], array[20]);
    array[20] = std::max(array[6], array[20]);
    array[6] = tmp;
    tmp = std::min(array[7], array[21]);
    array[21] = std::max(array[7], array[21]);
    array[7] = tmp;
    tmp = std::min(array[10], array[24]);
    array[24] = std::max(array[10], array[24]);
    array[10] = tmp;
    tmp = std::min(array[11], array[25]);
    array[25] = std::max(array[11], array[25]);
    array[11] = tmp;
    tmp = std::min(array[14], array[28]);
    array[28] = std::max(array[14], array[28]);
    array[14] = tmp;
    tmp = std::min(array[15], array[29]);
    array[29] = std::max(array[15], array[29]);
    array[15] = tmp;
    tmp = std::min(array[18], array[32]);
    array[32] = std::max(array[18], array[32]);
    array[18] = tmp;
    tmp = std::min(array[19], array[33]);
    array[33] = std::max(array[19], array[33]);
    array[19] = tmp;
    tmp = std::min(array[22], array[36]);
    array[36] = std::max(array[22], array[36]);
    array[22] = tmp;
    tmp = std::min(array[23], array[37]);
    array[37] = std::max(array[23], array[37]);
    array[23] = tmp;
    tmp = std::min(array[26], array[40]);
    array[40] = std::max(array[26], array[40]);
    array[26] = tmp;
    tmp = std::min(array[27], array[41]);
    array[41] = std::max(array[27], array[41]);
    array[27] = tmp;
    tmp = std::min(array[30], array[44]);
    array[44] = std::max(array[30], array[44]);
    array[30] = tmp;
    tmp = std::min(array[31], array[45]);
    array[45] = std::max(array[31], array[45]);
    array[31] = tmp;
    tmp = std::min(array[34], array[48]);
    array[48] = std::max(array[34], array[48]);
    array[34] = tmp;
    tmp = std::min(array[2], array[8]);
    array[8] = std::max(array[2], array[8]);
    array[2] = tmp;
    tmp = std::min(array[3], array[9]);
    array[9] = std::max(array[3], array[9]);
    array[3] = tmp;
    tmp = std::min(array[6], array[12]);
    array[12] = std::max(array[6], array[12]);
    array[6] = tmp;
    tmp = std::min(array[7], array[13]);
    array[13] = std::max(array[7], array[13]);
    array[7] = tmp;
    tmp = std::min(array[10], array[16]);
    array[16] = std::max(array[10], array[16]);
    array[10] = tmp;
    tmp = std::min(array[11], array[17]);
    array[17] = std::max(array[11], array[17]);
    array[11] = tmp;
    tmp = std::min(array[14], array[20]);
    array[20] = std::max(array[14], array[20]);
    array[14] = tmp;
    tmp = std::min(array[15], array[21]);
    array[21] = std::max(array[15], array[21]);
    array[15] = tmp;
    tmp = std::min(array[18], array[24]);
    array[24] = std::max(array[18], array[24]);
    array[18] = tmp;
    tmp = std::min(array[19], array[25]);
    array[25] = std::max(array[19], array[25]);
    array[19] = tmp;
    tmp = std::min(array[22], array[28]);
    array[28] = std::max(array[22], array[28]);
    array[22] = tmp;
    tmp = std::min(array[23], array[29]);
    array[29] = std::max(array[23], array[29]);
    array[23] = tmp;
    tmp = std::min(array[26], array[32]);
    array[32] = std::max(array[26], array[32]);
    array[26] = tmp;
    tmp = std::min(array[27], array[33]);
    array[33] = std::max(array[27], array[33]);
    array[27] = tmp;
    tmp = std::min(array[30], array[36]);
    array[36] = std::max(array[30], array[36]);
    array[30] = tmp;
    tmp = std::min(array[31], array[37]);
    array[37] = std::max(array[31], array[37]);
    array[31] = tmp;
    tmp = std::min(array[34], array[40]);
    array[40] = std::max(array[34], array[40]);
    array[34] = tmp;
    tmp = std::min(array[35], array[41]);
    array[41] = std::max(array[35], array[41]);
    array[35] = tmp;
    tmp = std::min(array[38], array[44]);
    array[44] = std::max(array[38], array[44]);
    array[38] = tmp;
    tmp = std::min(array[39], array[45]);
    array[45] = std::max(array[39], array[45]);
    array[39] = tmp;
    tmp = std::min(array[42], array[48]);
    array[48] = std::max(array[42], array[48]);
    array[42] = tmp;
    tmp = std::min(array[2], array[4]);
    array[4] = std::max(array[2], array[4]);
    array[2] = tmp;
    tmp = std::min(array[3], array[5]);
    array[5] = std::max(array[3], array[5]);
    array[3] = tmp;
    tmp = std::min(array[6], array[8]);
    array[8] = std::max(array[6], array[8]);
    array[6] = tmp;
    tmp = std::min(array[7], array[9]);
    array[9] = std::max(array[7], array[9]);
    array[7] = tmp;
    tmp = std::min(array[10], array[12]);
    array[12] = std::max(array[10], array[12]);
    array[10] = tmp;
    tmp = std::min(array[11], array[13]);
    array[13] = std::max(array[11], array[13]);
    array[11] = tmp;
    tmp = std::min(array[14], array[16]);
    array[16] = std::max(array[14], array[16]);
    array[14] = tmp;
    tmp = std::min(array[15], array[17]);
    array[17] = std::max(array[15], array[17]);
    array[15] = tmp;
    tmp = std::min(array[18], array[20]);
    array[20] = std::max(array[18], array[20]);
    array[18] = tmp;
    tmp = std::min(array[19], array[21]);
    array[21] = std::max(array[19], array[21]);
    array[19] = tmp;
    tmp = std::min(array[22], array[24]);
    array[24] = std::max(array[22], array[24]);
    array[22] = tmp;
    tmp = std::min(array[23], array[25]);
    array[25] = std::max(array[23], array[25]);
    array[23] = tmp;
    tmp = std::min(array[26], array[28]);
    array[28] = std::max(array[26], array[28]);
    array[26] = tmp;
    tmp = std::min(array[27], array[29]);
    array[29] = std::max(array[27], array[29]);
    array[27] = tmp;
    tmp = std::min(array[30], array[32]);
    array[32] = std::max(array[30], array[32]);
    array[30] = tmp;
    tmp = std::min(array[31], array[33]);
    array[33] = std::max(array[31], array[33]);
    array[31] = tmp;
    tmp = std::min(array[34], array[36]);
    array[36] = std::max(array[34], array[36]);
    array[34] = tmp;
    tmp = std::min(array[35], array[37]);
    array[37] = std::max(array[35], array[37]);
    array[35] = tmp;
    tmp = std::min(array[38], array[40]);
    array[40] = std::max(array[38], array[40]);
    array[38] = tmp;
    tmp = std::min(array[39], array[41]);
    array[41] = std::max(array[39], array[41]);
    array[39] = tmp;
    tmp = std::min(array[42], array[44]);
    array[44] = std::max(array[42], array[44]);
    array[42] = tmp;
    tmp = std::min(array[43], array[45]);
    array[45] = std::max(array[43], array[45]);
    array[43] = tmp;
    tmp = std::min(array[46], array[48]);
    array[48] = std::max(array[46], array[48]);
    array[46] = tmp;
    array[1] = std::max(array[0], array[1]);
    array[3] = std::max(array[2], array[3]);
    array[5] = std::max(array[4], array[5]);
    array[7] = std::max(array[6], array[7]);
    array[9] = std::max(array[8], array[9]);
    array[11] = std::max(array[10], array[11]);
    array[13] = std::max(array[12], array[13]);
    array[15] = std::max(array[14], array[15]);
    array[17] = std::max(array[16], array[17]);
    array[19] = std::max(array[18], array[19]);
    array[21] = std::max(array[20], array[21]);
    array[23] = std::max(array[22], array[23]);
    array[24] = std::min(array[24], array[25]);
    array[26] = std::min(array[26], array[27]);
    array[28] = std::min(array[28], array[29]);
    array[30] = std::min(array[30], array[31]);
    array[32] = std::min(array[32], array[33]);
    array[34] = std::min(array[34], array[35]);
    array[36] = std::min(array[36], array[37]);
    array[38] = std::min(array[38], array[39]);
    array[40] = std::min(array[40], array[41]);
    array[42] = std::min(array[42], array[43]);
    array[44] = std::min(array[44], array[45]);
    array[46] = std::min(array[46], array[47]);
    array[32] = std::max(array[1], array[32]);
    array[34] = std::max(array[3], array[34]);
    array[36] = std::max(array[5], array[36]);
    array[38] = std::max(array[7], array[38]);
    array[9] = std::min(array[9], array[40]);
    array[11] = std::min(array[11], array[42]);
    array[13] = std::min(array[13], array[44]);
    array[15] = std::min(array[15], array[46]);
    array[17] = std::min(array[17], array[48]);
    array[24] = std::max(array[9], array[24]);
    array[26] = std::max(array[11], array[26]);
    array[28] = std::max(array[13], array[28]);
    array[30] = std::max(array[15], array[30]);
    array[17] = std::min(array[17], array[32]);
    array[19] = std::min(array[19], array[34]);
    array[21] = std::min(array[21], array[36]);
    array[23] = std::min(array[23], array[38]);
    array[24] = std::max(array[17], array[24]);
    array[26] = std::max(array[19], array[26]);
    array[21] = std::min(array[21], array[28]);
    array[23] = std::min(array[23], array[30]);
    array[24] = std::max(array[21], array[24]);
    array[23] = std::min(array[23], array[26]);
    return std::max(array[23], array[24]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 49> array)
{
    vfloat tmp = vminf(array[0], array[32]);
    array[32] = vmaxf(array[0], array[32]);
    array[0] = tmp;
    tmp = vminf(array[1], array[33]);
    array[33] = vmaxf(array[1], array[33]);
    array[1] = tmp;
    tmp = vminf(array[2], array[34]);
    array[34] = vmaxf(array[2], array[34]);
    array[2] = tmp;
    tmp = vminf(array[3], array[35]);
    array[35] = vmaxf(array[3], array[35]);
    array[3] = tmp;
    tmp = vminf(array[4], array[36]);
    array[36] = vmaxf(array[4], array[36]);
    array[4] = tmp;
    tmp = vminf(array[5], array[37]);
    array[37] = vmaxf(array[5], array[37]);
    array[5] = tmp;
    tmp = vminf(array[6], array[38]);
    array[38] = vmaxf(array[6], array[38]);
    array[6] = tmp;
    tmp = vminf(array[7], array[39]);
    array[39] = vmaxf(array[7], array[39]);
    array[7] = tmp;
    tmp = vminf(array[8], array[40]);
    array[40] = vmaxf(array[8], array[40]);
    array[8] = tmp;
    tmp = vminf(array[9], array[41]);
    array[41] = vmaxf(array[9], array[41]);
    array[9] = tmp;
    tmp = vminf(array[10], array[42]);
    array[42] = vmaxf(array[10], array[42]);
    array[10] = tmp;
    tmp = vminf(array[11], array[43]);
    array[43] = vmaxf(array[11], array[43]);
    array[11] = tmp;
    tmp = vminf(array[12], array[44]);
    array[44] = vmaxf(array[12], array[44]);
    array[12] = tmp;
    tmp = vminf(array[13], array[45]);
    array[45] = vmaxf(array[13], array[45]);
    array[13] = tmp;
    tmp = vminf(array[14], array[46]);
    array[46] = vmaxf(array[14], array[46]);
    array[14] = tmp;
    tmp = vminf(array[15], array[47]);
    array[47] = vmaxf(array[15], array[47]);
    array[15] = tmp;
    tmp = vminf(array[16], array[48]);
    array[48] = vmaxf(array[16], array[48]);
    array[16] = tmp;
    tmp = vminf(array[0], array[16]);
    array[16] = vmaxf(array[0], array[16]);
    array[0] = tmp;
    tmp = vminf(array[1], array[17]);
    array[17] = vmaxf(array[1], array[17]);
    array[1] = tmp;
    tmp = vminf(array[2], array[18]);
    array[18] = vmaxf(array[2], array[18]);
    array[2] = tmp;
    tmp = vminf(array[3], array[19]);
    array[19] = vmaxf(array[3], array[19]);
    array[3] = tmp;
    tmp = vminf(array[4], array[20]);
    array[20] = vmaxf(array[4], array[20]);
    array[4] = tmp;
    tmp = vminf(array[5], array[21]);
    array[21] = vmaxf(array[5], array[21]);
    array[5] = tmp;
    tmp = vminf(array[6], array[22]);
    array[22] = vmaxf(array[6], array[22]);
    array[6] = tmp;
    tmp = vminf(array[7], array[23]);
    array[23] = vmaxf(array[7], array[23]);
    array[7] = tmp;
    tmp = vminf(array[8], array[24]);
    array[24] = vmaxf(array[8], array[24]);
    array[8] = tmp;
    tmp = vminf(array[9], array[25]);
    array[25] = vmaxf(array[9], array[25]);
    array[9] = tmp;
    tmp = vminf(array[10], array[26]);
    array[26] = vmaxf(array[10], array[26]);
    array[10] = tmp;
    tmp = vminf(array[11], array[27]);
    array[27] = vmaxf(array[11], array[27]);
    array[11] = tmp;
    tmp = vminf(array[12], array[28]);
    array[28] = vmaxf(array[12], array[28]);
    array[12] = tmp;
    tmp = vminf(array[13], array[29]);
    array[29] = vmaxf(array[13], array[29]);
    array[13] = tmp;
    tmp = vminf(array[14], array[30]);
    array[30] = vmaxf(array[14], array[30]);
    array[14] = tmp;
    tmp = vminf(array[15], array[31]);
    array[31] = vmaxf(array[15], array[31]);
    array[15] = tmp;
    tmp = vminf(array[32], array[48]);
    array[48] = vmaxf(array[32], array[48]);
    array[32] = tmp;
    tmp = vminf(array[16], array[32]);
    array[32] = vmaxf(array[16], array[32]);
    array[16] = tmp;
    tmp = vminf(array[17], array[33]);
    array[33] = vmaxf(array[17], array[33]);
    array[17] = tmp;
    tmp = vminf(array[18], array[34]);
    array[34] = vmaxf(array[18], array[34]);
    array[18] = tmp;
    tmp = vminf(array[19], array[35]);
    array[35] = vmaxf(array[19], array[35]);
    array[19] = tmp;
    tmp = vminf(array[20], array[36]);
    array[36] = vmaxf(array[20], array[36]);
    array[20] = tmp;
    tmp = vminf(array[21], array[37]);
    array[37] = vmaxf(array[21], array[37]);
    array[21] = tmp;
    tmp = vminf(array[22], array[38]);
    array[38] = vmaxf(array[22], array[38]);
    array[22] = tmp;
    tmp = vminf(array[23], array[39]);
    array[39] = vmaxf(array[23], array[39]);
    array[23] = tmp;
    tmp = vminf(array[24], array[40]);
    array[40] = vmaxf(array[24], array[40]);
    array[24] = tmp;
    tmp = vminf(array[25], array[41]);
    array[41] = vmaxf(array[25], array[41]);
    array[25] = tmp;
    tmp = vminf(array[26], array[42]);
    array[42] = vmaxf(array[26], array[42]);
    array[26] = tmp;
    tmp = vminf(array[27], array[43]);
    array[43] = vmaxf(array[27], array[43]);
    array[27] = tmp;
    tmp = vminf(array[28], array[44]);
    array[44] = vmaxf(array[28], array[44]);
    array[28] = tmp;
    tmp = vminf(array[29], array[45]);
    array[45] = vmaxf(array[29], array[45]);
    array[29] = tmp;
    tmp = vminf(array[30], array[46]);
    array[46] = vmaxf(array[30], array[46]);
    array[30] = tmp;
    tmp = vminf(array[31], array[47]);
    array[47] = vmaxf(array[31], array[47]);
    array[31] = tmp;
    tmp = vminf(array[0], array[8]);
    array[8] = vmaxf(array[0], array[8]);
    array[0] = tmp;
    tmp = vminf(array[1], array[9]);
    array[9] = vmaxf(array[1], array[9]);
    array[1] = tmp;
    tmp = vminf(array[2], array[10]);
    array[10] = vmaxf(array[2], array[10]);
    array[2] = tmp;
    tmp = vminf(array[3], array[11]);
    array[11] = vmaxf(array[3], array[11]);
    array[3] = tmp;
    tmp = vminf(array[4], array[12]);
    array[12] = vmaxf(array[4], array[12]);
    array[4] = tmp;
    tmp = vminf(array[5], array[13]);
    array[13] = vmaxf(array[5], array[13]);
    array[5] = tmp;
    tmp = vminf(array[6], array[14]);
    array[14] = vmaxf(array[6], array[14]);
    array[6] = tmp;
    tmp = vminf(array[7], array[15]);
    array[15] = vmaxf(array[7], array[15]);
    array[7] = tmp;
    tmp = vminf(array[16], array[24]);
    array[24] = vmaxf(array[16], array[24]);
    array[16] = tmp;
    tmp = vminf(array[17], array[25]);
    array[25] = vmaxf(array[17], array[25]);
    array[17] = tmp;
    tmp = vminf(array[18], array[26]);
    array[26] = vmaxf(array[18], array[26]);
    array[18] = tmp;
    tmp = vminf(array[19], array[27]);
    array[27] = vmaxf(array[19], array[27]);
    array[19] = tmp;
    tmp = vminf(array[20], array[28]);
    array[28] = vmaxf(array[20], array[28]);
    array[20] = tmp;
    tmp = vminf(array[21], array[29]);
    array[29] = vmaxf(array[21], array[29]);
    array[21] = tmp;
    tmp = vminf(array[22], array[30]);
    array[30] = vmaxf(array[22], array[30]);
    array[22] = tmp;
    tmp = vminf(array[23], array[31]);
    array[31] = vmaxf(array[23], array[31]);
    array[23] = tmp;
    tmp = vminf(array[32], array[40]);
    array[40] = vmaxf(array[32], array[40]);
    array[32] = tmp;
    tmp = vminf(array[33], array[41]);
    array[41] = vmaxf(array[33], array[41]);
    array[33] = tmp;
    tmp = vminf(array[34], array[42]);
    array[42] = vmaxf(array[34], array[42]);
    array[34] = tmp;
    tmp = vminf(array[35], array[43]);
    array[43] = vmaxf(array[35], array[43]);
    array[35] = tmp;
    tmp = vminf(array[36], array[44]);
    array[44] = vmaxf(array[36], array[44]);
    array[36] = tmp;
    tmp = vminf(array[37], array[45]);
    array[45] = vmaxf(array[37], array[45]);
    array[37] = tmp;
    tmp = vminf(array[38], array[46]);
    array[46] = vmaxf(array[38], array[46]);
    array[38] = tmp;
    tmp = vminf(array[39], array[47]);
    array[47] = vmaxf(array[39], array[47]);
    array[39] = tmp;
    tmp = vminf(array[8], array[32]);
    array[32] = vmaxf(array[8], array[32]);
    array[8] = tmp;
    tmp = vminf(array[9], array[33]);
    array[33] = vmaxf(array[9], array[33]);
    array[9] = tmp;
    tmp = vminf(array[10], array[34]);
    array[34] = vmaxf(array[10], array[34]);
    array[10] = tmp;
    tmp = vminf(array[11], array[35]);
    array[35] = vmaxf(array[11], array[35]);
    array[11] = tmp;
    tmp = vminf(array[12], array[36]);
    array[36] = vmaxf(array[12], array[36]);
    array[12] = tmp;
    tmp = vminf(array[13], array[37]);
    array[37] = vmaxf(array[13], array[37]);
    array[13] = tmp;
    tmp = vminf(array[14], array[38]);
    array[38] = vmaxf(array[14], array[38]);
    array[14] = tmp;
    tmp = vminf(array[15], array[39]);
    array[39] = vmaxf(array[15], array[39]);
    array[15] = tmp;
    tmp = vminf(array[24], array[48]);
    array[48] = vmaxf(array[24], array[48]);
    array[24] = tmp;
    tmp = vminf(array[8], array[16]);
    array[16] = vmaxf(array[8], array[16]);
    array[8] = tmp;
    tmp = vminf(array[9], array[17]);
    array[17] = vmaxf(array[9], array[17]);
    array[9] = tmp;
    tmp = vminf(array[10], array[18]);
    array[18] = vmaxf(array[10], array[18]);
    array[10] = tmp;
    tmp = vminf(array[11], array[19]);
    array[19] = vmaxf(array[11], array[19]);
    array[11] = tmp;
    tmp = vminf(array[12], array[20]);
    array[20] = vmaxf(array[12], array[20]);
    array[12] = tmp;
    tmp = vminf(array[13], array[21]);
    array[21] = vmaxf(array[13], array[21]);
    array[13] = tmp;
    tmp = vminf(array[14], array[22]);
    array[22] = vmaxf(array[14], array[22]);
    array[14] = tmp;
    tmp = vminf(array[15], array[23]);
    array[23] = vmaxf(array[15], array[23]);
    array[15] = tmp;
    tmp = vminf(array[24], array[32]);
    array[32] = vmaxf(array[24], array[32]);
    array[24] = tmp;
    tmp = vminf(array[25], array[33]);
    array[33] = vmaxf(array[25], array[33]);
    array[25] = tmp;
    tmp = vminf(array[26], array[34]);
    array[34] = vmaxf(array[26], array[34]);
    array[26] = tmp;
    tmp = vminf(array[27], array[35]);
    array[35] = vmaxf(array[27], array[35]);
    array[27] = tmp;
    tmp = vminf(array[28], array[36]);
    array[36] = vmaxf(array[28], array[36]);
    array[28] = tmp;
    tmp = vminf(array[29], array[37]);
    array[37] = vmaxf(array[29], array[37]);
    array[29] = tmp;
    tmp = vminf(array[30], array[38]);
    array[38] = vmaxf(array[30], array[38]);
    array[30] = tmp;
    tmp = vminf(array[31], array[39]);
    array[39] = vmaxf(array[31], array[39]);
    array[31] = tmp;
    tmp = vminf(array[40], array[48]);
    array[48] = vmaxf(array[40], array[48]);
    array[40] = tmp;
    tmp = vminf(array[0], array[4]);
    array[4] = vmaxf(array[0], array[4]);
    array[0] = tmp;
    tmp = vminf(array[1], array[5]);
    array[5] = vmaxf(array[1], array[5]);
    array[1] = tmp;
    tmp = vminf(array[2], array[6]);
    array[6] = vmaxf(array[2], array[6]);
    array[2] = tmp;
    tmp = vminf(array[3], array[7]);
    array[7] = vmaxf(array[3], array[7]);
    array[3] = tmp;
    tmp = vminf(array[8], array[12]);
    array[12] = vmaxf(array[8], array[12]);
    array[8] = tmp;
    tmp = vminf(array[9], array[13]);
    array[13] = vmaxf(array[9], array[13]);
    array[9] = tmp;
    tmp = vminf(array[10], array[14]);
    array[14] = vmaxf(array[10], array[14]);
    array[10] = tmp;
    tmp = vminf(array[11], array[15]);
    array[15] = vmaxf(array[11], array[15]);
    array[11] = tmp;
    tmp = vminf(array[16], array[20]);
    array[20] = vmaxf(array[16], array[20]);
    array[16] = tmp;
    tmp = vminf(array[17], array[21]);
    array[21] = vmaxf(array[17], array[21]);
    array[17] = tmp;
    tmp = vminf(array[18], array[22]);
    array[22] = vmaxf(array[18], array[22]);
    array[18] = tmp;
    tmp = vminf(array[19], array[23]);
    array[23] = vmaxf(array[19], array[23]);
    array[19] = tmp;
    tmp = vminf(array[24], array[28]);
    array[28] = vmaxf(array[24], array[28]);
    array[24] = tmp;
    tmp = vminf(array[25], array[29]);
    array[29] = vmaxf(array[25], array[29]);
    array[25] = tmp;
    tmp = vminf(array[26], array[30]);
    array[30] = vmaxf(array[26], array[30]);
    array[26] = tmp;
    tmp = vminf(array[27], array[31]);
    array[31] = vmaxf(array[27], array[31]);
    array[27] = tmp;
    tmp = vminf(array[32], array[36]);
    array[36] = vmaxf(array[32], array[36]);
    array[32] = tmp;
    tmp = vminf(array[33], array[37]);
    array[37] = vmaxf(array[33], array[37]);
    array[33] = tmp;
    tmp = vminf(array[34], array[38]);
    array[38] = vmaxf(array[34], array[38]);
    array[34] = tmp;
    tmp = vminf(array[35], array[39]);
    array[39] = vmaxf(array[35], array[39]);
    array[35] = tmp;
    tmp = vminf(array[40], array[44]);
    array[44] = vmaxf(array[40], array[44]);
    array[40] = tmp;
    tmp = vminf(array[41], array[45]);
    array[45] = vmaxf(array[41], array[45]);
    array[41] = tmp;
    tmp = vminf(array[42], array[46]);
    array[46] = vmaxf(array[42], array[46]);
    array[42] = tmp;
    tmp = vminf(array[43], array[47]);
    array[47] = vmaxf(array[43], array[47]);
    array[43] = tmp;
    tmp = vminf(array[4], array[32]);
    array[32] = vmaxf(array[4], array[32]);
    array[4] = tmp;
    tmp = vminf(array[5], array[33]);
    array[33] = vmaxf(array[5], array[33]);
    array[5] = tmp;
    tmp = vminf(array[6], array[34]);
    array[34] = vmaxf(array[6], array[34]);
    array[6] = tmp;
    tmp = vminf(array[7], array[35]);
    array[35] = vmaxf(array[7], array[35]);
    array[7] = tmp;
    tmp = vminf(array[12], array[40]);
    array[40] = vmaxf(array[12], array[40]);
    array[12] = tmp;
    tmp = vminf(array[13], array[41]);
    array[41] = vmaxf(array[13], array[41]);
    array[13] = tmp;
    tmp = vminf(array[14], array[42]);
    array[42] = vmaxf(array[14], array[42]);
    array[14] = tmp;
    tmp = vminf(array[15], array[43]);
    array[43] = vmaxf(array[15], array[43]);
    array[15] = tmp;
    tmp = vminf(array[20], array[48]);
    array[48] = vmaxf(array[20], array[48]);
    array[20] = tmp;
    tmp = vminf(array[4], array[16]);
    array[16] = vmaxf(array[4], array[16]);
    array[4] = tmp;
    tmp = vminf(array[5], array[17]);
    array[17] = vmaxf(array[5], array[17]);
    array[5] = tmp;
    tmp = vminf(array[6], array[18]);
    array[18] = vmaxf(array[6], array[18]);
    array[6] = tmp;
    tmp = vminf(array[7], array[19]);
    array[19] = vmaxf(array[7], array[19]);
    array[7] = tmp;
    tmp = vminf(array[12], array[24]);
    array[24] = vmaxf(array[12], array[24]);
    array[12] = tmp;
    tmp = vminf(array[13], array[25]);
    array[25] = vmaxf(array[13], array[25]);
    array[13] = tmp;
    tmp = vminf(array[14], array[26]);
    array[26] = vmaxf(array[14], array[26]);
    array[14] = tmp;
    tmp = vminf(array[15], array[27]);
    array[27] = vmaxf(array[15], array[27]);
    array[15] = tmp;
    tmp = vminf(array[20], array[32]);
    array[32] = vmaxf(array[20], array[32]);
    array[20] = tmp;
    tmp = vminf(array[21], array[33]);
    array[33] = vmaxf(array[21], array[33]);
    array[21] = tmp;
    tmp = vminf(array[22], array[34]);
    array[34] = vmaxf(array[22], array[34]);
    array[22] = tmp;
    tmp = vminf(array[23], array[35]);
    array[35] = vmaxf(array[23], array[35]);
    array[23] = tmp;
    tmp = vminf(array[28], array[40]);
    array[40] = vmaxf(array[28], array[40]);
    array[28] = tmp;
    tmp = vminf(array[29], array[41]);
    array[41] = vmaxf(array[29], array[41]);
    array[29] = tmp;
    tmp = vminf(array[30], array[42]);
    array[42] = vmaxf(array[30], array[42]);
    array[30] = tmp;
    tmp = vminf(array[31], array[43]);
    array[43] = vmaxf(array[31], array[43]);
    array[31] = tmp;
    tmp = vminf(array[36], array[48]);
    array[48] = vmaxf(array[36], array[48]);
    array[36] = tmp;
    tmp = vminf(array[4], array[8]);
    array[8] = vmaxf(array[4], array[8]);
    array[4] = tmp;
    tmp = vminf(array[5], array[9]);
    array[9] = vmaxf(array[5], array[9]);
    array[5] = tmp;
    tmp = vminf(array[6], array[10]);
    array[10] = vmaxf(array[6], array[10]);
    array[6] = tmp;
    tmp = vminf(array[7], array[11]);
    array[11] = vmaxf(array[7], array[11]);
    array[7] = tmp;
    tmp = vminf(array[12], array[16]);
    array[16] = vmaxf(array[12], array[16]);
    array[12] = tmp;
    tmp = vminf(array[13], array[17]);
    array[17] = vmaxf(array[13], array[17]);
    array[13] = tmp;
    tmp = vminf(array[14], array[18]);
    array[18] = vmaxf(array[14], array[18]);
    array[14] = tmp;
    tmp = vminf(array[15], array[19]);
    array[19] = vmaxf(array[15], array[19]);
    array[15] = tmp;
    tmp = vminf(array[20], array[24]);
    array[24] = vmaxf(array[20], array[24]);
    array[20] = tmp;
    tmp = vminf(array[21], array[25]);
    array[25] = vmaxf(array[21], array[25]);
    array[21] = tmp;
    tmp = vminf(array[22], array[26]);
    array[26] = vmaxf(array[22], array[26]);
    array[22] = tmp;
    tmp = vminf(array[23], array[27]);
    array[27] = vmaxf(array[23], array[27]);
    array[23] = tmp;
    tmp = vminf(array[28], array[32]);
    array[32] = vmaxf(array[28], array[32]);
    array[28] = tmp;
    tmp = vminf(array[29], array[33]);
    array[33] = vmaxf(array[29], array[33]);
    array[29] = tmp;
    tmp = vminf(array[30], array[34]);
    array[34] = vmaxf(array[30], array[34]);
    array[30] = tmp;
    tmp = vminf(array[31], array[35]);
    array[35] = vmaxf(array[31], array[35]);
    array[31] = tmp;
    tmp = vminf(array[36], array[40]);
    array[40] = vmaxf(array[36], array[40]);
    array[36] = tmp;
    tmp = vminf(array[37], array[41]);
    array[41] = vmaxf(array[37], array[41]);
    array[37] = tmp;
    tmp = vminf(array[38], array[42]);
    array[42] = vmaxf(array[38], array[42]);
    array[38] = tmp;
    tmp = vminf(array[39], array[43]);
    array[43] = vmaxf(array[39], array[43]);
    array[39] = tmp;
    tmp = vminf(array[44], array[48]);
    array[48] = vmaxf(array[44], array[48]);
    array[44] = tmp;
    tmp = vminf(array[0], array[2]);
    array[2] = vmaxf(array[0], array[2]);
    array[0] = tmp;
    tmp = vminf(array[1], array[3]);
    array[3] = vmaxf(array[1], array[3]);
    array[1] = tmp;
    tmp = vminf(array[4], array[6]);
    array[6] = vmaxf(array[4], array[6]);
    array[4] = tmp;
    tmp = vminf(array[5], array[7]);
    array[7] = vmaxf(array[5], array[7]);
    array[5] = tmp;
    tmp = vminf(array[8], array[10]);
    array[10] = vmaxf(array[8], array[10]);
    array[8] = tmp;
    tmp = vminf(array[9], array[11]);
    array[11] = vmaxf(array[9], array[11]);
    array[9] = tmp;
    tmp = vminf(array[12], array[14]);
    array[14] = vmaxf(array[12], array[14]);
    array[12] = tmp;
    tmp = vminf(array[13], array[15]);
    array[15] = vmaxf(array[13], array[15]);
    array[13] = tmp;
    tmp = vminf(array[16], array[18]);
    array[18] = vmaxf(array[16], array[18]);
    array[16] = tmp;
    tmp = vminf(array[17], array[19]);
    array[19] = vmaxf(array[17], array[19]);
    array[17] = tmp;
    tmp = vminf(array[20], array[22]);
    array[22] = vmaxf(array[20], array[22]);
    array[20] = tmp;
    tmp = vminf(array[21], array[23]);
    array[23] = vmaxf(array[21], array[23]);
    array[21] = tmp;
    tmp = vminf(array[24], array[26]);
    array[26] = vmaxf(array[24], array[26]);
    array[24] = tmp;
    tmp = vminf(array[25], array[27]);
    array[27] = vmaxf(array[25], array[27]);
    array[25] = tmp;
    tmp = vminf(array[28], array[30]);
    array[30] = vmaxf(array[28], array[30]);
    array[28] = tmp;
    tmp = vminf(array[29], array[31]);
    array[31] = vmaxf(array[29], array[31]);
    array[29] = tmp;
    tmp = vminf(array[32], array[34]);
    array[34] = vmaxf(array[32], array[34]);
    array[32] = tmp;
    tmp = vminf(array[33], array[35]);
    array[35] = vmaxf(array[33], array[35]);
    array[33] = tmp;
    tmp = vminf(array[36], array[38]);
    array[38] = vmaxf(array[36], array[38]);
    array[36] = tmp;
    tmp = vminf(array[37], array[39]);
    array[39] = vmaxf(array[37], array[39]);
    array[37] = tmp;
    tmp = vminf(array[40], array[42]);
    array[42] = vmaxf(array[40], array[42]);
    array[40] = tmp;
    tmp = vminf(array[41], array[43]);
    array[43] = vmaxf(array[41], array[43]);
    array[41] = tmp;
    tmp = vminf(array[44], array[46]);
    array[46] = vmaxf(array[44], array[46]);
    array[44] = tmp;
    tmp = vminf(array[45], array[47]);
    array[47] = vmaxf(array[45], array[47]);
    array[45] = tmp;
    tmp = vminf(array[2], array[32]);
    array[32] = vmaxf(array[2], array[32]);
    array[2] = tmp;
    tmp = vminf(array[3], array[33]);
    array[33] = vmaxf(array[3], array[33]);
    array[3] = tmp;
    tmp = vminf(array[6], array[36]);
    array[36] = vmaxf(array[6], array[36]);
    array[6] = tmp;
    tmp = vminf(array[7], array[37]);
    array[37] = vmaxf(array[7], array[37]);
    array[7] = tmp;
    tmp = vminf(array[10], array[40]);
    array[40] = vmaxf(array[10], array[40]);
    array[10] = tmp;
    tmp = vminf(array[11], array[41]);
    array[41] = vmaxf(array[11], array[41]);
    array[11] = tmp;
    tmp = vminf(array[14], array[44]);
    array[44] = vmaxf(array[14], array[44]);
    array[14] = tmp;
    tmp = vminf(array[15], array[45]);
    array[45] = vmaxf(array[15], array[45]);
    array[15] = tmp;
    tmp = vminf(array[18], array[48]);
    array[48] = vmaxf(array[18], array[48]);
    array[18] = tmp;
    tmp = vminf(array[2], array[16]);
    array[16] = vmaxf(array[2], array[16]);
    array[2] = tmp;
    tmp = vminf(array[3], array[17]);
    array[17] = vmaxf(array[3], array[17]);
    array[3] = tmp;
    tmp = vminf(array[6], array[20]);
    array[20] = vmaxf(array[6], array[20]);
    array[6] = tmp;
    tmp = vminf(array[7], array[21]);
    array[21] = vmaxf(array[7], array[21]);
    array[7] = tmp;
    tmp = vminf(array[10], array[24]);
    array[24] = vmaxf(array[10], array[24]);
    array[10] = tmp;
    tmp = vminf(array[11], array[25]);
    array[25] = vmaxf(array[11], array[25]);
    array[11] = tmp;
    tmp = vminf(array[14], array[28]);
    array[28] = vmaxf(array[14], array[28]);
    array[14] = tmp;
    tmp = vminf(array[15], array[29]);
    array[29] = vmaxf(array[15], array[29]);
    array[15] = tmp;
    tmp = vminf(array[18], array[32]);
    array[32] = vmaxf(array[18], array[32]);
    array[18] = tmp;
    tmp = vminf(array[19], array[33]);
    array[33] = vmaxf(array[19], array[33]);
    array[19] = tmp;
    tmp = vminf(array[22], array[36]);
    array[36] = vmaxf(array[22], array[36]);
    array[22] = tmp;
    tmp = vminf(array[23], array[37]);
    array[37] = vmaxf(array[23], array[37]);
    array[23] = tmp;
    tmp = vminf(array[26], array[40]);
    array[40] = vmaxf(array[26], array[40]);
    array[26] = tmp;
    tmp = vminf(array[27], array[41]);
    array[41] = vmaxf(array[27], array[41]);
    array[27] = tmp;
    tmp = vminf(array[30], array[44]);
    array[44] = vmaxf(array[30], array[44]);
    array[30] = tmp;
    tmp = vminf(array[31], array[45]);
    array[45] = vmaxf(array[31], array[45]);
    array[31] = tmp;
    tmp = vminf(array[34], array[48]);
    array[48] = vmaxf(array[34], array[48]);
    array[34] = tmp;
    tmp = vminf(array[2], array[8]);
    array[8] = vmaxf(array[2], array[8]);
    array[2] = tmp;
    tmp = vminf(array[3], array[9]);
    array[9] = vmaxf(array[3], array[9]);
    array[3] = tmp;
    tmp = vminf(array[6], array[12]);
    array[12] = vmaxf(array[6], array[12]);
    array[6] = tmp;
    tmp = vminf(array[7], array[13]);
    array[13] = vmaxf(array[7], array[13]);
    array[7] = tmp;
    tmp = vminf(array[10], array[16]);
    array[16] = vmaxf(array[10], array[16]);
    array[10] = tmp;
    tmp = vminf(array[11], array[17]);
    array[17] = vmaxf(array[11], array[17]);
    array[11] = tmp;
    tmp = vminf(array[14], array[20]);
    array[20] = vmaxf(array[14], array[20]);
    array[14] = tmp;
    tmp = vminf(array[15], array[21]);
    array[21] = vmaxf(array[15], array[21]);
    array[15] = tmp;
    tmp = vminf(array[18], array[24]);
    array[24] = vmaxf(array[18], array[24]);
    array[18] = tmp;
    tmp = vminf(array[19], array[25]);
    array[25] = vmaxf(array[19], array[25]);
    array[19] = tmp;
    tmp = vminf(array[22], array[28]);
    array[28] = vmaxf(array[22], array[28]);
    array[22] = tmp;
    tmp = vminf(array[23], array[29]);
    array[29] = vmaxf(array[23], array[29]);
    array[23] = tmp;
    tmp = vminf(array[26], array[32]);
    array[32] = vmaxf(array[26], array[32]);
    array[26] = tmp;
    tmp = vminf(array[27], array[33]);
    array[33] = vmaxf(array[27], array[33]);
    array[27] = tmp;
    tmp = vminf(array[30], array[36]);
    array[36] = vmaxf(array[30], array[36]);
    array[30] = tmp;
    tmp = vminf(array[31], array[37]);
    array[37] = vmaxf(array[31], array[37]);
    array[31] = tmp;
    tmp = vminf(array[34], array[40]);
    array[40] = vmaxf(array[34], array[40]);
    array[34] = tmp;
    tmp = vminf(array[35], array[41]);
    array[41] = vmaxf(array[35], array[41]);
    array[35] = tmp;
    tmp = vminf(array[38], array[44]);
    array[44] = vmaxf(array[38], array[44]);
    array[38] = tmp;
    tmp = vminf(array[39], array[45]);
    array[45] = vmaxf(array[39], array[45]);
    array[39] = tmp;
    tmp = vminf(array[42], array[48]);
    array[48] = vmaxf(array[42], array[48]);
    array[42] = tmp;
    tmp = vminf(array[2], array[4]);
    array[4] = vmaxf(array[2], array[4]);
    array[2] = tmp;
    tmp = vminf(array[3], array[5]);
    array[5] = vmaxf(array[3], array[5]);
    array[3] = tmp;
    tmp = vminf(array[6], array[8]);
    array[8] = vmaxf(array[6], array[8]);
    array[6] = tmp;
    tmp = vminf(array[7], array[9]);
    array[9] = vmaxf(array[7], array[9]);
    array[7] = tmp;
    tmp = vminf(array[10], array[12]);
    array[12] = vmaxf(array[10], array[12]);
    array[10] = tmp;
    tmp = vminf(array[11], array[13]);
    array[13] = vmaxf(array[11], array[13]);
    array[11] = tmp;
    tmp = vminf(array[14], array[16]);
    array[16] = vmaxf(array[14], array[16]);
    array[14] = tmp;
    tmp = vminf(array[15], array[17]);
    array[17] = vmaxf(array[15], array[17]);
    array[15] = tmp;
    tmp = vminf(array[18], array[20]);
    array[20] = vmaxf(array[18], array[20]);
    array[18] = tmp;
    tmp = vminf(array[19], array[21]);
    array[21] = vmaxf(array[19], array[21]);
    array[19] = tmp;
    tmp = vminf(array[22], array[24]);
    array[24] = vmaxf(array[22], array[24]);
    array[22] = tmp;
    tmp = vminf(array[23], array[25]);
    array[25] = vmaxf(array[23], array[25]);
    array[23] = tmp;
    tmp = vminf(array[26], array[28]);
    array[28] = vmaxf(array[26], array[28]);
    array[26] = tmp;
    tmp = vminf(array[27], array[29]);
    array[29] = vmaxf(array[27], array[29]);
    array[27] = tmp;
    tmp = vminf(array[30], array[32]);
    array[32] = vmaxf(array[30], array[32]);
    array[30] = tmp;
    tmp = vminf(array[31], array[33]);
    array[33] = vmaxf(array[31], array[33]);
    array[31] = tmp;
    tmp = vminf(array[34], array[36]);
    array[36] = vmaxf(array[34], array[36]);
    array[34] = tmp;
    tmp = vminf(array[35], array[37]);
    array[37] = vmaxf(array[35], array[37]);
    array[35] = tmp;
    tmp = vminf(array[38], array[40]);
    array[40] = vmaxf(array[38], array[40]);
    array[38] = tmp;
    tmp = vminf(array[39], array[41]);
    array[41] = vmaxf(array[39], array[41]);
    array[39] = tmp;
    tmp = vminf(array[42], array[44]);
    array[44] = vmaxf(array[42], array[44]);
    array[42] = tmp;
    tmp = vminf(array[43], array[45]);
    array[45] = vmaxf(array[43], array[45]);
    array[43] = tmp;
    tmp = vminf(array[46], array[48]);
    array[48] = vmaxf(array[46], array[48]);
    array[46] = tmp;
    array[1] = vmaxf(array[0], array[1]);
    array[3] = vmaxf(array[2], array[3]);
    array[5] = vmaxf(array[4], array[5]);
    array[7] = vmaxf(array[6], array[7]);
    array[9] = vmaxf(array[8], array[9]);
    array[11] = vmaxf(array[10], array[11]);
    array[13] = vmaxf(array[12], array[13]);
    array[15] = vmaxf(array[14], array[15]);
    array[17] = vmaxf(array[16], array[17]);
    array[19] = vmaxf(array[18], array[19]);
    array[21] = vmaxf(array[20], array[21]);
    array[23] = vmaxf(array[22], array[23]);
    array[24] = vminf(array[24], array[25]);
    array[26] = vminf(array[26], array[27]);
    array[28] = vminf(array[28], array[29]);
    array[30] = vminf(array[30], array[31]);
    array[32] = vminf(array[32], array[33]);
    array[34] = vminf(array[34], array[35]);
    array[36] = vminf(array[36], array[37]);
    array[38] = vminf(array[38], array[39]);
    array[40] = vminf(array[40], array[41]);
    array[42] = vminf(array[42], array[43]);
    array[44] = vminf(array[44], array[45]);
    array[46] = vminf(array[46], array[47]);
    array[32] = vmaxf(array[1], array[32]);
    array[34] = vmaxf(array[3], array[34]);
    array[36] = vmaxf(array[5], array[36]);
    array[38] = vmaxf(array[7], array[38]);
    array[9] = vminf(array[9], array[40]);
    array[11] = vminf(array[11], array[42]);
    array[13] = vminf(array[13], array[44]);
    array[15] = vminf(array[15], array[46]);
    array[17] = vminf(array[17], array[48]);
    array[24] = vmaxf(array[9], array[24]);
    array[26] = vmaxf(array[11], array[26]);
    array[28] = vmaxf(array[13], array[28]);
    array[30] = vmaxf(array[15], array[30]);
    array[17] = vminf(array[17], array[32]);
    array[19] = vminf(array[19], array[34]);
    array[21] = vminf(array[21], array[36]);
    array[23] = vminf(array[23], array[38]);
    array[24] = vmaxf(array[17], array[24]);
    array[26] = vmaxf(array[19], array[26]);
    array[21] = vminf(array[21], array[28]);
    array[23] = vminf(array[23], array[30]);
    array[24] = vmaxf(array[21], array[24]);
    array[23] = vminf(array[23], array[26]);
    return vmaxf(array[23], array[24]);
}
#endif

template<typename T>
inline T median(std::array<T, 81> array)
{
    T tmp = std::min(array[0], array[64]);
    array[64] = std::max(array[0], array[64]);
    array[0] = tmp;
    tmp = std::min(array[1], array[65]);
    array[65] = std::max(array[1], array[65]);
    array[1] = tmp;
    tmp = std::min(array[2], array[66]);
    array[66] = std::max(array[2], array[66]);
    array[2] = tmp;
    tmp = std::min(array[3], array[67]);
    array[67] = std::max(array[3], array[67]);
    array[3] = tmp;
    tmp = std::min(array[4], array[68]);
    array[68] = std::max(array[4], array[68]);
    array[4] = tmp;
    tmp = std::min(array[5], array[69]);
    array[69] = std::max(array[5], array[69]);
    array[5] = tmp;
    tmp = std::min(array[6], array[70]);
    array[70] = std::max(array[6], array[70]);
    array[6] = tmp;
    tmp = std::min(array[7], array[71]);
    array[71] = std::max(array[7], array[71]);
    array[7] = tmp;
    tmp = std::min(array[8], array[72]);
    array[72] = std::max(array[8], array[72]);
    array[8] = tmp;
    tmp = std::min(array[9], array[73]);
    array[73] = std::max(array[9], array[73]);
    array[9] = tmp;
    tmp = std::min(array[10], array[74]);
    array[74] = std::max(array[10], array[74]);
    array[10] = tmp;
    tmp = std::min(array[11], array[75]);
    array[75] = std::max(array[11], array[75]);
    array[11] = tmp;
    tmp = std::min(array[12], array[76]);
    array[76] = std::max(array[12], array[76]);
    array[12] = tmp;
    tmp = std::min(array[13], array[77]);
    array[77] = std::max(array[13], array[77]);
    array[13] = tmp;
    tmp = std::min(array[14], array[78]);
    array[78] = std::max(array[14], array[78]);
    array[14] = tmp;
    tmp = std::min(array[15], array[79]);
    array[79] = std::max(array[15], array[79]);
    array[15] = tmp;
    tmp = std::min(array[16], array[80]);
    array[80] = std::max(array[16], array[80]);
    array[16] = tmp;
    tmp = std::min(array[0], array[32]);
    array[32] = std::max(array[0], array[32]);
    array[0] = tmp;
    tmp = std::min(array[1], array[33]);
    array[33] = std::max(array[1], array[33]);
    array[1] = tmp;
    tmp = std::min(array[2], array[34]);
    array[34] = std::max(array[2], array[34]);
    array[2] = tmp;
    tmp = std::min(array[3], array[35]);
    array[35] = std::max(array[3], array[35]);
    array[3] = tmp;
    tmp = std::min(array[4], array[36]);
    array[36] = std::max(array[4], array[36]);
    array[4] = tmp;
    tmp = std::min(array[5], array[37]);
    array[37] = std::max(array[5], array[37]);
    array[5] = tmp;
    tmp = std::min(array[6], array[38]);
    array[38] = std::max(array[6], array[38]);
    array[6] = tmp;
    tmp = std::min(array[7], array[39]);
    array[39] = std::max(array[7], array[39]);
    array[7] = tmp;
    tmp = std::min(array[8], array[40]);
    array[40] = std::max(array[8], array[40]);
    array[8] = tmp;
    tmp = std::min(array[9], array[41]);
    array[41] = std::max(array[9], array[41]);
    array[9] = tmp;
    tmp = std::min(array[10], array[42]);
    array[42] = std::max(array[10], array[42]);
    array[10] = tmp;
    tmp = std::min(array[11], array[43]);
    array[43] = std::max(array[11], array[43]);
    array[11] = tmp;
    tmp = std::min(array[12], array[44]);
    array[44] = std::max(array[12], array[44]);
    array[12] = tmp;
    tmp = std::min(array[13], array[45]);
    array[45] = std::max(array[13], array[45]);
    array[13] = tmp;
    tmp = std::min(array[14], array[46]);
    array[46] = std::max(array[14], array[46]);
    array[14] = tmp;
    tmp = std::min(array[15], array[47]);
    array[47] = std::max(array[15], array[47]);
    array[15] = tmp;
    tmp = std::min(array[16], array[48]);
    array[48] = std::max(array[16], array[48]);
    array[16] = tmp;
    tmp = std::min(array[17], array[49]);
    array[49] = std::max(array[17], array[49]);
    array[17] = tmp;
    tmp = std::min(array[18], array[50]);
    array[50] = std::max(array[18], array[50]);
    array[18] = tmp;
    tmp = std::min(array[19], array[51]);
    array[51] = std::max(array[19], array[51]);
    array[19] = tmp;
    tmp = std::min(array[20], array[52]);
    array[52] = std::max(array[20], array[52]);
    array[20] = tmp;
    tmp = std::min(array[21], array[53]);
    array[53] = std::max(array[21], array[53]);
    array[21] = tmp;
    tmp = std::min(array[22], array[54]);
    array[54] = std::max(array[22], array[54]);
    array[22] = tmp;
    tmp = std::min(array[23], array[55]);
    array[55] = std::max(array[23], array[55]);
    array[23] = tmp;
    tmp = std::min(array[24], array[56]);
    array[56] = std::max(array[24], array[56]);
    array[24] = tmp;
    tmp = std::min(array[25], array[57]);
    array[57] = std::max(array[25], array[57]);
    array[25] = tmp;
    tmp = std::min(array[26], array[58]);
    array[58] = std::max(array[26], array[58]);
    array[26] = tmp;
    tmp = std::min(array[27], array[59]);
    array[59] = std::max(array[27], array[59]);
    array[27] = tmp;
    tmp = std::min(array[28], array[60]);
    array[60] = std::max(array[28], array[60]);
    array[28] = tmp;
    tmp = std::min(array[29], array[61]);
    array[61] = std::max(array[29], array[61]);
    array[29] = tmp;
    tmp = std::min(array[30], array[62]);
    array[62] = std::max(array[30], array[62]);
    array[30] = tmp;
    tmp = std::min(array[31], array[63]);
    array[63] = std::max(array[31], array[63]);
    array[31] = tmp;
    tmp = std::min(array[32], array[64]);
    array[64] = std::max(array[32], array[64]);
    array[32] = tmp;
    tmp = std::min(array[33], array[65]);
    array[65] = std::max(array[33], array[65]);
    array[33] = tmp;
    tmp = std::min(array[34], array[66]);
    array[66] = std::max(array[34], array[66]);
    array[34] = tmp;
    tmp = std::min(array[35], array[67]);
    array[67] = std::max(array[35], array[67]);
    array[35] = tmp;
    tmp = std::min(array[36], array[68]);
    array[68] = std::max(array[36], array[68]);
    array[36] = tmp;
    tmp = std::min(array[37], array[69]);
    array[69] = std::max(array[37], array[69]);
    array[37] = tmp;
    tmp = std::min(array[38], array[70]);
    array[70] = std::max(array[38], array[70]);
    array[38] = tmp;
    tmp = std::min(array[39], array[71]);
    array[71] = std::max(array[39], array[71]);
    array[39] = tmp;
    tmp = std::min(array[40], array[72]);
    array[72] = std::max(array[40], array[72]);
    array[40] = tmp;
    tmp = std::min(array[41], array[73]);
    array[73] = std::max(array[41], array[73]);
    array[41] = tmp;
    tmp = std::min(array[42], array[74]);
    array[74] = std::max(array[42], array[74]);
    array[42] = tmp;
    tmp = std::min(array[43], array[75]);
    array[75] = std::max(array[43], array[75]);
    array[43] = tmp;
    tmp = std::min(array[44], array[76]);
    array[76] = std::max(array[44], array[76]);
    array[44] = tmp;
    tmp = std::min(array[45], array[77]);
    array[77] = std::max(array[45], array[77]);
    array[45] = tmp;
    tmp = std::min(array[46], array[78]);
    array[78] = std::max(array[46], array[78]);
    array[46] = tmp;
    tmp = std::min(array[47], array[79]);
    array[79] = std::max(array[47], array[79]);
    array[47] = tmp;
    tmp = std::min(array[48], array[80]);
    array[80] = std::max(array[48], array[80]);
    array[48] = tmp;
    tmp = std::min(array[0], array[16]);
    array[16] = std::max(array[0], array[16]);
    array[0] = tmp;
    tmp = std::min(array[1], array[17]);
    array[17] = std::max(array[1], array[17]);
    array[1] = tmp;
    tmp = std::min(array[2], array[18]);
    array[18] = std::max(array[2], array[18]);
    array[2] = tmp;
    tmp = std::min(array[3], array[19]);
    array[19] = std::max(array[3], array[19]);
    array[3] = tmp;
    tmp = std::min(array[4], array[20]);
    array[20] = std::max(array[4], array[20]);
    array[4] = tmp;
    tmp = std::min(array[5], array[21]);
    array[21] = std::max(array[5], array[21]);
    array[5] = tmp;
    tmp = std::min(array[6], array[22]);
    array[22] = std::max(array[6], array[22]);
    array[6] = tmp;
    tmp = std::min(array[7], array[23]);
    array[23] = std::max(array[7], array[23]);
    array[7] = tmp;
    tmp = std::min(array[8], array[24]);
    array[24] = std::max(array[8], array[24]);
    array[8] = tmp;
    tmp = std::min(array[9], array[25]);
    array[25] = std::max(array[9], array[25]);
    array[9] = tmp;
    tmp = std::min(array[10], array[26]);
    array[26] = std::max(array[10], array[26]);
    array[10] = tmp;
    tmp = std::min(array[11], array[27]);
    array[27] = std::max(array[11], array[27]);
    array[11] = tmp;
    tmp = std::min(array[12], array[28]);
    array[28] = std::max(array[12], array[28]);
    array[12] = tmp;
    tmp = std::min(array[13], array[29]);
    array[29] = std::max(array[13], array[29]);
    array[13] = tmp;
    tmp = std::min(array[14], array[30]);
    array[30] = std::max(array[14], array[30]);
    array[14] = tmp;
    tmp = std::min(array[15], array[31]);
    array[31] = std::max(array[15], array[31]);
    array[15] = tmp;
    tmp = std::min(array[32], array[48]);
    array[48] = std::max(array[32], array[48]);
    array[32] = tmp;
    tmp = std::min(array[33], array[49]);
    array[49] = std::max(array[33], array[49]);
    array[33] = tmp;
    tmp = std::min(array[34], array[50]);
    array[50] = std::max(array[34], array[50]);
    array[34] = tmp;
    tmp = std::min(array[35], array[51]);
    array[51] = std::max(array[35], array[51]);
    array[35] = tmp;
    tmp = std::min(array[36], array[52]);
    array[52] = std::max(array[36], array[52]);
    array[36] = tmp;
    tmp = std::min(array[37], array[53]);
    array[53] = std::max(array[37], array[53]);
    array[37] = tmp;
    tmp = std::min(array[38], array[54]);
    array[54] = std::max(array[38], array[54]);
    array[38] = tmp;
    tmp = std::min(array[39], array[55]);
    array[55] = std::max(array[39], array[55]);
    array[39] = tmp;
    tmp = std::min(array[40], array[56]);
    array[56] = std::max(array[40], array[56]);
    array[40] = tmp;
    tmp = std::min(array[41], array[57]);
    array[57] = std::max(array[41], array[57]);
    array[41] = tmp;
    tmp = std::min(array[42], array[58]);
    array[58] = std::max(array[42], array[58]);
    array[42] = tmp;
    tmp = std::min(array[43], array[59]);
    array[59] = std::max(array[43], array[59]);
    array[43] = tmp;
    tmp = std::min(array[44], array[60]);
    array[60] = std::max(array[44], array[60]);
    array[44] = tmp;
    tmp = std::min(array[45], array[61]);
    array[61] = std::max(array[45], array[61]);
    array[45] = tmp;
    tmp = std::min(array[46], array[62]);
    array[62] = std::max(array[46], array[62]);
    array[46] = tmp;
    tmp = std::min(array[47], array[63]);
    array[63] = std::max(array[47], array[63]);
    array[47] = tmp;
    tmp = std::min(array[64], array[80]);
    array[80] = std::max(array[64], array[80]);
    array[64] = tmp;
    tmp = std::min(array[16], array[64]);
    array[64] = std::max(array[16], array[64]);
    array[16] = tmp;
    tmp = std::min(array[17], array[65]);
    array[65] = std::max(array[17], array[65]);
    array[17] = tmp;
    tmp = std::min(array[18], array[66]);
    array[66] = std::max(array[18], array[66]);
    array[18] = tmp;
    tmp = std::min(array[19], array[67]);
    array[67] = std::max(array[19], array[67]);
    array[19] = tmp;
    tmp = std::min(array[20], array[68]);
    array[68] = std::max(array[20], array[68]);
    array[20] = tmp;
    tmp = std::min(array[21], array[69]);
    array[69] = std::max(array[21], array[69]);
    array[21] = tmp;
    tmp = std::min(array[22], array[70]);
    array[70] = std::max(array[22], array[70]);
    array[22] = tmp;
    tmp = std::min(array[23], array[71]);
    array[71] = std::max(array[23], array[71]);
    array[23] = tmp;
    tmp = std::min(array[24], array[72]);
    array[72] = std::max(array[24], array[72]);
    array[24] = tmp;
    tmp = std::min(array[25], array[73]);
    array[73] = std::max(array[25], array[73]);
    array[25] = tmp;
    tmp = std::min(array[26], array[74]);
    array[74] = std::max(array[26], array[74]);
    array[26] = tmp;
    tmp = std::min(array[27], array[75]);
    array[75] = std::max(array[27], array[75]);
    array[27] = tmp;
    tmp = std::min(array[28], array[76]);
    array[76] = std::max(array[28], array[76]);
    array[28] = tmp;
    tmp = std::min(array[29], array[77]);
    array[77] = std::max(array[29], array[77]);
    array[29] = tmp;
    tmp = std::min(array[30], array[78]);
    array[78] = std::max(array[30], array[78]);
    array[30] = tmp;
    tmp = std::min(array[31], array[79]);
    array[79] = std::max(array[31], array[79]);
    array[31] = tmp;
    tmp = std::min(array[16], array[32]);
    array[32] = std::max(array[16], array[32]);
    array[16] = tmp;
    tmp = std::min(array[17], array[33]);
    array[33] = std::max(array[17], array[33]);
    array[17] = tmp;
    tmp = std::min(array[18], array[34]);
    array[34] = std::max(array[18], array[34]);
    array[18] = tmp;
    tmp = std::min(array[19], array[35]);
    array[35] = std::max(array[19], array[35]);
    array[19] = tmp;
    tmp = std::min(array[20], array[36]);
    array[36] = std::max(array[20], array[36]);
    array[20] = tmp;
    tmp = std::min(array[21], array[37]);
    array[37] = std::max(array[21], array[37]);
    array[21] = tmp;
    tmp = std::min(array[22], array[38]);
    array[38] = std::max(array[22], array[38]);
    array[22] = tmp;
    tmp = std::min(array[23], array[39]);
    array[39] = std::max(array[23], array[39]);
    array[23] = tmp;
    tmp = std::min(array[24], array[40]);
    array[40] = std::max(array[24], array[40]);
    array[24] = tmp;
    tmp = std::min(array[25], array[41]);
    array[41] = std::max(array[25], array[41]);
    array[25] = tmp;
    tmp = std::min(array[26], array[42]);
    array[42] = std::max(array[26], array[42]);
    array[26] = tmp;
    tmp = std::min(array[27], array[43]);
    array[43] = std::max(array[27], array[43]);
    array[27] = tmp;
    tmp = std::min(array[28], array[44]);
    array[44] = std::max(array[28], array[44]);
    array[28] = tmp;
    tmp = std::min(array[29], array[45]);
    array[45] = std::max(array[29], array[45]);
    array[29] = tmp;
    tmp = std::min(array[30], array[46]);
    array[46] = std::max(array[30], array[46]);
    array[30] = tmp;
    tmp = std::min(array[31], array[47]);
    array[47] = std::max(array[31], array[47]);
    array[31] = tmp;
    tmp = std::min(array[48], array[64]);
    array[64] = std::max(array[48], array[64]);
    array[48] = tmp;
    tmp = std::min(array[49], array[65]);
    array[65] = std::max(array[49], array[65]);
    array[49] = tmp;
    tmp = std::min(array[50], array[66]);
    array[66] = std::max(array[50], array[66]);
    array[50] = tmp;
    tmp = std::min(array[51], array[67]);
    array[67] = std::max(array[51], array[67]);
    array[51] = tmp;
    tmp = std::min(array[52], array[68]);
    array[68] = std::max(array[52], array[68]);
    array[52] = tmp;
    tmp = std::min(array[53], array[69]);
    array[69] = std::max(array[53], array[69]);
    array[53] = tmp;
    tmp = std::min(array[54], array[70]);
    array[70] = std::max(array[54], array[70]);
    array[54] = tmp;
    tmp = std::min(array[55], array[71]);
    array[71] = std::max(array[55], array[71]);
    array[55] = tmp;
    tmp = std::min(array[56], array[72]);
    array[72] = std::max(array[56], array[72]);
    array[56] = tmp;
    tmp = std::min(array[57], array[73]);
    array[73] = std::max(array[57], array[73]);
    array[57] = tmp;
    tmp = std::min(array[58], array[74]);
    array[74] = std::max(array[58], array[74]);
    array[58] = tmp;
    tmp = std::min(array[59], array[75]);
    array[75] = std::max(array[59], array[75]);
    array[59] = tmp;
    tmp = std::min(array[60], array[76]);
    array[76] = std::max(array[60], array[76]);
    array[60] = tmp;
    tmp = std::min(array[61], array[77]);
    array[77] = std::max(array[61], array[77]);
    array[61] = tmp;
    tmp = std::min(array[62], array[78]);
    array[78] = std::max(array[62], array[78]);
    array[62] = tmp;
    tmp = std::min(array[63], array[79]);
    array[79] = std::max(array[63], array[79]);
    array[63] = tmp;
    tmp = std::min(array[0], array[8]);
    array[8] = std::max(array[0], array[8]);
    array[0] = tmp;
    tmp = std::min(array[1], array[9]);
    array[9] = std::max(array[1], array[9]);
    array[1] = tmp;
    tmp = std::min(array[2], array[10]);
    array[10] = std::max(array[2], array[10]);
    array[2] = tmp;
    tmp = std::min(array[3], array[11]);
    array[11] = std::max(array[3], array[11]);
    array[3] = tmp;
    tmp = std::min(array[4], array[12]);
    array[12] = std::max(array[4], array[12]);
    array[4] = tmp;
    tmp = std::min(array[5], array[13]);
    array[13] = std::max(array[5], array[13]);
    array[5] = tmp;
    tmp = std::min(array[6], array[14]);
    array[14] = std::max(array[6], array[14]);
    array[6] = tmp;
    tmp = std::min(array[7], array[15]);
    array[15] = std::max(array[7], array[15]);
    array[7] = tmp;
    tmp = std::min(array[16], array[24]);
    array[24] = std::max(array[16], array[24]);
    array[16] = tmp;
    tmp = std::min(array[17], array[25]);
    array[25] = std::max(array[17], array[25]);
    array[17] = tmp;
    tmp = std::min(array[18], array[26]);
    array[26] = std::max(array[18], array[26]);
    array[18] = tmp;
    tmp = std::min(array[19], array[27]);
    array[27] = std::max(array[19], array[27]);
    array[19] = tmp;
    tmp = std::min(array[20], array[28]);
    array[28] = std::max(array[20], array[28]);
    array[20] = tmp;
    tmp = std::min(array[21], array[29]);
    array[29] = std::max(array[21], array[29]);
    array[21] = tmp;
    tmp = std::min(array[22], array[30]);
    array[30] = std::max(array[22], array[30]);
    array[22] = tmp;
    tmp = std::min(array[23], array[31]);
    array[31] = std::max(array[23], array[31]);
    array[23] = tmp;
    tmp = std::min(array[32], array[40]);
    array[40] = std::max(array[32], array[40]);
    array[32] = tmp;
    tmp = std::min(array[33], array[41]);
    array[41] = std::max(array[33], array[41]);
    array[33] = tmp;
    tmp = std::min(array[34], array[42]);
    array[42] = std::max(array[34], array[42]);
    array[34] = tmp;
    tmp = std::min(array[35], array[43]);
    array[43] = std::max(array[35], array[43]);
    array[35] = tmp;
    tmp = std::min(array[36], array[44]);
    array[44] = std::max(array[36], array[44]);
    array[36] = tmp;
    tmp = std::min(array[37], array[45]);
    array[45] = std::max(array[37], array[45]);
    array[37] = tmp;
    tmp = std::min(array[38], array[46]);
    array[46] = std::max(array[38], array[46]);
    array[38] = tmp;
    tmp = std::min(array[39], array[47]);
    array[47] = std::max(array[39], array[47]);
    array[39] = tmp;
    tmp = std::min(array[48], array[56]);
    array[56] = std::max(array[48], array[56]);
    array[48] = tmp;
    tmp = std::min(array[49], array[57]);
    array[57] = std::max(array[49], array[57]);
    array[49] = tmp;
    tmp = std::min(array[50], array[58]);
    array[58] = std::max(array[50], array[58]);
    array[50] = tmp;
    tmp = std::min(array[51], array[59]);
    array[59] = std::max(array[51], array[59]);
    array[51] = tmp;
    tmp = std::min(array[52], array[60]);
    array[60] = std::max(array[52], array[60]);
    array[52] = tmp;
    tmp = std::min(array[53], array[61]);
    array[61] = std::max(array[53], array[61]);
    array[53] = tmp;
    tmp = std::min(array[54], array[62]);
    array[62] = std::max(array[54], array[62]);
    array[54] = tmp;
    tmp = std::min(array[55], array[63]);
    array[63] = std::max(array[55], array[63]);
    array[55] = tmp;
    tmp = std::min(array[64], array[72]);
    array[72] = std::max(array[64], array[72]);
    array[64] = tmp;
    tmp = std::min(array[65], array[73]);
    array[73] = std::max(array[65], array[73]);
    array[65] = tmp;
    tmp = std::min(array[66], array[74]);
    array[74] = std::max(array[66], array[74]);
    array[66] = tmp;
    tmp = std::min(array[67], array[75]);
    array[75] = std::max(array[67], array[75]);
    array[67] = tmp;
    tmp = std::min(array[68], array[76]);
    array[76] = std::max(array[68], array[76]);
    array[68] = tmp;
    tmp = std::min(array[69], array[77]);
    array[77] = std::max(array[69], array[77]);
    array[69] = tmp;
    tmp = std::min(array[70], array[78]);
    array[78] = std::max(array[70], array[78]);
    array[70] = tmp;
    tmp = std::min(array[71], array[79]);
    array[79] = std::max(array[71], array[79]);
    array[71] = tmp;
    tmp = std::min(array[8], array[64]);
    array[64] = std::max(array[8], array[64]);
    array[8] = tmp;
    tmp = std::min(array[9], array[65]);
    array[65] = std::max(array[9], array[65]);
    array[9] = tmp;
    tmp = std::min(array[10], array[66]);
    array[66] = std::max(array[10], array[66]);
    array[10] = tmp;
    tmp = std::min(array[11], array[67]);
    array[67] = std::max(array[11], array[67]);
    array[11] = tmp;
    tmp = std::min(array[12], array[68]);
    array[68] = std::max(array[12], array[68]);
    array[12] = tmp;
    tmp = std::min(array[13], array[69]);
    array[69] = std::max(array[13], array[69]);
    array[13] = tmp;
    tmp = std::min(array[14], array[70]);
    array[70] = std::max(array[14], array[70]);
    array[14] = tmp;
    tmp = std::min(array[15], array[71]);
    array[71] = std::max(array[15], array[71]);
    array[15] = tmp;
    tmp = std::min(array[24], array[80]);
    array[80] = std::max(array[24], array[80]);
    array[24] = tmp;
    tmp = std::min(array[8], array[32]);
    array[32] = std::max(array[8], array[32]);
    array[8] = tmp;
    tmp = std::min(array[9], array[33]);
    array[33] = std::max(array[9], array[33]);
    array[9] = tmp;
    tmp = std::min(array[10], array[34]);
    array[34] = std::max(array[10], array[34]);
    array[10] = tmp;
    tmp = std::min(array[11], array[35]);
    array[35] = std::max(array[11], array[35]);
    array[11] = tmp;
    tmp = std::min(array[12], array[36]);
    array[36] = std::max(array[12], array[36]);
    array[12] = tmp;
    tmp = std::min(array[13], array[37]);
    array[37] = std::max(array[13], array[37]);
    array[13] = tmp;
    tmp = std::min(array[14], array[38]);
    array[38] = std::max(array[14], array[38]);
    array[14] = tmp;
    tmp = std::min(array[15], array[39]);
    array[39] = std::max(array[15], array[39]);
    array[15] = tmp;
    tmp = std::min(array[24], array[48]);
    array[48] = std::max(array[24], array[48]);
    array[24] = tmp;
    tmp = std::min(array[25], array[49]);
    array[49] = std::max(array[25], array[49]);
    array[25] = tmp;
    tmp = std::min(array[26], array[50]);
    array[50] = std::max(array[26], array[50]);
    array[26] = tmp;
    tmp = std::min(array[27], array[51]);
    array[51] = std::max(array[27], array[51]);
    array[27] = tmp;
    tmp = std::min(array[28], array[52]);
    array[52] = std::max(array[28], array[52]);
    array[28] = tmp;
    tmp = std::min(array[29], array[53]);
    array[53] = std::max(array[29], array[53]);
    array[29] = tmp;
    tmp = std::min(array[30], array[54]);
    array[54] = std::max(array[30], array[54]);
    array[30] = tmp;
    tmp = std::min(array[31], array[55]);
    array[55] = std::max(array[31], array[55]);
    array[31] = tmp;
    tmp = std::min(array[40], array[64]);
    array[64] = std::max(array[40], array[64]);
    array[40] = tmp;
    tmp = std::min(array[41], array[65]);
    array[65] = std::max(array[41], array[65]);
    array[41] = tmp;
    tmp = std::min(array[42], array[66]);
    array[66] = std::max(array[42], array[66]);
    array[42] = tmp;
    tmp = std::min(array[43], array[67]);
    array[67] = std::max(array[43], array[67]);
    array[43] = tmp;
    tmp = std::min(array[44], array[68]);
    array[68] = std::max(array[44], array[68]);
    array[44] = tmp;
    tmp = std::min(array[45], array[69]);
    array[69] = std::max(array[45], array[69]);
    array[45] = tmp;
    tmp = std::min(array[46], array[70]);
    array[70] = std::max(array[46], array[70]);
    array[46] = tmp;
    tmp = std::min(array[47], array[71]);
    array[71] = std::max(array[47], array[71]);
    array[47] = tmp;
    tmp = std::min(array[56], array[80]);
    array[80] = std::max(array[56], array[80]);
    array[56] = tmp;
    tmp = std::min(array[8], array[16]);
    array[16] = std::max(array[8], array[16]);
    array[8] = tmp;
    tmp = std::min(array[9], array[17]);
    array[17] = std::max(array[9], array[17]);
    array[9] = tmp;
    tmp = std::min(array[10], array[18]);
    array[18] = std::max(array[10], array[18]);
    array[10] = tmp;
    tmp = std::min(array[11], array[19]);
    array[19] = std::max(array[11], array[19]);
    array[11] = tmp;
    tmp = std::min(array[12], array[20]);
    array[20] = std::max(array[12], array[20]);
    array[12] = tmp;
    tmp = std::min(array[13], array[21]);
    array[21] = std::max(array[13], array[21]);
    array[13] = tmp;
    tmp = std::min(array[14], array[22]);
    array[22] = std::max(array[14], array[22]);
    array[14] = tmp;
    tmp = std::min(array[15], array[23]);
    array[23] = std::max(array[15], array[23]);
    array[15] = tmp;
    tmp = std::min(array[24], array[32]);
    array[32] = std::max(array[24], array[32]);
    array[24] = tmp;
    tmp = std::min(array[25], array[33]);
    array[33] = std::max(array[25], array[33]);
    array[25] = tmp;
    tmp = std::min(array[26], array[34]);
    array[34] = std::max(array[26], array[34]);
    array[26] = tmp;
    tmp = std::min(array[27], array[35]);
    array[35] = std::max(array[27], array[35]);
    array[27] = tmp;
    tmp = std::min(array[28], array[36]);
    array[36] = std::max(array[28], array[36]);
    array[28] = tmp;
    tmp = std::min(array[29], array[37]);
    array[37] = std::max(array[29], array[37]);
    array[29] = tmp;
    tmp = std::min(array[30], array[38]);
    array[38] = std::max(array[30], array[38]);
    array[30] = tmp;
    tmp = std::min(array[31], array[39]);
    array[39] = std::max(array[31], array[39]);
    array[31] = tmp;
    tmp = std::min(array[40], array[48]);
    array[48] = std::max(array[40], array[48]);
    array[40] = tmp;
    tmp = std::min(array[41], array[49]);
    array[49] = std::max(array[41], array[49]);
    array[41] = tmp;
    tmp = std::min(array[42], array[50]);
    array[50] = std::max(array[42], array[50]);
    array[42] = tmp;
    tmp = std::min(array[43], array[51]);
    array[51] = std::max(array[43], array[51]);
    array[43] = tmp;
    tmp = std::min(array[44], array[52]);
    array[52] = std::max(array[44], array[52]);
    array[44] = tmp;
    tmp = std::min(array[45], array[53]);
    array[53] = std::max(array[45], array[53]);
    array[45] = tmp;
    tmp = std::min(array[46], array[54]);
    array[54] = std::max(array[46], array[54]);
    array[46] = tmp;
    tmp = std::min(array[47], array[55]);
    array[55] = std::max(array[47], array[55]);
    array[47] = tmp;
    tmp = std::min(array[56], array[64]);
    array[64] = std::max(array[56], array[64]);
    array[56] = tmp;
    tmp = std::min(array[57], array[65]);
    array[65] = std::max(array[57], array[65]);
    array[57] = tmp;
    tmp = std::min(array[58], array[66]);
    array[66] = std::max(array[58], array[66]);
    array[58] = tmp;
    tmp = std::min(array[59], array[67]);
    array[67] = std::max(array[59], array[67]);
    array[59] = tmp;
    tmp = std::min(array[60], array[68]);
    array[68] = std::max(array[60], array[68]);
    array[60] = tmp;
    tmp = std::min(array[61], array[69]);
    array[69] = std::max(array[61], array[69]);
    array[61] = tmp;
    tmp = std::min(array[62], array[70]);
    array[70] = std::max(array[62], array[70]);
    array[62] = tmp;
    tmp = std::min(array[63], array[71]);
    array[71] = std::max(array[63], array[71]);
    array[63] = tmp;
    tmp = std::min(array[72], array[80]);
    array[80] = std::max(array[72], array[80]);
    array[72] = tmp;
    tmp = std::min(array[0], array[4]);
    array[4] = std::max(array[0], array[4]);
    array[0] = tmp;
    tmp = std::min(array[1], array[5]);
    array[5] = std::max(array[1], array[5]);
    array[1] = tmp;
    tmp = std::min(array[2], array[6]);
    array[6] = std::max(array[2], array[6]);
    array[2] = tmp;
    tmp = std::min(array[3], array[7]);
    array[7] = std::max(array[3], array[7]);
    array[3] = tmp;
    tmp = std::min(array[8], array[12]);
    array[12] = std::max(array[8], array[12]);
    array[8] = tmp;
    tmp = std::min(array[9], array[13]);
    array[13] = std::max(array[9], array[13]);
    array[9] = tmp;
    tmp = std::min(array[10], array[14]);
    array[14] = std::max(array[10], array[14]);
    array[10] = tmp;
    tmp = std::min(array[11], array[15]);
    array[15] = std::max(array[11], array[15]);
    array[11] = tmp;
    tmp = std::min(array[16], array[20]);
    array[20] = std::max(array[16], array[20]);
    array[16] = tmp;
    tmp = std::min(array[17], array[21]);
    array[21] = std::max(array[17], array[21]);
    array[17] = tmp;
    tmp = std::min(array[18], array[22]);
    array[22] = std::max(array[18], array[22]);
    array[18] = tmp;
    tmp = std::min(array[19], array[23]);
    array[23] = std::max(array[19], array[23]);
    array[19] = tmp;
    tmp = std::min(array[24], array[28]);
    array[28] = std::max(array[24], array[28]);
    array[24] = tmp;
    tmp = std::min(array[25], array[29]);
    array[29] = std::max(array[25], array[29]);
    array[25] = tmp;
    tmp = std::min(array[26], array[30]);
    array[30] = std::max(array[26], array[30]);
    array[26] = tmp;
    tmp = std::min(array[27], array[31]);
    array[31] = std::max(array[27], array[31]);
    array[27] = tmp;
    tmp = std::min(array[32], array[36]);
    array[36] = std::max(array[32], array[36]);
    array[32] = tmp;
    tmp = std::min(array[33], array[37]);
    array[37] = std::max(array[33], array[37]);
    array[33] = tmp;
    tmp = std::min(array[34], array[38]);
    array[38] = std::max(array[34], array[38]);
    array[34] = tmp;
    tmp = std::min(array[35], array[39]);
    array[39] = std::max(array[35], array[39]);
    array[35] = tmp;
    tmp = std::min(array[40], array[44]);
    array[44] = std::max(array[40], array[44]);
    array[40] = tmp;
    tmp = std::min(array[41], array[45]);
    array[45] = std::max(array[41], array[45]);
    array[41] = tmp;
    tmp = std::min(array[42], array[46]);
    array[46] = std::max(array[42], array[46]);
    array[42] = tmp;
    tmp = std::min(array[43], array[47]);
    array[47] = std::max(array[43], array[47]);
    array[43] = tmp;
    tmp = std::min(array[48], array[52]);
    array[52] = std::max(array[48], array[52]);
    array[48] = tmp;
    tmp = std::min(array[49], array[53]);
    array[53] = std::max(array[49], array[53]);
    array[49] = tmp;
    tmp = std::min(array[50], array[54]);
    array[54] = std::max(array[50], array[54]);
    array[50] = tmp;
    tmp = std::min(array[51], array[55]);
    array[55] = std::max(array[51], array[55]);
    array[51] = tmp;
    tmp = std::min(array[56], array[60]);
    array[60] = std::max(array[56], array[60]);
    array[56] = tmp;
    tmp = std::min(array[57], array[61]);
    array[61] = std::max(array[57], array[61]);
    array[57] = tmp;
    tmp = std::min(array[58], array[62]);
    array[62] = std::max(array[58], array[62]);
    array[58] = tmp;
    tmp = std::min(array[59], array[63]);
    array[63] = std::max(array[59], array[63]);
    array[59] = tmp;
    tmp = std::min(array[64], array[68]);
    array[68] = std::max(array[64], array[68]);
    array[64] = tmp;
    tmp = std::min(array[65], array[69]);
    array[69] = std::max(array[65], array[69]);
    array[65] = tmp;
    tmp = std::min(array[66], array[70]);
    array[70] = std::max(array[66], array[70]);
    array[66] = tmp;
    tmp = std::min(array[67], array[71]);
    array[71] = std::max(array[67], array[71]);
    array[67] = tmp;
    tmp = std::min(array[72], array[76]);
    array[76] = std::max(array[72], array[76]);
    array[72] = tmp;
    tmp = std::min(array[73], array[77]);
    array[77] = std::max(array[73], array[77]);
    array[73] = tmp;
    tmp = std::min(array[74], array[78]);
    array[78] = std::max(array[74], array[78]);
    array[74] = tmp;
    tmp = std::min(array[75], array[79]);
    array[79] = std::max(array[75], array[79]);
    array[75] = tmp;
    tmp = std::min(array[4], array[64]);
    array[64] = std::max(array[4], array[64]);
    array[4] = tmp;
    tmp = std::min(array[5], array[65]);
    array[65] = std::max(array[5], array[65]);
    array[5] = tmp;
    tmp = std::min(array[6], array[66]);
    array[66] = std::max(array[6], array[66]);
    array[6] = tmp;
    tmp = std::min(array[7], array[67]);
    array[67] = std::max(array[7], array[67]);
    array[7] = tmp;
    tmp = std::min(array[12], array[72]);
    array[72] = std::max(array[12], array[72]);
    array[12] = tmp;
    tmp = std::min(array[13], array[73]);
    array[73] = std::max(array[13], array[73]);
    array[13] = tmp;
    tmp = std::min(array[14], array[74]);
    array[74] = std::max(array[14], array[74]);
    array[14] = tmp;
    tmp = std::min(array[15], array[75]);
    array[75] = std::max(array[15], array[75]);
    array[15] = tmp;
    tmp = std::min(array[20], array[80]);
    array[80] = std::max(array[20], array[80]);
    array[20] = tmp;
    tmp = std::min(array[4], array[32]);
    array[32] = std::max(array[4], array[32]);
    array[4] = tmp;
    tmp = std::min(array[5], array[33]);
    array[33] = std::max(array[5], array[33]);
    array[5] = tmp;
    tmp = std::min(array[6], array[34]);
    array[34] = std::max(array[6], array[34]);
    array[6] = tmp;
    tmp = std::min(array[7], array[35]);
    array[35] = std::max(array[7], array[35]);
    array[7] = tmp;
    tmp = std::min(array[12], array[40]);
    array[40] = std::max(array[12], array[40]);
    array[12] = tmp;
    tmp = std::min(array[13], array[41]);
    array[41] = std::max(array[13], array[41]);
    array[13] = tmp;
    tmp = std::min(array[14], array[42]);
    array[42] = std::max(array[14], array[42]);
    array[14] = tmp;
    tmp = std::min(array[15], array[43]);
    array[43] = std::max(array[15], array[43]);
    array[15] = tmp;
    tmp = std::min(array[20], array[48]);
    array[48] = std::max(array[20], array[48]);
    array[20] = tmp;
    tmp = std::min(array[21], array[49]);
    array[49] = std::max(array[21], array[49]);
    array[21] = tmp;
    tmp = std::min(array[22], array[50]);
    array[50] = std::max(array[22], array[50]);
    array[22] = tmp;
    tmp = std::min(array[23], array[51]);
    array[51] = std::max(array[23], array[51]);
    array[23] = tmp;
    tmp = std::min(array[28], array[56]);
    array[56] = std::max(array[28], array[56]);
    array[28] = tmp;
    tmp = std::min(array[29], array[57]);
    array[57] = std::max(array[29], array[57]);
    array[29] = tmp;
    tmp = std::min(array[30], array[58]);
    array[58] = std::max(array[30], array[58]);
    array[30] = tmp;
    tmp = std::min(array[31], array[59]);
    array[59] = std::max(array[31], array[59]);
    array[31] = tmp;
    tmp = std::min(array[36], array[64]);
    array[64] = std::max(array[36], array[64]);
    array[36] = tmp;
    tmp = std::min(array[37], array[65]);
    array[65] = std::max(array[37], array[65]);
    array[37] = tmp;
    tmp = std::min(array[38], array[66]);
    array[66] = std::max(array[38], array[66]);
    array[38] = tmp;
    tmp = std::min(array[39], array[67]);
    array[67] = std::max(array[39], array[67]);
    array[39] = tmp;
    tmp = std::min(array[44], array[72]);
    array[72] = std::max(array[44], array[72]);
    array[44] = tmp;
    tmp = std::min(array[45], array[73]);
    array[73] = std::max(array[45], array[73]);
    array[45] = tmp;
    tmp = std::min(array[46], array[74]);
    array[74] = std::max(array[46], array[74]);
    array[46] = tmp;
    tmp = std::min(array[47], array[75]);
    array[75] = std::max(array[47], array[75]);
    array[47] = tmp;
    tmp = std::min(array[52], array[80]);
    array[80] = std::max(array[52], array[80]);
    array[52] = tmp;
    tmp = std::min(array[4], array[16]);
    array[16] = std::max(array[4], array[16]);
    array[4] = tmp;
    tmp = std::min(array[5], array[17]);
    array[17] = std::max(array[5], array[17]);
    array[5] = tmp;
    tmp = std::min(array[6], array[18]);
    array[18] = std::max(array[6], array[18]);
    array[6] = tmp;
    tmp = std::min(array[7], array[19]);
    array[19] = std::max(array[7], array[19]);
    array[7] = tmp;
    tmp = std::min(array[12], array[24]);
    array[24] = std::max(array[12], array[24]);
    array[12] = tmp;
    tmp = std::min(array[13], array[25]);
    array[25] = std::max(array[13], array[25]);
    array[13] = tmp;
    tmp = std::min(array[14], array[26]);
    array[26] = std::max(array[14], array[26]);
    array[14] = tmp;
    tmp = std::min(array[15], array[27]);
    array[27] = std::max(array[15], array[27]);
    array[15] = tmp;
    tmp = std::min(array[20], array[32]);
    array[32] = std::max(array[20], array[32]);
    array[20] = tmp;
    tmp = std::min(array[21], array[33]);
    array[33] = std::max(array[21], array[33]);
    array[21] = tmp;
    tmp = std::min(array[22], array[34]);
    array[34] = std::max(array[22], array[34]);
    array[22] = tmp;
    tmp = std::min(array[23], array[35]);
    array[35] = std::max(array[23], array[35]);
    array[23] = tmp;
    tmp = std::min(array[28], array[40]);
    array[40] = std::max(array[28], array[40]);
    array[28] = tmp;
    tmp = std::min(array[29], array[41]);
    array[41] = std::max(array[29], array[41]);
    array[29] = tmp;
    tmp = std::min(array[30], array[42]);
    array[42] = std::max(array[30], array[42]);
    array[30] = tmp;
    tmp = std::min(array[31], array[43]);
    array[43] = std::max(array[31], array[43]);
    array[31] = tmp;
    tmp = std::min(array[36], array[48]);
    array[48] = std::max(array[36], array[48]);
    array[36] = tmp;
    tmp = std::min(array[37], array[49]);
    array[49] = std::max(array[37], array[49]);
    array[37] = tmp;
    tmp = std::min(array[38], array[50]);
    array[50] = std::max(array[38], array[50]);
    array[38] = tmp;
    tmp = std::min(array[39], array[51]);
    array[51] = std::max(array[39], array[51]);
    array[39] = tmp;
    tmp = std::min(array[44], array[56]);
    array[56] = std::max(array[44], array[56]);
    array[44] = tmp;
    tmp = std::min(array[45], array[57]);
    array[57] = std::max(array[45], array[57]);
    array[45] = tmp;
    tmp = std::min(array[46], array[58]);
    array[58] = std::max(array[46], array[58]);
    array[46] = tmp;
    tmp = std::min(array[47], array[59]);
    array[59] = std::max(array[47], array[59]);
    array[47] = tmp;
    tmp = std::min(array[52], array[64]);
    array[64] = std::max(array[52], array[64]);
    array[52] = tmp;
    tmp = std::min(array[53], array[65]);
    array[65] = std::max(array[53], array[65]);
    array[53] = tmp;
    tmp = std::min(array[54], array[66]);
    array[66] = std::max(array[54], array[66]);
    array[54] = tmp;
    tmp = std::min(array[55], array[67]);
    array[67] = std::max(array[55], array[67]);
    array[55] = tmp;
    tmp = std::min(array[60], array[72]);
    array[72] = std::max(array[60], array[72]);
    array[60] = tmp;
    tmp = std::min(array[61], array[73]);
    array[73] = std::max(array[61], array[73]);
    array[61] = tmp;
    tmp = std::min(array[62], array[74]);
    array[74] = std::max(array[62], array[74]);
    array[62] = tmp;
    tmp = std::min(array[63], array[75]);
    array[75] = std::max(array[63], array[75]);
    array[63] = tmp;
    tmp = std::min(array[68], array[80]);
    array[80] = std::max(array[68], array[80]);
    array[68] = tmp;
    tmp = std::min(array[4], array[8]);
    array[8] = std::max(array[4], array[8]);
    array[4] = tmp;
    tmp = std::min(array[5], array[9]);
    array[9] = std::max(array[5], array[9]);
    array[5] = tmp;
    tmp = std::min(array[6], array[10]);
    array[10] = std::max(array[6], array[10]);
    array[6] = tmp;
    tmp = std::min(array[7], array[11]);
    array[11] = std::max(array[7], array[11]);
    array[7] = tmp;
    tmp = std::min(array[12], array[16]);
    array[16] = std::max(array[12], array[16]);
    array[12] = tmp;
    tmp = std::min(array[13], array[17]);
    array[17] = std::max(array[13], array[17]);
    array[13] = tmp;
    tmp = std::min(array[14], array[18]);
    array[18] = std::max(array[14], array[18]);
    array[14] = tmp;
    tmp = std::min(array[15], array[19]);
    array[19] = std::max(array[15], array[19]);
    array[15] = tmp;
    tmp = std::min(array[20], array[24]);
    array[24] = std::max(array[20], array[24]);
    array[20] = tmp;
    tmp = std::min(array[21], array[25]);
    array[25] = std::max(array[21], array[25]);
    array[21] = tmp;
    tmp = std::min(array[22], array[26]);
    array[26] = std::max(array[22], array[26]);
    array[22] = tmp;
    tmp = std::min(array[23], array[27]);
    array[27] = std::max(array[23], array[27]);
    array[23] = tmp;
    tmp = std::min(array[28], array[32]);
    array[32] = std::max(array[28], array[32]);
    array[28] = tmp;
    tmp = std::min(array[29], array[33]);
    array[33] = std::max(array[29], array[33]);
    array[29] = tmp;
    tmp = std::min(array[30], array[34]);
    array[34] = std::max(array[30], array[34]);
    array[30] = tmp;
    tmp = std::min(array[31], array[35]);
    array[35] = std::max(array[31], array[35]);
    array[31] = tmp;
    tmp = std::min(array[36], array[40]);
    array[40] = std::max(array[36], array[40]);
    array[36] = tmp;
    tmp = std::min(array[37], array[41]);
    array[41] = std::max(array[37], array[41]);
    array[37] = tmp;
    tmp = std::min(array[38], array[42]);
    array[42] = std::max(array[38], array[42]);
    array[38] = tmp;
    tmp = std::min(array[39], array[43]);
    array[43] = std::max(array[39], array[43]);
    array[39] = tmp;
    tmp = std::min(array[44], array[48]);
    array[48] = std::max(array[44], array[48]);
    array[44] = tmp;
    tmp = std::min(array[45], array[49]);
    array[49] = std::max(array[45], array[49]);
    array[45] = tmp;
    tmp = std::min(array[46], array[50]);
    array[50] = std::max(array[46], array[50]);
    array[46] = tmp;
    tmp = std::min(array[47], array[51]);
    array[51] = std::max(array[47], array[51]);
    array[47] = tmp;
    tmp = std::min(array[52], array[56]);
    array[56] = std::max(array[52], array[56]);
    array[52] = tmp;
    tmp = std::min(array[53], array[57]);
    array[57] = std::max(array[53], array[57]);
    array[53] = tmp;
    tmp = std::min(array[54], array[58]);
    array[58] = std::max(array[54], array[58]);
    array[54] = tmp;
    tmp = std::min(array[55], array[59]);
    array[59] = std::max(array[55], array[59]);
    array[55] = tmp;
    tmp = std::min(array[60], array[64]);
    array[64] = std::max(array[60], array[64]);
    array[60] = tmp;
    tmp = std::min(array[61], array[65]);
    array[65] = std::max(array[61], array[65]);
    array[61] = tmp;
    tmp = std::min(array[62], array[66]);
    array[66] = std::max(array[62], array[66]);
    array[62] = tmp;
    tmp = std::min(array[63], array[67]);
    array[67] = std::max(array[63], array[67]);
    array[63] = tmp;
    tmp = std::min(array[68], array[72]);
    array[72] = std::max(array[68], array[72]);
    array[68] = tmp;
    tmp = std::min(array[69], array[73]);
    array[73] = std::max(array[69], array[73]);
    array[69] = tmp;
    tmp = std::min(array[70], array[74]);
    array[74] = std::max(array[70], array[74]);
    array[70] = tmp;
    tmp = std::min(array[71], array[75]);
    array[75] = std::max(array[71], array[75]);
    array[71] = tmp;
    tmp = std::min(array[76], array[80]);
    array[80] = std::max(array[76], array[80]);
    array[76] = tmp;
    tmp = std::min(array[0], array[2]);
    array[2] = std::max(array[0], array[2]);
    array[0] = tmp;
    tmp = std::min(array[1], array[3]);
    array[3] = std::max(array[1], array[3]);
    array[1] = tmp;
    tmp = std::min(array[4], array[6]);
    array[6] = std::max(array[4], array[6]);
    array[4] = tmp;
    tmp = std::min(array[5], array[7]);
    array[7] = std::max(array[5], array[7]);
    array[5] = tmp;
    tmp = std::min(array[8], array[10]);
    array[10] = std::max(array[8], array[10]);
    array[8] = tmp;
    tmp = std::min(array[9], array[11]);
    array[11] = std::max(array[9], array[11]);
    array[9] = tmp;
    tmp = std::min(array[12], array[14]);
    array[14] = std::max(array[12], array[14]);
    array[12] = tmp;
    tmp = std::min(array[13], array[15]);
    array[15] = std::max(array[13], array[15]);
    array[13] = tmp;
    tmp = std::min(array[16], array[18]);
    array[18] = std::max(array[16], array[18]);
    array[16] = tmp;
    tmp = std::min(array[17], array[19]);
    array[19] = std::max(array[17], array[19]);
    array[17] = tmp;
    tmp = std::min(array[20], array[22]);
    array[22] = std::max(array[20], array[22]);
    array[20] = tmp;
    tmp = std::min(array[21], array[23]);
    array[23] = std::max(array[21], array[23]);
    array[21] = tmp;
    tmp = std::min(array[24], array[26]);
    array[26] = std::max(array[24], array[26]);
    array[24] = tmp;
    tmp = std::min(array[25], array[27]);
    array[27] = std::max(array[25], array[27]);
    array[25] = tmp;
    tmp = std::min(array[28], array[30]);
    array[30] = std::max(array[28], array[30]);
    array[28] = tmp;
    tmp = std::min(array[29], array[31]);
    array[31] = std::max(array[29], array[31]);
    array[29] = tmp;
    tmp = std::min(array[32], array[34]);
    array[34] = std::max(array[32], array[34]);
    array[32] = tmp;
    tmp = std::min(array[33], array[35]);
    array[35] = std::max(array[33], array[35]);
    array[33] = tmp;
    tmp = std::min(array[36], array[38]);
    array[38] = std::max(array[36], array[38]);
    array[36] = tmp;
    tmp = std::min(array[37], array[39]);
    array[39] = std::max(array[37], array[39]);
    array[37] = tmp;
    tmp = std::min(array[40], array[42]);
    array[42] = std::max(array[40], array[42]);
    array[40] = tmp;
    tmp = std::min(array[41], array[43]);
    array[43] = std::max(array[41], array[43]);
    array[41] = tmp;
    tmp = std::min(array[44], array[46]);
    array[46] = std::max(array[44], array[46]);
    array[44] = tmp;
    tmp = std::min(array[45], array[47]);
    array[47] = std::max(array[45], array[47]);
    array[45] = tmp;
    tmp = std::min(array[48], array[50]);
    array[50] = std::max(array[48], array[50]);
    array[48] = tmp;
    tmp = std::min(array[49], array[51]);
    array[51] = std::max(array[49], array[51]);
    array[49] = tmp;
    tmp = std::min(array[52], array[54]);
    array[54] = std::max(array[52], array[54]);
    array[52] = tmp;
    tmp = std::min(array[53], array[55]);
    array[55] = std::max(array[53], array[55]);
    array[53] = tmp;
    tmp = std::min(array[56], array[58]);
    array[58] = std::max(array[56], array[58]);
    array[56] = tmp;
    tmp = std::min(array[57], array[59]);
    array[59] = std::max(array[57], array[59]);
    array[57] = tmp;
    tmp = std::min(array[60], array[62]);
    array[62] = std::max(array[60], array[62]);
    array[60] = tmp;
    tmp = std::min(array[61], array[63]);
    array[63] = std::max(array[61], array[63]);
    array[61] = tmp;
    tmp = std::min(array[64], array[66]);
    array[66] = std::max(array[64], array[66]);
    array[64] = tmp;
    tmp = std::min(array[65], array[67]);
    array[67] = std::max(array[65], array[67]);
    array[65] = tmp;
    tmp = std::min(array[68], array[70]);
    array[70] = std::max(array[68], array[70]);
    array[68] = tmp;
    tmp = std::min(array[69], array[71]);
    array[71] = std::max(array[69], array[71]);
    array[69] = tmp;
    tmp = std::min(array[72], array[74]);
    array[74] = std::max(array[72], array[74]);
    array[72] = tmp;
    tmp = std::min(array[73], array[75]);
    array[75] = std::max(array[73], array[75]);
    array[73] = tmp;
    tmp = std::min(array[76], array[78]);
    array[78] = std::max(array[76], array[78]);
    array[76] = tmp;
    tmp = std::min(array[77], array[79]);
    array[79] = std::max(array[77], array[79]);
    array[77] = tmp;
    tmp = std::min(array[2], array[64]);
    array[64] = std::max(array[2], array[64]);
    array[2] = tmp;
    tmp = std::min(array[3], array[65]);
    array[65] = std::max(array[3], array[65]);
    array[3] = tmp;
    tmp = std::min(array[6], array[68]);
    array[68] = std::max(array[6], array[68]);
    array[6] = tmp;
    tmp = std::min(array[7], array[69]);
    array[69] = std::max(array[7], array[69]);
    array[7] = tmp;
    tmp = std::min(array[10], array[72]);
    array[72] = std::max(array[10], array[72]);
    array[10] = tmp;
    tmp = std::min(array[11], array[73]);
    array[73] = std::max(array[11], array[73]);
    array[11] = tmp;
    tmp = std::min(array[14], array[76]);
    array[76] = std::max(array[14], array[76]);
    array[14] = tmp;
    tmp = std::min(array[15], array[77]);
    array[77] = std::max(array[15], array[77]);
    array[15] = tmp;
    tmp = std::min(array[18], array[80]);
    array[80] = std::max(array[18], array[80]);
    array[18] = tmp;
    tmp = std::min(array[2], array[32]);
    array[32] = std::max(array[2], array[32]);
    array[2] = tmp;
    tmp = std::min(array[3], array[33]);
    array[33] = std::max(array[3], array[33]);
    array[3] = tmp;
    tmp = std::min(array[6], array[36]);
    array[36] = std::max(array[6], array[36]);
    array[6] = tmp;
    tmp = std::min(array[7], array[37]);
    array[37] = std::max(array[7], array[37]);
    array[7] = tmp;
    tmp = std::min(array[10], array[40]);
    array[40] = std::max(array[10], array[40]);
    array[10] = tmp;
    tmp = std::min(array[11], array[41]);
    array[41] = std::max(array[11], array[41]);
    array[11] = tmp;
    tmp = std::min(array[14], array[44]);
    array[44] = std::max(array[14], array[44]);
    array[14] = tmp;
    tmp = std::min(array[15], array[45]);
    array[45] = std::max(array[15], array[45]);
    array[15] = tmp;
    tmp = std::min(array[18], array[48]);
    array[48] = std::max(array[18], array[48]);
    array[18] = tmp;
    tmp = std::min(array[19], array[49]);
    array[49] = std::max(array[19], array[49]);
    array[19] = tmp;
    tmp = std::min(array[22], array[52]);
    array[52] = std::max(array[22], array[52]);
    array[22] = tmp;
    tmp = std::min(array[23], array[53]);
    array[53] = std::max(array[23], array[53]);
    array[23] = tmp;
    tmp = std::min(array[26], array[56]);
    array[56] = std::max(array[26], array[56]);
    array[26] = tmp;
    tmp = std::min(array[27], array[57]);
    array[57] = std::max(array[27], array[57]);
    array[27] = tmp;
    tmp = std::min(array[30], array[60]);
    array[60] = std::max(array[30], array[60]);
    array[30] = tmp;
    tmp = std::min(array[31], array[61]);
    array[61] = std::max(array[31], array[61]);
    array[31] = tmp;
    tmp = std::min(array[34], array[64]);
    array[64] = std::max(array[34], array[64]);
    array[34] = tmp;
    tmp = std::min(array[35], array[65]);
    array[65] = std::max(array[35], array[65]);
    array[35] = tmp;
    tmp = std::min(array[38], array[68]);
    array[68] = std::max(array[38], array[68]);
    array[38] = tmp;
    tmp = std::min(array[39], array[69]);
    array[69] = std::max(array[39], array[69]);
    array[39] = tmp;
    tmp = std::min(array[42], array[72]);
    array[72] = std::max(array[42], array[72]);
    array[42] = tmp;
    tmp = std::min(array[43], array[73]);
    array[73] = std::max(array[43], array[73]);
    array[43] = tmp;
    tmp = std::min(array[46], array[76]);
    array[76] = std::max(array[46], array[76]);
    array[46] = tmp;
    tmp = std::min(array[47], array[77]);
    array[77] = std::max(array[47], array[77]);
    array[47] = tmp;
    tmp = std::min(array[50], array[80]);
    array[80] = std::max(array[50], array[80]);
    array[50] = tmp;
    tmp = std::min(array[2], array[16]);
    array[16] = std::max(array[2], array[16]);
    array[2] = tmp;
    tmp = std::min(array[3], array[17]);
    array[17] = std::max(array[3], array[17]);
    array[3] = tmp;
    tmp = std::min(array[6], array[20]);
    array[20] = std::max(array[6], array[20]);
    array[6] = tmp;
    tmp = std::min(array[7], array[21]);
    array[21] = std::max(array[7], array[21]);
    array[7] = tmp;
    tmp = std::min(array[10], array[24]);
    array[24] = std::max(array[10], array[24]);
    array[10] = tmp;
    tmp = std::min(array[11], array[25]);
    array[25] = std::max(array[11], array[25]);
    array[11] = tmp;
    tmp = std::min(array[14], array[28]);
    array[28] = std::max(array[14], array[28]);
    array[14] = tmp;
    tmp = std::min(array[15], array[29]);
    array[29] = std::max(array[15], array[29]);
    array[15] = tmp;
    tmp = std::min(array[18], array[32]);
    array[32] = std::max(array[18], array[32]);
    array[18] = tmp;
    tmp = std::min(array[19], array[33]);
    array[33] = std::max(array[19], array[33]);
    array[19] = tmp;
    tmp = std::min(array[22], array[36]);
    array[36] = std::max(array[22], array[36]);
    array[22] = tmp;
    tmp = std::min(array[23], array[37]);
    array[37] = std::max(array[23], array[37]);
    array[23] = tmp;
    tmp = std::min(array[26], array[40]);
    array[40] = std::max(array[26], array[40]);
    array[26] = tmp;
    tmp = std::min(array[27], array[41]);
    array[41] = std::max(array[27], array[41]);
    array[27] = tmp;
    tmp = std::min(array[30], array[44]);
    array[44] = std::max(array[30], array[44]);
    array[30] = tmp;
    tmp = std::min(array[31], array[45]);
    array[45] = std::max(array[31], array[45]);
    array[31] = tmp;
    tmp = std::min(array[34], array[48]);
    array[48] = std::max(array[34], array[48]);
    array[34] = tmp;
    tmp = std::min(array[35], array[49]);
    array[49] = std::max(array[35], array[49]);
    array[35] = tmp;
    tmp = std::min(array[38], array[52]);
    array[52] = std::max(array[38], array[52]);
    array[38] = tmp;
    tmp = std::min(array[39], array[53]);
    array[53] = std::max(array[39], array[53]);
    array[39] = tmp;
    tmp = std::min(array[42], array[56]);
    array[56] = std::max(array[42], array[56]);
    array[42] = tmp;
    tmp = std::min(array[43], array[57]);
    array[57] = std::max(array[43], array[57]);
    array[43] = tmp;
    tmp = std::min(array[46], array[60]);
    array[60] = std::max(array[46], array[60]);
    array[46] = tmp;
    tmp = std::min(array[47], array[61]);
    array[61] = std::max(array[47], array[61]);
    array[47] = tmp;
    tmp = std::min(array[50], array[64]);
    array[64] = std::max(array[50], array[64]);
    array[50] = tmp;
    tmp = std::min(array[51], array[65]);
    array[65] = std::max(array[51], array[65]);
    array[51] = tmp;
    tmp = std::min(array[54], array[68]);
    array[68] = std::max(array[54], array[68]);
    array[54] = tmp;
    tmp = std::min(array[55], array[69]);
    array[69] = std::max(array[55], array[69]);
    array[55] = tmp;
    tmp = std::min(array[58], array[72]);
    array[72] = std::max(array[58], array[72]);
    array[58] = tmp;
    tmp = std::min(array[59], array[73]);
    array[73] = std::max(array[59], array[73]);
    array[59] = tmp;
    tmp = std::min(array[62], array[76]);
    array[76] = std::max(array[62], array[76]);
    array[62] = tmp;
    tmp = std::min(array[63], array[77]);
    array[77] = std::max(array[63], array[77]);
    array[63] = tmp;
    tmp = std::min(array[66], array[80]);
    array[80] = std::max(array[66], array[80]);
    array[66] = tmp;
    tmp = std::min(array[2], array[8]);
    array[8] = std::max(array[2], array[8]);
    array[2] = tmp;
    tmp = std::min(array[3], array[9]);
    array[9] = std::max(array[3], array[9]);
    array[3] = tmp;
    tmp = std::min(array[6], array[12]);
    array[12] = std::max(array[6], array[12]);
    array[6] = tmp;
    tmp = std::min(array[7], array[13]);
    array[13] = std::max(array[7], array[13]);
    array[7] = tmp;
    tmp = std::min(array[10], array[16]);
    array[16] = std::max(array[10], array[16]);
    array[10] = tmp;
    tmp = std::min(array[11], array[17]);
    array[17] = std::max(array[11], array[17]);
    array[11] = tmp;
    tmp = std::min(array[14], array[20]);
    array[20] = std::max(array[14], array[20]);
    array[14] = tmp;
    tmp = std::min(array[15], array[21]);
    array[21] = std::max(array[15], array[21]);
    array[15] = tmp;
    tmp = std::min(array[18], array[24]);
    array[24] = std::max(array[18], array[24]);
    array[18] = tmp;
    tmp = std::min(array[19], array[25]);
    array[25] = std::max(array[19], array[25]);
    array[19] = tmp;
    tmp = std::min(array[22], array[28]);
    array[28] = std::max(array[22], array[28]);
    array[22] = tmp;
    tmp = std::min(array[23], array[29]);
    array[29] = std::max(array[23], array[29]);
    array[23] = tmp;
    tmp = std::min(array[26], array[32]);
    array[32] = std::max(array[26], array[32]);
    array[26] = tmp;
    tmp = std::min(array[27], array[33]);
    array[33] = std::max(array[27], array[33]);
    array[27] = tmp;
    tmp = std::min(array[30], array[36]);
    array[36] = std::max(array[30], array[36]);
    array[30] = tmp;
    tmp = std::min(array[31], array[37]);
    array[37] = std::max(array[31], array[37]);
    array[31] = tmp;
    tmp = std::min(array[34], array[40]);
    array[40] = std::max(array[34], array[40]);
    array[34] = tmp;
    tmp = std::min(array[35], array[41]);
    array[41] = std::max(array[35], array[41]);
    array[35] = tmp;
    tmp = std::min(array[38], array[44]);
    array[44] = std::max(array[38], array[44]);
    array[38] = tmp;
    tmp = std::min(array[39], array[45]);
    array[45] = std::max(array[39], array[45]);
    array[39] = tmp;
    tmp = std::min(array[42], array[48]);
    array[48] = std::max(array[42], array[48]);
    array[42] = tmp;
    tmp = std::min(array[43], array[49]);
    array[49] = std::max(array[43], array[49]);
    array[43] = tmp;
    tmp = std::min(array[46], array[52]);
    array[52] = std::max(array[46], array[52]);
    array[46] = tmp;
    tmp = std::min(array[47], array[53]);
    array[53] = std::max(array[47], array[53]);
    array[47] = tmp;
    tmp = std::min(array[50], array[56]);
    array[56] = std::max(array[50], array[56]);
    array[50] = tmp;
    tmp = std::min(array[51], array[57]);
    array[57] = std::max(array[51], array[57]);
    array[51] = tmp;
    tmp = std::min(array[54], array[60]);
    array[60] = std::max(array[54], array[60]);
    array[54] = tmp;
    tmp = std::min(array[55], array[61]);
    array[61] = std::max(array[55], array[61]);
    array[55] = tmp;
    tmp = std::min(array[58], array[64]);
    array[64] = std::max(array[58], array[64]);
    array[58] = tmp;
    tmp = std::min(array[59], array[65]);
    array[65] = std::max(array[59], array[65]);
    array[59] = tmp;
    tmp = std::min(array[62], array[68]);
    array[68] = std::max(array[62], array[68]);
    array[62] = tmp;
    tmp = std::min(array[63], array[69]);
    array[69] = std::max(array[63], array[69]);
    array[63] = tmp;
    tmp = std::min(array[66], array[72]);
    array[72] = std::max(array[66], array[72]);
    array[66] = tmp;
    tmp = std::min(array[67], array[73]);
    array[73] = std::max(array[67], array[73]);
    array[67] = tmp;
    tmp = std::min(array[70], array[76]);
    array[76] = std::max(array[70], array[76]);
    array[70] = tmp;
    tmp = std::min(array[71], array[77]);
    array[77] = std::max(array[71], array[77]);
    array[71] = tmp;
    tmp = std::min(array[74], array[80]);
    array[80] = std::max(array[74], array[80]);
    array[74] = tmp;
    tmp = std::min(array[2], array[4]);
    array[4] = std::max(array[2], array[4]);
    array[2] = tmp;
    tmp = std::min(array[3], array[5]);
    array[5] = std::max(array[3], array[5]);
    array[3] = tmp;
    tmp = std::min(array[6], array[8]);
    array[8] = std::max(array[6], array[8]);
    array[6] = tmp;
    tmp = std::min(array[7], array[9]);
    array[9] = std::max(array[7], array[9]);
    array[7] = tmp;
    tmp = std::min(array[10], array[12]);
    array[12] = std::max(array[10], array[12]);
    array[10] = tmp;
    tmp = std::min(array[11], array[13]);
    array[13] = std::max(array[11], array[13]);
    array[11] = tmp;
    tmp = std::min(array[14], array[16]);
    array[16] = std::max(array[14], array[16]);
    array[14] = tmp;
    tmp = std::min(array[15], array[17]);
    array[17] = std::max(array[15], array[17]);
    array[15] = tmp;
    tmp = std::min(array[18], array[20]);
    array[20] = std::max(array[18], array[20]);
    array[18] = tmp;
    tmp = std::min(array[19], array[21]);
    array[21] = std::max(array[19], array[21]);
    array[19] = tmp;
    tmp = std::min(array[22], array[24]);
    array[24] = std::max(array[22], array[24]);
    array[22] = tmp;
    tmp = std::min(array[23], array[25]);
    array[25] = std::max(array[23], array[25]);
    array[23] = tmp;
    tmp = std::min(array[26], array[28]);
    array[28] = std::max(array[26], array[28]);
    array[26] = tmp;
    tmp = std::min(array[27], array[29]);
    array[29] = std::max(array[27], array[29]);
    array[27] = tmp;
    tmp = std::min(array[30], array[32]);
    array[32] = std::max(array[30], array[32]);
    array[30] = tmp;
    tmp = std::min(array[31], array[33]);
    array[33] = std::max(array[31], array[33]);
    array[31] = tmp;
    tmp = std::min(array[34], array[36]);
    array[36] = std::max(array[34], array[36]);
    array[34] = tmp;
    tmp = std::min(array[35], array[37]);
    array[37] = std::max(array[35], array[37]);
    array[35] = tmp;
    tmp = std::min(array[38], array[40]);
    array[40] = std::max(array[38], array[40]);
    array[38] = tmp;
    tmp = std::min(array[39], array[41]);
    array[41] = std::max(array[39], array[41]);
    array[39] = tmp;
    tmp = std::min(array[42], array[44]);
    array[44] = std::max(array[42], array[44]);
    array[42] = tmp;
    tmp = std::min(array[43], array[45]);
    array[45] = std::max(array[43], array[45]);
    array[43] = tmp;
    tmp = std::min(array[46], array[48]);
    array[48] = std::max(array[46], array[48]);
    array[46] = tmp;
    tmp = std::min(array[47], array[49]);
    array[49] = std::max(array[47], array[49]);
    array[47] = tmp;
    tmp = std::min(array[50], array[52]);
    array[52] = std::max(array[50], array[52]);
    array[50] = tmp;
    tmp = std::min(array[51], array[53]);
    array[53] = std::max(array[51], array[53]);
    array[51] = tmp;
    tmp = std::min(array[54], array[56]);
    array[56] = std::max(array[54], array[56]);
    array[54] = tmp;
    tmp = std::min(array[55], array[57]);
    array[57] = std::max(array[55], array[57]);
    array[55] = tmp;
    tmp = std::min(array[58], array[60]);
    array[60] = std::max(array[58], array[60]);
    array[58] = tmp;
    tmp = std::min(array[59], array[61]);
    array[61] = std::max(array[59], array[61]);
    array[59] = tmp;
    tmp = std::min(array[62], array[64]);
    array[64] = std::max(array[62], array[64]);
    array[62] = tmp;
    tmp = std::min(array[63], array[65]);
    array[65] = std::max(array[63], array[65]);
    array[63] = tmp;
    tmp = std::min(array[66], array[68]);
    array[68] = std::max(array[66], array[68]);
    array[66] = tmp;
    tmp = std::min(array[67], array[69]);
    array[69] = std::max(array[67], array[69]);
    array[67] = tmp;
    tmp = std::min(array[70], array[72]);
    array[72] = std::max(array[70], array[72]);
    array[70] = tmp;
    tmp = std::min(array[71], array[73]);
    array[73] = std::max(array[71], array[73]);
    array[71] = tmp;
    tmp = std::min(array[74], array[76]);
    array[76] = std::max(array[74], array[76]);
    array[74] = tmp;
    tmp = std::min(array[75], array[77]);
    array[77] = std::max(array[75], array[77]);
    array[75] = tmp;
    tmp = std::min(array[78], array[80]);
    array[80] = std::max(array[78], array[80]);
    array[78] = tmp;
    array[1] = std::max(array[0], array[1]);
    array[3] = std::max(array[2], array[3]);
    array[5] = std::max(array[4], array[5]);
    array[7] = std::max(array[6], array[7]);
    array[9] = std::max(array[8], array[9]);
    array[11] = std::max(array[10], array[11]);
    array[13] = std::max(array[12], array[13]);
    array[15] = std::max(array[14], array[15]);
    array[17] = std::max(array[16], array[17]);
    array[19] = std::max(array[18], array[19]);
    array[21] = std::max(array[20], array[21]);
    array[23] = std::max(array[22], array[23]);
    array[25] = std::max(array[24], array[25]);
    array[27] = std::max(array[26], array[27]);
    array[29] = std::max(array[28], array[29]);
    array[31] = std::max(array[30], array[31]);
    array[33] = std::max(array[32], array[33]);
    array[35] = std::max(array[34], array[35]);
    array[37] = std::max(array[36], array[37]);
    array[39] = std::max(array[38], array[39]);
    array[40] = std::min(array[40], array[41]);
    array[42] = std::min(array[42], array[43]);
    array[44] = std::min(array[44], array[45]);
    array[46] = std::min(array[46], array[47]);
    array[48] = std::min(array[48], array[49]);
    array[50] = std::min(array[50], array[51]);
    array[52] = std::min(array[52], array[53]);
    array[54] = std::min(array[54], array[55]);
    array[56] = std::min(array[56], array[57]);
    array[58] = std::min(array[58], array[59]);
    array[60] = std::min(array[60], array[61]);
    array[62] = std::min(array[62], array[63]);
    array[64] = std::min(array[64], array[65]);
    array[66] = std::min(array[66], array[67]);
    array[68] = std::min(array[68], array[69]);
    array[70] = std::min(array[70], array[71]);
    array[72] = std::min(array[72], array[73]);
    array[74] = std::min(array[74], array[75]);
    array[76] = std::min(array[76], array[77]);
    array[78] = std::min(array[78], array[79]);
    array[64] = std::max(array[1], array[64]);
    array[66] = std::max(array[3], array[66]);
    array[68] = std::max(array[5], array[68]);
    array[70] = std::max(array[7], array[70]);
    array[9] = std::min(array[9], array[72]);
    array[11] = std::min(array[11], array[74]);
    array[13] = std::min(array[13], array[76]);
    array[15] = std::min(array[15], array[78]);
    array[17] = std::min(array[17], array[80]);
    array[40] = std::max(array[9], array[40]);
    array[42] = std::max(array[11], array[42]);
    array[44] = std::max(array[13], array[44]);
    array[46] = std::max(array[15], array[46]);
    array[48] = std::max(array[17], array[48]);
    array[50] = std::max(array[19], array[50]);
    array[52] = std::max(array[21], array[52]);
    array[54] = std::max(array[23], array[54]);
    array[25] = std::min(array[25], array[56]);
    array[27] = std::min(array[27], array[58]);
    array[29] = std::min(array[29], array[60]);
    array[31] = std::min(array[31], array[62]);
    array[33] = std::min(array[33], array[64]);
    array[35] = std::min(array[35], array[66]);
    array[37] = std::min(array[37], array[68]);
    array[39] = std::min(array[39], array[70]);
    array[40] = std::max(array[25], array[40]);
    array[42] = std::max(array[27], array[42]);
    array[44] = std::max(array[29], array[44]);
    array[46] = std::max(array[31], array[46]);
    array[33] = std::min(array[33], array[48]);
    array[35] = std::min(array[35], array[50]);
    array[37] = std::min(array[37], array[52]);
    array[39] = std::min(array[39], array[54]);
    array[40] = std::max(array[33], array[40]);
    array[42] = std::max(array[35], array[42]);
    array[37] = std::min(array[37], array[44]);
    array[39] = std::min(array[39], array[46]);
    array[40] = std::max(array[37], array[40]);
    array[39] = std::min(array[39], array[42]);
    return std::max(array[39], array[40]);
}

#ifdef __SSE2__
template<>
inline vfloat median(std::array<vfloat, 81> array)
{
    vfloat tmp = vminf(array[0], array[64]);
    array[64] = vmaxf(array[0], array[64]);
    array[0] = tmp;
    tmp = vminf(array[1], array[65]);
    array[65] = vmaxf(array[1], array[65]);
    array[1] = tmp;
    tmp = vminf(array[2], array[66]);
    array[66] = vmaxf(array[2], array[66]);
    array[2] = tmp;
    tmp = vminf(array[3], array[67]);
    array[67] = vmaxf(array[3], array[67]);
    array[3] = tmp;
    tmp = vminf(array[4], array[68]);
    array[68] = vmaxf(array[4], array[68]);
    array[4] = tmp;
    tmp = vminf(array[5], array[69]);
    array[69] = vmaxf(array[5], array[69]);
    array[5] = tmp;
    tmp = vminf(array[6], array[70]);
    array[70] = vmaxf(array[6], array[70]);
    array[6] = tmp;
    tmp = vminf(array[7], array[71]);
    array[71] = vmaxf(array[7], array[71]);
    array[7] = tmp;
    tmp = vminf(array[8], array[72]);
    array[72] = vmaxf(array[8], array[72]);
    array[8] = tmp;
    tmp = vminf(array[9], array[73]);
    array[73] = vmaxf(array[9], array[73]);
    array[9] = tmp;
    tmp = vminf(array[10], array[74]);
    array[74] = vmaxf(array[10], array[74]);
    array[10] = tmp;
    tmp = vminf(array[11], array[75]);
    array[75] = vmaxf(array[11], array[75]);
    array[11] = tmp;
    tmp = vminf(array[12], array[76]);
    array[76] = vmaxf(array[12], array[76]);
    array[12] = tmp;
    tmp = vminf(array[13], array[77]);
    array[77] = vmaxf(array[13], array[77]);
    array[13] = tmp;
    tmp = vminf(array[14], array[78]);
    array[78] = vmaxf(array[14], array[78]);
    array[14] = tmp;
    tmp = vminf(array[15], array[79]);
    array[79] = vmaxf(array[15], array[79]);
    array[15] = tmp;
    tmp = vminf(array[16], array[80]);
    array[80] = vmaxf(array[16], array[80]);
    array[16] = tmp;
    tmp = vminf(array[0], array[32]);
    array[32] = vmaxf(array[0], array[32]);
    array[0] = tmp;
    tmp = vminf(array[1], array[33]);
    array[33] = vmaxf(array[1], array[33]);
    array[1] = tmp;
    tmp = vminf(array[2], array[34]);
    array[34] = vmaxf(array[2], array[34]);
    array[2] = tmp;
    tmp = vminf(array[3], array[35]);
    array[35] = vmaxf(array[3], array[35]);
    array[3] = tmp;
    tmp = vminf(array[4], array[36]);
    array[36] = vmaxf(array[4], array[36]);
    array[4] = tmp;
    tmp = vminf(array[5], array[37]);
    array[37] = vmaxf(array[5], array[37]);
    array[5] = tmp;
    tmp = vminf(array[6], array[38]);
    array[38] = vmaxf(array[6], array[38]);
    array[6] = tmp;
    tmp = vminf(array[7], array[39]);
    array[39] = vmaxf(array[7], array[39]);
    array[7] = tmp;
    tmp = vminf(array[8], array[40]);
    array[40] = vmaxf(array[8], array[40]);
    array[8] = tmp;
    tmp = vminf(array[9], array[41]);
    array[41] = vmaxf(array[9], array[41]);
    array[9] = tmp;
    tmp = vminf(array[10], array[42]);
    array[42] = vmaxf(array[10], array[42]);
    array[10] = tmp;
    tmp = vminf(array[11], array[43]);
    array[43] = vmaxf(array[11], array[43]);
    array[11] = tmp;
    tmp = vminf(array[12], array[44]);
    array[44] = vmaxf(array[12], array[44]);
    array[12] = tmp;
    tmp = vminf(array[13], array[45]);
    array[45] = vmaxf(array[13], array[45]);
    array[13] = tmp;
    tmp = vminf(array[14], array[46]);
    array[46] = vmaxf(array[14], array[46]);
    array[14] = tmp;
    tmp = vminf(array[15], array[47]);
    array[47] = vmaxf(array[15], array[47]);
    array[15] = tmp;
    tmp = vminf(array[16], array[48]);
    array[48] = vmaxf(array[16], array[48]);
    array[16] = tmp;
    tmp = vminf(array[17], array[49]);
    array[49] = vmaxf(array[17], array[49]);
    array[17] = tmp;
    tmp = vminf(array[18], array[50]);
    array[50] = vmaxf(array[18], array[50]);
    array[18] = tmp;
    tmp = vminf(array[19], array[51]);
    array[51] = vmaxf(array[19], array[51]);
    array[19] = tmp;
    tmp = vminf(array[20], array[52]);
    array[52] = vmaxf(array[20], array[52]);
    array[20] = tmp;
    tmp = vminf(array[21], array[53]);
    array[53] = vmaxf(array[21], array[53]);
    array[21] = tmp;
    tmp = vminf(array[22], array[54]);
    array[54] = vmaxf(array[22], array[54]);
    array[22] = tmp;
    tmp = vminf(array[23], array[55]);
    array[55] = vmaxf(array[23], array[55]);
    array[23] = tmp;
    tmp = vminf(array[24], array[56]);
    array[56] = vmaxf(array[24], array[56]);
    array[24] = tmp;
    tmp = vminf(array[25], array[57]);
    array[57] = vmaxf(array[25], array[57]);
    array[25] = tmp;
    tmp = vminf(array[26], array[58]);
    array[58] = vmaxf(array[26], array[58]);
    array[26] = tmp;
    tmp = vminf(array[27], array[59]);
    array[59] = vmaxf(array[27], array[59]);
    array[27] = tmp;
    tmp = vminf(array[28], array[60]);
    array[60] = vmaxf(array[28], array[60]);
    array[28] = tmp;
    tmp = vminf(array[29], array[61]);
    array[61] = vmaxf(array[29], array[61]);
    array[29] = tmp;
    tmp = vminf(array[30], array[62]);
    array[62] = vmaxf(array[30], array[62]);
    array[30] = tmp;
    tmp = vminf(array[31], array[63]);
    array[63] = vmaxf(array[31], array[63]);
    array[31] = tmp;
    tmp = vminf(array[32], array[64]);
    array[64] = vmaxf(array[32], array[64]);
    array[32] = tmp;
    tmp = vminf(array[33], array[65]);
    array[65] = vmaxf(array[33], array[65]);
    array[33] = tmp;
    tmp = vminf(array[34], array[66]);
    array[66] = vmaxf(array[34], array[66]);
    array[34] = tmp;
    tmp = vminf(array[35], array[67]);
    array[67] = vmaxf(array[35], array[67]);
    array[35] = tmp;
    tmp = vminf(array[36], array[68]);
    array[68] = vmaxf(array[36], array[68]);
    array[36] = tmp;
    tmp = vminf(array[37], array[69]);
    array[69] = vmaxf(array[37], array[69]);
    array[37] = tmp;
    tmp = vminf(array[38], array[70]);
    array[70] = vmaxf(array[38], array[70]);
    array[38] = tmp;
    tmp = vminf(array[39], array[71]);
    array[71] = vmaxf(array[39], array[71]);
    array[39] = tmp;
    tmp = vminf(array[40], array[72]);
    array[72] = vmaxf(array[40], array[72]);
    array[40] = tmp;
    tmp = vminf(array[41], array[73]);
    array[73] = vmaxf(array[41], array[73]);
    array[41] = tmp;
    tmp = vminf(array[42], array[74]);
    array[74] = vmaxf(array[42], array[74]);
    array[42] = tmp;
    tmp = vminf(array[43], array[75]);
    array[75] = vmaxf(array[43], array[75]);
    array[43] = tmp;
    tmp = vminf(array[44], array[76]);
    array[76] = vmaxf(array[44], array[76]);
    array[44] = tmp;
    tmp = vminf(array[45], array[77]);
    array[77] = vmaxf(array[45], array[77]);
    array[45] = tmp;
    tmp = vminf(array[46], array[78]);
    array[78] = vmaxf(array[46], array[78]);
    array[46] = tmp;
    tmp = vminf(array[47], array[79]);
    array[79] = vmaxf(array[47], array[79]);
    array[47] = tmp;
    tmp = vminf(array[48], array[80]);
    array[80] = vmaxf(array[48], array[80]);
    array[48] = tmp;
    tmp = vminf(array[0], array[16]);
    array[16] = vmaxf(array[0], array[16]);
    array[0] = tmp;
    tmp = vminf(array[1], array[17]);
    array[17] = vmaxf(array[1], array[17]);
    array[1] = tmp;
    tmp = vminf(array[2], array[18]);
    array[18] = vmaxf(array[2], array[18]);
    array[2] = tmp;
    tmp = vminf(array[3], array[19]);
    array[19] = vmaxf(array[3], array[19]);
    array[3] = tmp;
    tmp = vminf(array[4], array[20]);
    array[20] = vmaxf(array[4], array[20]);
    array[4] = tmp;
    tmp = vminf(array[5], array[21]);
    array[21] = vmaxf(array[5], array[21]);
    array[5] = tmp;
    tmp = vminf(array[6], array[22]);
    array[22] = vmaxf(array[6], array[22]);
    array[6] = tmp;
    tmp = vminf(array[7], array[23]);
    array[23] = vmaxf(array[7], array[23]);
    array[7] = tmp;
    tmp = vminf(array[8], array[24]);
    array[24] = vmaxf(array[8], array[24]);
    array[8] = tmp;
    tmp = vminf(array[9], array[25]);
    array[25] = vmaxf(array[9], array[25]);
    array[9] = tmp;
    tmp = vminf(array[10], array[26]);
    array[26] = vmaxf(array[10], array[26]);
    array[10] = tmp;
    tmp = vminf(array[11], array[27]);
    array[27] = vmaxf(array[11], array[27]);
    array[11] = tmp;
    tmp = vminf(array[12], array[28]);
    array[28] = vmaxf(array[12], array[28]);
    array[12] = tmp;
    tmp = vminf(array[13], array[29]);
    array[29] = vmaxf(array[13], array[29]);
    array[13] = tmp;
    tmp = vminf(array[14], array[30]);
    array[30] = vmaxf(array[14], array[30]);
    array[14] = tmp;
    tmp = vminf(array[15], array[31]);
    array[31] = vmaxf(array[15], array[31]);
    array[15] = tmp;
    tmp = vminf(array[32], array[48]);
    array[48] = vmaxf(array[32], array[48]);
    array[32] = tmp;
    tmp = vminf(array[33], array[49]);
    array[49] = vmaxf(array[33], array[49]);
    array[33] = tmp;
    tmp = vminf(array[34], array[50]);
    array[50] = vmaxf(array[34], array[50]);
    array[34] = tmp;
    tmp = vminf(array[35], array[51]);
    array[51] = vmaxf(array[35], array[51]);
    array[35] = tmp;
    tmp = vminf(array[36], array[52]);
    array[52] = vmaxf(array[36], array[52]);
    array[36] = tmp;
    tmp = vminf(array[37], array[53]);
    array[53] = vmaxf(array[37], array[53]);
    array[37] = tmp;
    tmp = vminf(array[38], array[54]);
    array[54] = vmaxf(array[38], array[54]);
    array[38] = tmp;
    tmp = vminf(array[39], array[55]);
    array[55] = vmaxf(array[39], array[55]);
    array[39] = tmp;
    tmp = vminf(array[40], array[56]);
    array[56] = vmaxf(array[40], array[56]);
    array[40] = tmp;
    tmp = vminf(array[41], array[57]);
    array[57] = vmaxf(array[41], array[57]);
    array[41] = tmp;
    tmp = vminf(array[42], array[58]);
    array[58] = vmaxf(array[42], array[58]);
    array[42] = tmp;
    tmp = vminf(array[43], array[59]);
    array[59] = vmaxf(array[43], array[59]);
    array[43] = tmp;
    tmp = vminf(array[44], array[60]);
    array[60] = vmaxf(array[44], array[60]);
    array[44] = tmp;
    tmp = vminf(array[45], array[61]);
    array[61] = vmaxf(array[45], array[61]);
    array[45] = tmp;
    tmp = vminf(array[46], array[62]);
    array[62] = vmaxf(array[46], array[62]);
    array[46] = tmp;
    tmp = vminf(array[47], array[63]);
    array[63] = vmaxf(array[47], array[63]);
    array[47] = tmp;
    tmp = vminf(array[64], array[80]);
    array[80] = vmaxf(array[64], array[80]);
    array[64] = tmp;
    tmp = vminf(array[16], array[64]);
    array[64] = vmaxf(array[16], array[64]);
    array[16] = tmp;
    tmp = vminf(array[17], array[65]);
    array[65] = vmaxf(array[17], array[65]);
    array[17] = tmp;
    tmp = vminf(array[18], array[66]);
    array[66] = vmaxf(array[18], array[66]);
    array[18] = tmp;
    tmp = vminf(array[19], array[67]);
    array[67] = vmaxf(array[19], array[67]);
    array[19] = tmp;
    tmp = vminf(array[20], array[68]);
    array[68] = vmaxf(array[20], array[68]);
    array[20] = tmp;
    tmp = vminf(array[21], array[69]);
    array[69] = vmaxf(array[21], array[69]);
    array[21] = tmp;
    tmp = vminf(array[22], array[70]);
    array[70] = vmaxf(array[22], array[70]);
    array[22] = tmp;
    tmp = vminf(array[23], array[71]);
    array[71] = vmaxf(array[23], array[71]);
    array[23] = tmp;
    tmp = vminf(array[24], array[72]);
    array[72] = vmaxf(array[24], array[72]);
    array[24] = tmp;
    tmp = vminf(array[25], array[73]);
    array[73] = vmaxf(array[25], array[73]);
    array[25] = tmp;
    tmp = vminf(array[26], array[74]);
    array[74] = vmaxf(array[26], array[74]);
    array[26] = tmp;
    tmp = vminf(array[27], array[75]);
    array[75] = vmaxf(array[27], array[75]);
    array[27] = tmp;
    tmp = vminf(array[28], array[76]);
    array[76] = vmaxf(array[28], array[76]);
    array[28] = tmp;
    tmp = vminf(array[29], array[77]);
    array[77] = vmaxf(array[29], array[77]);
    array[29] = tmp;
    tmp = vminf(array[30], array[78]);
    array[78] = vmaxf(array[30], array[78]);
    array[30] = tmp;
    tmp = vminf(array[31], array[79]);
    array[79] = vmaxf(array[31], array[79]);
    array[31] = tmp;
    tmp = vminf(array[16], array[32]);
    array[32] = vmaxf(array[16], array[32]);
    array[16] = tmp;
    tmp = vminf(array[17], array[33]);
    array[33] = vmaxf(array[17], array[33]);
    array[17] = tmp;
    tmp = vminf(array[18], array[34]);
    array[34] = vmaxf(array[18], array[34]);
    array[18] = tmp;
    tmp = vminf(array[19], array[35]);
    array[35] = vmaxf(array[19], array[35]);
    array[19] = tmp;
    tmp = vminf(array[20], array[36]);
    array[36] = vmaxf(array[20], array[36]);
    array[20] = tmp;
    tmp = vminf(array[21], array[37]);
    array[37] = vmaxf(array[21], array[37]);
    array[21] = tmp;
    tmp = vminf(array[22], array[38]);
    array[38] = vmaxf(array[22], array[38]);
    array[22] = tmp;
    tmp = vminf(array[23], array[39]);
    array[39] = vmaxf(array[23], array[39]);
    array[23] = tmp;
    tmp = vminf(array[24], array[40]);
    array[40] = vmaxf(array[24], array[40]);
    array[24] = tmp;
    tmp = vminf(array[25], array[41]);
    array[41] = vmaxf(array[25], array[41]);
    array[25] = tmp;
    tmp = vminf(array[26], array[42]);
    array[42] = vmaxf(array[26], array[42]);
    array[26] = tmp;
    tmp = vminf(array[27], array[43]);
    array[43] = vmaxf(array[27], array[43]);
    array[27] = tmp;
    tmp = vminf(array[28], array[44]);
    array[44] = vmaxf(array[28], array[44]);
    array[28] = tmp;
    tmp = vminf(array[29], array[45]);
    array[45] = vmaxf(array[29], array[45]);
    array[29] = tmp;
    tmp = vminf(array[30], array[46]);
    array[46] = vmaxf(array[30], array[46]);
    array[30] = tmp;
    tmp = vminf(array[31], array[47]);
    array[47] = vmaxf(array[31], array[47]);
    array[31] = tmp;
    tmp = vminf(array[48], array[64]);
    array[64] = vmaxf(array[48], array[64]);
    array[48] = tmp;
    tmp = vminf(array[49], array[65]);
    array[65] = vmaxf(array[49], array[65]);
    array[49] = tmp;
    tmp = vminf(array[50], array[66]);
    array[66] = vmaxf(array[50], array[66]);
    array[50] = tmp;
    tmp = vminf(array[51], array[67]);
    array[67] = vmaxf(array[51], array[67]);
    array[51] = tmp;
    tmp = vminf(array[52], array[68]);
    array[68] = vmaxf(array[52], array[68]);
    array[52] = tmp;
    tmp = vminf(array[53], array[69]);
    array[69] = vmaxf(array[53], array[69]);
    array[53] = tmp;
    tmp = vminf(array[54], array[70]);
    array[70] = vmaxf(array[54], array[70]);
    array[54] = tmp;
    tmp = vminf(array[55], array[71]);
    array[71] = vmaxf(array[55], array[71]);
    array[55] = tmp;
    tmp = vminf(array[56], array[72]);
    array[72] = vmaxf(array[56], array[72]);
    array[56] = tmp;
    tmp = vminf(array[57], array[73]);
    array[73] = vmaxf(array[57], array[73]);
    array[57] = tmp;
    tmp = vminf(array[58], array[74]);
    array[74] = vmaxf(array[58], array[74]);
    array[58] = tmp;
    tmp = vminf(array[59], array[75]);
    array[75] = vmaxf(array[59], array[75]);
    array[59] = tmp;
    tmp = vminf(array[60], array[76]);
    array[76] = vmaxf(array[60], array[76]);
    array[60] = tmp;
    tmp = vminf(array[61], array[77]);
    array[77] = vmaxf(array[61], array[77]);
    array[61] = tmp;
    tmp = vminf(array[62], array[78]);
    array[78] = vmaxf(array[62], array[78]);
    array[62] = tmp;
    tmp = vminf(array[63], array[79]);
    array[79] = vmaxf(array[63], array[79]);
    array[63] = tmp;
    tmp = vminf(array[0], array[8]);
    array[8] = vmaxf(array[0], array[8]);
    array[0] = tmp;
    tmp = vminf(array[1], array[9]);
    array[9] = vmaxf(array[1], array[9]);
    array[1] = tmp;
    tmp = vminf(array[2], array[10]);
    array[10] = vmaxf(array[2], array[10]);
    array[2] = tmp;
    tmp = vminf(array[3], array[11]);
    array[11] = vmaxf(array[3], array[11]);
    array[3] = tmp;
    tmp = vminf(array[4], array[12]);
    array[12] = vmaxf(array[4], array[12]);
    array[4] = tmp;
    tmp = vminf(array[5], array[13]);
    array[13] = vmaxf(array[5], array[13]);
    array[5] = tmp;
    tmp = vminf(array[6], array[14]);
    array[14] = vmaxf(array[6], array[14]);
    array[6] = tmp;
    tmp = vminf(array[7], array[15]);
    array[15] = vmaxf(array[7], array[15]);
    array[7] = tmp;
    tmp = vminf(array[16], array[24]);
    array[24] = vmaxf(array[16], array[24]);
    array[16] = tmp;
    tmp = vminf(array[17], array[25]);
    array[25] = vmaxf(array[17], array[25]);
    array[17] = tmp;
    tmp = vminf(array[18], array[26]);
    array[26] = vmaxf(array[18], array[26]);
    array[18] = tmp;
    tmp = vminf(array[19], array[27]);
    array[27] = vmaxf(array[19], array[27]);
    array[19] = tmp;
    tmp = vminf(array[20], array[28]);
    array[28] = vmaxf(array[20], array[28]);
    array[20] = tmp;
    tmp = vminf(array[21], array[29]);
    array[29] = vmaxf(array[21], array[29]);
    array[21] = tmp;
    tmp = vminf(array[22], array[30]);
    array[30] = vmaxf(array[22], array[30]);
    array[22] = tmp;
    tmp = vminf(array[23], array[31]);
    array[31] = vmaxf(array[23], array[31]);
    array[23] = tmp;
    tmp = vminf(array[32], array[40]);
    array[40] = vmaxf(array[32], array[40]);
    array[32] = tmp;
    tmp = vminf(array[33], array[41]);
    array[41] = vmaxf(array[33], array[41]);
    array[33] = tmp;
    tmp = vminf(array[34], array[42]);
    array[42] = vmaxf(array[34], array[42]);
    array[34] = tmp;
    tmp = vminf(array[35], array[43]);
    array[43] = vmaxf(array[35], array[43]);
    array[35] = tmp;
    tmp = vminf(array[36], array[44]);
    array[44] = vmaxf(array[36], array[44]);
    array[36] = tmp;
    tmp = vminf(array[37], array[45]);
    array[45] = vmaxf(array[37], array[45]);
    array[37] = tmp;
    tmp = vminf(array[38], array[46]);
    array[46] = vmaxf(array[38], array[46]);
    array[38] = tmp;
    tmp = vminf(array[39], array[47]);
    array[47] = vmaxf(array[39], array[47]);
    array[39] = tmp;
    tmp = vminf(array[48], array[56]);
    array[56] = vmaxf(array[48], array[56]);
    array[48] = tmp;
    tmp = vminf(array[49], array[57]);
    array[57] = vmaxf(array[49], array[57]);
    array[49] = tmp;
    tmp = vminf(array[50], array[58]);
    array[58] = vmaxf(array[50], array[58]);
    array[50] = tmp;
    tmp = vminf(array[51], array[59]);
    array[59] = vmaxf(array[51], array[59]);
    array[51] = tmp;
    tmp = vminf(array[52], array[60]);
    array[60] = vmaxf(array[52], array[60]);
    array[52] = tmp;
    tmp = vminf(array[53], array[61]);
    array[61] = vmaxf(array[53], array[61]);
    array[53] = tmp;
    tmp = vminf(array[54], array[62]);
    array[62] = vmaxf(array[54], array[62]);
    array[54] = tmp;
    tmp = vminf(array[55], array[63]);
    array[63] = vmaxf(array[55], array[63]);
    array[55] = tmp;
    tmp = vminf(array[64], array[72]);
    array[72] = vmaxf(array[64], array[72]);
    array[64] = tmp;
    tmp = vminf(array[65], array[73]);
    array[73] = vmaxf(array[65], array[73]);
    array[65] = tmp;
    tmp = vminf(array[66], array[74]);
    array[74] = vmaxf(array[66], array[74]);
    array[66] = tmp;
    tmp = vminf(array[67], array[75]);
    array[75] = vmaxf(array[67], array[75]);
    array[67] = tmp;
    tmp = vminf(array[68], array[76]);
    array[76] = vmaxf(array[68], array[76]);
    array[68] = tmp;
    tmp = vminf(array[69], array[77]);
    array[77] = vmaxf(array[69], array[77]);
    array[69] = tmp;
    tmp = vminf(array[70], array[78]);
    array[78] = vmaxf(array[70], array[78]);
    array[70] = tmp;
    tmp = vminf(array[71], array[79]);
    array[79] = vmaxf(array[71], array[79]);
    array[71] = tmp;
    tmp = vminf(array[8], array[64]);
    array[64] = vmaxf(array[8], array[64]);
    array[8] = tmp;
    tmp = vminf(array[9], array[65]);
    array[65] = vmaxf(array[9], array[65]);
    array[9] = tmp;
    tmp = vminf(array[10], array[66]);
    array[66] = vmaxf(array[10], array[66]);
    array[10] = tmp;
    tmp = vminf(array[11], array[67]);
    array[67] = vmaxf(array[11], array[67]);
    array[11] = tmp;
    tmp = vminf(array[12], array[68]);
    array[68] = vmaxf(array[12], array[68]);
    array[12] = tmp;
    tmp = vminf(array[13], array[69]);
    array[69] = vmaxf(array[13], array[69]);
    array[13] = tmp;
    tmp = vminf(array[14], array[70]);
    array[70] = vmaxf(array[14], array[70]);
    array[14] = tmp;
    tmp = vminf(array[15], array[71]);
    array[71] = vmaxf(array[15], array[71]);
    array[15] = tmp;
    tmp = vminf(array[24], array[80]);
    array[80] = vmaxf(array[24], array[80]);
    array[24] = tmp;
    tmp = vminf(array[8], array[32]);
    array[32] = vmaxf(array[8], array[32]);
    array[8] = tmp;
    tmp = vminf(array[9], array[33]);
    array[33] = vmaxf(array[9], array[33]);
    array[9] = tmp;
    tmp = vminf(array[10], array[34]);
    array[34] = vmaxf(array[10], array[34]);
    array[10] = tmp;
    tmp = vminf(array[11], array[35]);
    array[35] = vmaxf(array[11], array[35]);
    array[11] = tmp;
    tmp = vminf(array[12], array[36]);
    array[36] = vmaxf(array[12], array[36]);
    array[12] = tmp;
    tmp = vminf(array[13], array[37]);
    array[37] = vmaxf(array[13], array[37]);
    array[13] = tmp;
    tmp = vminf(array[14], array[38]);
    array[38] = vmaxf(array[14], array[38]);
    array[14] = tmp;
    tmp = vminf(array[15], array[39]);
    array[39] = vmaxf(array[15], array[39]);
    array[15] = tmp;
    tmp = vminf(array[24], array[48]);
    array[48] = vmaxf(array[24], array[48]);
    array[24] = tmp;
    tmp = vminf(array[25], array[49]);
    array[49] = vmaxf(array[25], array[49]);
    array[25] = tmp;
    tmp = vminf(array[26], array[50]);
    array[50] = vmaxf(array[26], array[50]);
    array[26] = tmp;
    tmp = vminf(array[27], array[51]);
    array[51] = vmaxf(array[27], array[51]);
    array[27] = tmp;
    tmp = vminf(array[28], array[52]);
    array[52] = vmaxf(array[28], array[52]);
    array[28] = tmp;
    tmp = vminf(array[29], array[53]);
    array[53] = vmaxf(array[29], array[53]);
    array[29] = tmp;
    tmp = vminf(array[30], array[54]);
    array[54] = vmaxf(array[30], array[54]);
    array[30] = tmp;
    tmp = vminf(array[31], array[55]);
    array[55] = vmaxf(array[31], array[55]);
    array[31] = tmp;
    tmp = vminf(array[40], array[64]);
    array[64] = vmaxf(array[40], array[64]);
    array[40] = tmp;
    tmp = vminf(array[41], array[65]);
    array[65] = vmaxf(array[41], array[65]);
    array[41] = tmp;
    tmp = vminf(array[42], array[66]);
    array[66] = vmaxf(array[42], array[66]);
    array[42] = tmp;
    tmp = vminf(array[43], array[67]);
    array[67] = vmaxf(array[43], array[67]);
    array[43] = tmp;
    tmp = vminf(array[44], array[68]);
    array[68] = vmaxf(array[44], array[68]);
    array[44] = tmp;
    tmp = vminf(array[45], array[69]);
    array[69] = vmaxf(array[45], array[69]);
    array[45] = tmp;
    tmp = vminf(array[46], array[70]);
    array[70] = vmaxf(array[46], array[70]);
    array[46] = tmp;
    tmp = vminf(array[47], array[71]);
    array[71] = vmaxf(array[47], array[71]);
    array[47] = tmp;
    tmp = vminf(array[56], array[80]);
    array[80] = vmaxf(array[56], array[80]);
    array[56] = tmp;
    tmp = vminf(array[8], array[16]);
    array[16] = vmaxf(array[8], array[16]);
    array[8] = tmp;
    tmp = vminf(array[9], array[17]);
    array[17] = vmaxf(array[9], array[17]);
    array[9] = tmp;
    tmp = vminf(array[10], array[18]);
    array[18] = vmaxf(array[10], array[18]);
    array[10] = tmp;
    tmp = vminf(array[11], array[19]);
    array[19] = vmaxf(array[11], array[19]);
    array[11] = tmp;
    tmp = vminf(array[12], array[20]);
    array[20] = vmaxf(array[12], array[20]);
    array[12] = tmp;
    tmp = vminf(array[13], array[21]);
    array[21] = vmaxf(array[13], array[21]);
    array[13] = tmp;
    tmp = vminf(array[14], array[22]);
    array[22] = vmaxf(array[14], array[22]);
    array[14] = tmp;
    tmp = vminf(array[15], array[23]);
    array[23] = vmaxf(array[15], array[23]);
    array[15] = tmp;
    tmp = vminf(array[24], array[32]);
    array[32] = vmaxf(array[24], array[32]);
    array[24] = tmp;
    tmp = vminf(array[25], array[33]);
    array[33] = vmaxf(array[25], array[33]);
    array[25] = tmp;
    tmp = vminf(array[26], array[34]);
    array[34] = vmaxf(array[26], array[34]);
    array[26] = tmp;
    tmp = vminf(array[27], array[35]);
    array[35] = vmaxf(array[27], array[35]);
    array[27] = tmp;
    tmp = vminf(array[28], array[36]);
    array[36] = vmaxf(array[28], array[36]);
    array[28] = tmp;
    tmp = vminf(array[29], array[37]);
    array[37] = vmaxf(array[29], array[37]);
    array[29] = tmp;
    tmp = vminf(array[30], array[38]);
    array[38] = vmaxf(array[30], array[38]);
    array[30] = tmp;
    tmp = vminf(array[31], array[39]);
    array[39] = vmaxf(array[31], array[39]);
    array[31] = tmp;
    tmp = vminf(array[40], array[48]);
    array[48] = vmaxf(array[40], array[48]);
    array[40] = tmp;
    tmp = vminf(array[41], array[49]);
    array[49] = vmaxf(array[41], array[49]);
    array[41] = tmp;
    tmp = vminf(array[42], array[50]);
    array[50] = vmaxf(array[42], array[50]);
    array[42] = tmp;
    tmp = vminf(array[43], array[51]);
    array[51] = vmaxf(array[43], array[51]);
    array[43] = tmp;
    tmp = vminf(array[44], array[52]);
    array[52] = vmaxf(array[44], array[52]);
    array[44] = tmp;
    tmp = vminf(array[45], array[53]);
    array[53] = vmaxf(array[45], array[53]);
    array[45] = tmp;
    tmp = vminf(array[46], array[54]);
    array[54] = vmaxf(array[46], array[54]);
    array[46] = tmp;
    tmp = vminf(array[47], array[55]);
    array[55] = vmaxf(array[47], array[55]);
    array[47] = tmp;
    tmp = vminf(array[56], array[64]);
    array[64] = vmaxf(array[56], array[64]);
    array[56] = tmp;
    tmp = vminf(array[57], array[65]);
    array[65] = vmaxf(array[57], array[65]);
    array[57] = tmp;
    tmp = vminf(array[58], array[66]);
    array[66] = vmaxf(array[58], array[66]);
    array[58] = tmp;
    tmp = vminf(array[59], array[67]);
    array[67] = vmaxf(array[59], array[67]);
    array[59] = tmp;
    tmp = vminf(array[60], array[68]);
    array[68] = vmaxf(array[60], array[68]);
    array[60] = tmp;
    tmp = vminf(array[61], array[69]);
    array[69] = vmaxf(array[61], array[69]);
    array[61] = tmp;
    tmp = vminf(array[62], array[70]);
    array[70] = vmaxf(array[62], array[70]);
    array[62] = tmp;
    tmp = vminf(array[63], array[71]);
    array[71] = vmaxf(array[63], array[71]);
    array[63] = tmp;
    tmp = vminf(array[72], array[80]);
    array[80] = vmaxf(array[72], array[80]);
    array[72] = tmp;
    tmp = vminf(array[0], array[4]);
    array[4] = vmaxf(array[0], array[4]);
    array[0] = tmp;
    tmp = vminf(array[1], array[5]);
    array[5] = vmaxf(array[1], array[5]);
    array[1] = tmp;
    tmp = vminf(array[2], array[6]);
    array[6] = vmaxf(array[2], array[6]);
    array[2] = tmp;
    tmp = vminf(array[3], array[7]);
    array[7] = vmaxf(array[3], array[7]);
    array[3] = tmp;
    tmp = vminf(array[8], array[12]);
    array[12] = vmaxf(array[8], array[12]);
    array[8] = tmp;
    tmp = vminf(array[9], array[13]);
    array[13] = vmaxf(array[9], array[13]);
    array[9] = tmp;
    tmp = vminf(array[10], array[14]);
    array[14] = vmaxf(array[10], array[14]);
    array[10] = tmp;
    tmp = vminf(array[11], array[15]);
    array[15] = vmaxf(array[11], array[15]);
    array[11] = tmp;
    tmp = vminf(array[16], array[20]);
    array[20] = vmaxf(array[16], array[20]);
    array[16] = tmp;
    tmp = vminf(array[17], array[21]);
    array[21] = vmaxf(array[17], array[21]);
    array[17] = tmp;
    tmp = vminf(array[18], array[22]);
    array[22] = vmaxf(array[18], array[22]);
    array[18] = tmp;
    tmp = vminf(array[19], array[23]);
    array[23] = vmaxf(array[19], array[23]);
    array[19] = tmp;
    tmp = vminf(array[24], array[28]);
    array[28] = vmaxf(array[24], array[28]);
    array[24] = tmp;
    tmp = vminf(array[25], array[29]);
    array[29] = vmaxf(array[25], array[29]);
    array[25] = tmp;
    tmp = vminf(array[26], array[30]);
    array[30] = vmaxf(array[26], array[30]);
    array[26] = tmp;
    tmp = vminf(array[27], array[31]);
    array[31] = vmaxf(array[27], array[31]);
    array[27] = tmp;
    tmp = vminf(array[32], array[36]);
    array[36] = vmaxf(array[32], array[36]);
    array[32] = tmp;
    tmp = vminf(array[33], array[37]);
    array[37] = vmaxf(array[33], array[37]);
    array[33] = tmp;
    tmp = vminf(array[34], array[38]);
    array[38] = vmaxf(array[34], array[38]);
    array[34] = tmp;
    tmp = vminf(array[35], array[39]);
    array[39] = vmaxf(array[35], array[39]);
    array[35] = tmp;
    tmp = vminf(array[40], array[44]);
    array[44] = vmaxf(array[40], array[44]);
    array[40] = tmp;
    tmp = vminf(array[41], array[45]);
    array[45] = vmaxf(array[41], array[45]);
    array[41] = tmp;
    tmp = vminf(array[42], array[46]);
    array[46] = vmaxf(array[42], array[46]);
    array[42] = tmp;
    tmp = vminf(array[43], array[47]);
    array[47] = vmaxf(array[43], array[47]);
    array[43] = tmp;
    tmp = vminf(array[48], array[52]);
    array[52] = vmaxf(array[48], array[52]);
    array[48] = tmp;
    tmp = vminf(array[49], array[53]);
    array[53] = vmaxf(array[49], array[53]);
    array[49] = tmp;
    tmp = vminf(array[50], array[54]);
    array[54] = vmaxf(array[50], array[54]);
    array[50] = tmp;
    tmp = vminf(array[51], array[55]);
    array[55] = vmaxf(array[51], array[55]);
    array[51] = tmp;
    tmp = vminf(array[56], array[60]);
    array[60] = vmaxf(array[56], array[60]);
    array[56] = tmp;
    tmp = vminf(array[57], array[61]);
    array[61] = vmaxf(array[57], array[61]);
    array[57] = tmp;
    tmp = vminf(array[58], array[62]);
    array[62] = vmaxf(array[58], array[62]);
    array[58] = tmp;
    tmp = vminf(array[59], array[63]);
    array[63] = vmaxf(array[59], array[63]);
    array[59] = tmp;
    tmp = vminf(array[64], array[68]);
    array[68] = vmaxf(array[64], array[68]);
    array[64] = tmp;
    tmp = vminf(array[65], array[69]);
    array[69] = vmaxf(array[65], array[69]);
    array[65] = tmp;
    tmp = vminf(array[66], array[70]);
    array[70] = vmaxf(array[66], array[70]);
    array[66] = tmp;
    tmp = vminf(array[67], array[71]);
    array[71] = vmaxf(array[67], array[71]);
    array[67] = tmp;
    tmp = vminf(array[72], array[76]);
    array[76] = vmaxf(array[72], array[76]);
    array[72] = tmp;
    tmp = vminf(array[73], array[77]);
    array[77] = vmaxf(array[73], array[77]);
    array[73] = tmp;
    tmp = vminf(array[74], array[78]);
    array[78] = vmaxf(array[74], array[78]);
    array[74] = tmp;
    tmp = vminf(array[75], array[79]);
    array[79] = vmaxf(array[75], array[79]);
    array[75] = tmp;
    tmp = vminf(array[4], array[64]);
    array[64] = vmaxf(array[4], array[64]);
    array[4] = tmp;
    tmp = vminf(array[5], array[65]);
    array[65] = vmaxf(array[5], array[65]);
    array[5] = tmp;
    tmp = vminf(array[6], array[66]);
    array[66] = vmaxf(array[6], array[66]);
    array[6] = tmp;
    tmp = vminf(array[7], array[67]);
    array[67] = vmaxf(array[7], array[67]);
    array[7] = tmp;
    tmp = vminf(array[12], array[72]);
    array[72] = vmaxf(array[12], array[72]);
    array[12] = tmp;
    tmp = vminf(array[13], array[73]);
    array[73] = vmaxf(array[13], array[73]);
    array[13] = tmp;
    tmp = vminf(array[14], array[74]);
    array[74] = vmaxf(array[14], array[74]);
    array[14] = tmp;
    tmp = vminf(array[15], array[75]);
    array[75] = vmaxf(array[15], array[75]);
    array[15] = tmp;
    tmp = vminf(array[20], array[80]);
    array[80] = vmaxf(array[20], array[80]);
    array[20] = tmp;
    tmp = vminf(array[4], array[32]);
    array[32] = vmaxf(array[4], array[32]);
    array[4] = tmp;
    tmp = vminf(array[5], array[33]);
    array[33] = vmaxf(array[5], array[33]);
    array[5] = tmp;
    tmp = vminf(array[6], array[34]);
    array[34] = vmaxf(array[6], array[34]);
    array[6] = tmp;
    tmp = vminf(array[7], array[35]);
    array[35] = vmaxf(array[7], array[35]);
    array[7] = tmp;
    tmp = vminf(array[12], array[40]);
    array[40] = vmaxf(array[12], array[40]);
    array[12] = tmp;
    tmp = vminf(array[13], array[41]);
    array[41] = vmaxf(array[13], array[41]);
    array[13] = tmp;
    tmp = vminf(array[14], array[42]);
    array[42] = vmaxf(array[14], array[42]);
    array[14] = tmp;
    tmp = vminf(array[15], array[43]);
    array[43] = vmaxf(array[15], array[43]);
    array[15] = tmp;
    tmp = vminf(array[20], array[48]);
    array[48] = vmaxf(array[20], array[48]);
    array[20] = tmp;
    tmp = vminf(array[21], array[49]);
    array[49] = vmaxf(array[21], array[49]);
    array[21] = tmp;
    tmp = vminf(array[22], array[50]);
    array[50] = vmaxf(array[22], array[50]);
    array[22] = tmp;
    tmp = vminf(array[23], array[51]);
    array[51] = vmaxf(array[23], array[51]);
    array[23] = tmp;
    tmp = vminf(array[28], array[56]);
    array[56] = vmaxf(array[28], array[56]);
    array[28] = tmp;
    tmp = vminf(array[29], array[57]);
    array[57] = vmaxf(array[29], array[57]);
    array[29] = tmp;
    tmp = vminf(array[30], array[58]);
    array[58] = vmaxf(array[30], array[58]);
    array[30] = tmp;
    tmp = vminf(array[31], array[59]);
    array[59] = vmaxf(array[31], array[59]);
    array[31] = tmp;
    tmp = vminf(array[36], array[64]);
    array[64] = vmaxf(array[36], array[64]);
    array[36] = tmp;
    tmp = vminf(array[37], array[65]);
    array[65] = vmaxf(array[37], array[65]);
    array[37] = tmp;
    tmp = vminf(array[38], array[66]);
    array[66] = vmaxf(array[38], array[66]);
    array[38] = tmp;
    tmp = vminf(array[39], array[67]);
    array[67] = vmaxf(array[39], array[67]);
    array[39] = tmp;
    tmp = vminf(array[44], array[72]);
    array[72] = vmaxf(array[44], array[72]);
    array[44] = tmp;
    tmp = vminf(array[45], array[73]);
    array[73] = vmaxf(array[45], array[73]);
    array[45] = tmp;
    tmp = vminf(array[46], array[74]);
    array[74] = vmaxf(array[46], array[74]);
    array[46] = tmp;
    tmp = vminf(array[47], array[75]);
    array[75] = vmaxf(array[47], array[75]);
    array[47] = tmp;
    tmp = vminf(array[52], array[80]);
    array[80] = vmaxf(array[52], array[80]);
    array[52] = tmp;
    tmp = vminf(array[4], array[16]);
    array[16] = vmaxf(array[4], array[16]);
    array[4] = tmp;
    tmp = vminf(array[5], array[17]);
    array[17] = vmaxf(array[5], array[17]);
    array[5] = tmp;
    tmp = vminf(array[6], array[18]);
    array[18] = vmaxf(array[6], array[18]);
    array[6] = tmp;
    tmp = vminf(array[7], array[19]);
    array[19] = vmaxf(array[7], array[19]);
    array[7] = tmp;
    tmp = vminf(array[12], array[24]);
    array[24] = vmaxf(array[12], array[24]);
    array[12] = tmp;
    tmp = vminf(array[13], array[25]);
    array[25] = vmaxf(array[13], array[25]);
    array[13] = tmp;
    tmp = vminf(array[14], array[26]);
    array[26] = vmaxf(array[14], array[26]);
    array[14] = tmp;
    tmp = vminf(array[15], array[27]);
    array[27] = vmaxf(array[15], array[27]);
    array[15] = tmp;
    tmp = vminf(array[20], array[32]);
    array[32] = vmaxf(array[20], array[32]);
    array[20] = tmp;
    tmp = vminf(array[21], array[33]);
    array[33] = vmaxf(array[21], array[33]);
    array[21] = tmp;
    tmp = vminf(array[22], array[34]);
    array[34] = vmaxf(array[22], array[34]);
    array[22] = tmp;
    tmp = vminf(array[23], array[35]);
    array[35] = vmaxf(array[23], array[35]);
    array[23] = tmp;
    tmp = vminf(array[28], array[40]);
    array[40] = vmaxf(array[28], array[40]);
    array[28] = tmp;
    tmp = vminf(array[29], array[41]);
    array[41] = vmaxf(array[29], array[41]);
    array[29] = tmp;
    tmp = vminf(array[30], array[42]);
    array[42] = vmaxf(array[30], array[42]);
    array[30] = tmp;
    tmp = vminf(array[31], array[43]);
    array[43] = vmaxf(array[31], array[43]);
    array[31] = tmp;
    tmp = vminf(array[36], array[48]);
    array[48] = vmaxf(array[36], array[48]);
    array[36] = tmp;
    tmp = vminf(array[37], array[49]);
    array[49] = vmaxf(array[37], array[49]);
    array[37] = tmp;
    tmp = vminf(array[38], array[50]);
    array[50] = vmaxf(array[38], array[50]);
    array[38] = tmp;
    tmp = vminf(array[39], array[51]);
    array[51] = vmaxf(array[39], array[51]);
    array[39] = tmp;
    tmp = vminf(array[44], array[56]);
    array[56] = vmaxf(array[44], array[56]);
    array[44] = tmp;
    tmp = vminf(array[45], array[57]);
    array[57] = vmaxf(array[45], array[57]);
    array[45] = tmp;
    tmp = vminf(array[46], array[58]);
    array[58] = vmaxf(array[46], array[58]);
    array[46] = tmp;
    tmp = vminf(array[47], array[59]);
    array[59] = vmaxf(array[47], array[59]);
    array[47] = tmp;
    tmp = vminf(array[52], array[64]);
    array[64] = vmaxf(array[52], array[64]);
    array[52] = tmp;
    tmp = vminf(array[53], array[65]);
    array[65] = vmaxf(array[53], array[65]);
    array[53] = tmp;
    tmp = vminf(array[54], array[66]);
    array[66] = vmaxf(array[54], array[66]);
    array[54] = tmp;
    tmp = vminf(array[55], array[67]);
    array[67] = vmaxf(array[55], array[67]);
    array[55] = tmp;
    tmp = vminf(array[60], array[72]);
    array[72] = vmaxf(array[60], array[72]);
    array[60] = tmp;
    tmp = vminf(array[61], array[73]);
    array[73] = vmaxf(array[61], array[73]);
    array[61] = tmp;
    tmp = vminf(array[62], array[74]);
    array[74] = vmaxf(array[62], array[74]);
    array[62] = tmp;
    tmp = vminf(array[63], array[75]);
    array[75] = vmaxf(array[63], array[75]);
    array[63] = tmp;
    tmp = vminf(array[68], array[80]);
    array[80] = vmaxf(array[68], array[80]);
    array[68] = tmp;
    tmp = vminf(array[4], array[8]);
    array[8] = vmaxf(array[4], array[8]);
    array[4] = tmp;
    tmp = vminf(array[5], array[9]);
    array[9] = vmaxf(array[5], array[9]);
    array[5] = tmp;
    tmp = vminf(array[6], array[10]);
    array[10] = vmaxf(array[6], array[10]);
    array[6] = tmp;
    tmp = vminf(array[7], array[11]);
    array[11] = vmaxf(array[7], array[11]);
    array[7] = tmp;
    tmp = vminf(array[12], array[16]);
    array[16] = vmaxf(array[12], array[16]);
    array[12] = tmp;
    tmp = vminf(array[13], array[17]);
    array[17] = vmaxf(array[13], array[17]);
    array[13] = tmp;
    tmp = vminf(array[14], array[18]);
    array[18] = vmaxf(array[14], array[18]);
    array[14] = tmp;
    tmp = vminf(array[15], array[19]);
    array[19] = vmaxf(array[15], array[19]);
    array[15] = tmp;
    tmp = vminf(array[20], array[24]);
    array[24] = vmaxf(array[20], array[24]);
    array[20] = tmp;
    tmp = vminf(array[21], array[25]);
    array[25] = vmaxf(array[21], array[25]);
    array[21] = tmp;
    tmp = vminf(array[22], array[26]);
    array[26] = vmaxf(array[22], array[26]);
    array[22] = tmp;
    tmp = vminf(array[23], array[27]);
    array[27] = vmaxf(array[23], array[27]);
    array[23] = tmp;
    tmp = vminf(array[28], array[32]);
    array[32] = vmaxf(array[28], array[32]);
    array[28] = tmp;
    tmp = vminf(array[29], array[33]);
    array[33] = vmaxf(array[29], array[33]);
    array[29] = tmp;
    tmp = vminf(array[30], array[34]);
    array[34] = vmaxf(array[30], array[34]);
    array[30] = tmp;
    tmp = vminf(array[31], array[35]);
    array[35] = vmaxf(array[31], array[35]);
    array[31] = tmp;
    tmp = vminf(array[36], array[40]);
    array[40] = vmaxf(array[36], array[40]);
    array[36] = tmp;
    tmp = vminf(array[37], array[41]);
    array[41] = vmaxf(array[37], array[41]);
    array[37] = tmp;
    tmp = vminf(array[38], array[42]);
    array[42] = vmaxf(array[38], array[42]);
    array[38] = tmp;
    tmp = vminf(array[39], array[43]);
    array[43] = vmaxf(array[39], array[43]);
    array[39] = tmp;
    tmp = vminf(array[44], array[48]);
    array[48] = vmaxf(array[44], array[48]);
    array[44] = tmp;
    tmp = vminf(array[45], array[49]);
    array[49] = vmaxf(array[45], array[49]);
    array[45] = tmp;
    tmp = vminf(array[46], array[50]);
    array[50] = vmaxf(array[46], array[50]);
    array[46] = tmp;
    tmp = vminf(array[47], array[51]);
    array[51] = vmaxf(array[47], array[51]);
    array[47] = tmp;
    tmp = vminf(array[52], array[56]);
    array[56] = vmaxf(array[52], array[56]);
    array[52] = tmp;
    tmp = vminf(array[53], array[57]);
    array[57] = vmaxf(array[53], array[57]);
    array[53] = tmp;
    tmp = vminf(array[54], array[58]);
    array[58] = vmaxf(array[54], array[58]);
    array[54] = tmp;
    tmp = vminf(array[55], array[59]);
    array[59] = vmaxf(array[55], array[59]);
    array[55] = tmp;
    tmp = vminf(array[60], array[64]);
    array[64] = vmaxf(array[60], array[64]);
    array[60] = tmp;
    tmp = vminf(array[61], array[65]);
    array[65] = vmaxf(array[61], array[65]);
    array[61] = tmp;
    tmp = vminf(array[62], array[66]);
    array[66] = vmaxf(array[62], array[66]);
    array[62] = tmp;
    tmp = vminf(array[63], array[67]);
    array[67] = vmaxf(array[63], array[67]);
    array[63] = tmp;
    tmp = vminf(array[68], array[72]);
    array[72] = vmaxf(array[68], array[72]);
    array[68] = tmp;
    tmp = vminf(array[69], array[73]);
    array[73] = vmaxf(array[69], array[73]);
    array[69] = tmp;
    tmp = vminf(array[70], array[74]);
    array[74] = vmaxf(array[70], array[74]);
    array[70] = tmp;
    tmp = vminf(array[71], array[75]);
    array[75] = vmaxf(array[71], array[75]);
    array[71] = tmp;
    tmp = vminf(array[76], array[80]);
    array[80] = vmaxf(array[76], array[80]);
    array[76] = tmp;
    tmp = vminf(array[0], array[2]);
    array[2] = vmaxf(array[0], array[2]);
    array[0] = tmp;
    tmp = vminf(array[1], array[3]);
    array[3] = vmaxf(array[1], array[3]);
    array[1] = tmp;
    tmp = vminf(array[4], array[6]);
    array[6] = vmaxf(array[4], array[6]);
    array[4] = tmp;
    tmp = vminf(array[5], array[7]);
    array[7] = vmaxf(array[5], array[7]);
    array[5] = tmp;
    tmp = vminf(array[8], array[10]);
    array[10] = vmaxf(array[8], array[10]);
    array[8] = tmp;
    tmp = vminf(array[9], array[11]);
    array[11] = vmaxf(array[9], array[11]);
    array[9] = tmp;
    tmp = vminf(array[12], array[14]);
    array[14] = vmaxf(array[12], array[14]);
    array[12] = tmp;
    tmp = vminf(array[13], array[15]);
    array[15] = vmaxf(array[13], array[15]);
    array[13] = tmp;
    tmp = vminf(array[16], array[18]);
    array[18] = vmaxf(array[16], array[18]);
    array[16] = tmp;
    tmp = vminf(array[17], array[19]);
    array[19] = vmaxf(array[17], array[19]);
    array[17] = tmp;
    tmp = vminf(array[20], array[22]);
    array[22] = vmaxf(array[20], array[22]);
    array[20] = tmp;
    tmp = vminf(array[21], array[23]);
    array[23] = vmaxf(array[21], array[23]);
    array[21] = tmp;
    tmp = vminf(array[24], array[26]);
    array[26] = vmaxf(array[24], array[26]);
    array[24] = tmp;
    tmp = vminf(array[25], array[27]);
    array[27] = vmaxf(array[25], array[27]);
    array[25] = tmp;
    tmp = vminf(array[28], array[30]);
    array[30] = vmaxf(array[28], array[30]);
    array[28] = tmp;
    tmp = vminf(array[29], array[31]);
    array[31] = vmaxf(array[29], array[31]);
    array[29] = tmp;
    tmp = vminf(array[32], array[34]);
    array[34] = vmaxf(array[32], array[34]);
    array[32] = tmp;
    tmp = vminf(array[33], array[35]);
    array[35] = vmaxf(array[33], array[35]);
    array[33] = tmp;
    tmp = vminf(array[36], array[38]);
    array[38] = vmaxf(array[36], array[38]);
    array[36] = tmp;
    tmp = vminf(array[37], array[39]);
    array[39] = vmaxf(array[37], array[39]);
    array[37] = tmp;
    tmp = vminf(array[40], array[42]);
    array[42] = vmaxf(array[40], array[42]);
    array[40] = tmp;
    tmp = vminf(array[41], array[43]);
    array[43] = vmaxf(array[41], array[43]);
    array[41] = tmp;
    tmp = vminf(array[44], array[46]);
    array[46] = vmaxf(array[44], array[46]);
    array[44] = tmp;
    tmp = vminf(array[45], array[47]);
    array[47] = vmaxf(array[45], array[47]);
    array[45] = tmp;
    tmp = vminf(array[48], array[50]);
    array[50] = vmaxf(array[48], array[50]);
    array[48] = tmp;
    tmp = vminf(array[49], array[51]);
    array[51] = vmaxf(array[49], array[51]);
    array[49] = tmp;
    tmp = vminf(array[52], array[54]);
    array[54] = vmaxf(array[52], array[54]);
    array[52] = tmp;
    tmp = vminf(array[53], array[55]);
    array[55] = vmaxf(array[53], array[55]);
    array[53] = tmp;
    tmp = vminf(array[56], array[58]);
    array[58] = vmaxf(array[56], array[58]);
    array[56] = tmp;
    tmp = vminf(array[57], array[59]);
    array[59] = vmaxf(array[57], array[59]);
    array[57] = tmp;
    tmp = vminf(array[60], array[62]);
    array[62] = vmaxf(array[60], array[62]);
    array[60] = tmp;
    tmp = vminf(array[61], array[63]);
    array[63] = vmaxf(array[61], array[63]);
    array[61] = tmp;
    tmp = vminf(array[64], array[66]);
    array[66] = vmaxf(array[64], array[66]);
    array[64] = tmp;
    tmp = vminf(array[65], array[67]);
    array[67] = vmaxf(array[65], array[67]);
    array[65] = tmp;
    tmp = vminf(array[68], array[70]);
    array[70] = vmaxf(array[68], array[70]);
    array[68] = tmp;
    tmp = vminf(array[69], array[71]);
    array[71] = vmaxf(array[69], array[71]);
    array[69] = tmp;
    tmp = vminf(array[72], array[74]);
    array[74] = vmaxf(array[72], array[74]);
    array[72] = tmp;
    tmp = vminf(array[73], array[75]);
    array[75] = vmaxf(array[73], array[75]);
    array[73] = tmp;
    tmp = vminf(array[76], array[78]);
    array[78] = vmaxf(array[76], array[78]);
    array[76] = tmp;
    tmp = vminf(array[77], array[79]);
    array[79] = vmaxf(array[77], array[79]);
    array[77] = tmp;
    tmp = vminf(array[2], array[64]);
    array[64] = vmaxf(array[2], array[64]);
    array[2] = tmp;
    tmp = vminf(array[3], array[65]);
    array[65] = vmaxf(array[3], array[65]);
    array[3] = tmp;
    tmp = vminf(array[6], array[68]);
    array[68] = vmaxf(array[6], array[68]);
    array[6] = tmp;
    tmp = vminf(array[7], array[69]);
    array[69] = vmaxf(array[7], array[69]);
    array[7] = tmp;
    tmp = vminf(array[10], array[72]);
    array[72] = vmaxf(array[10], array[72]);
    array[10] = tmp;
    tmp = vminf(array[11], array[73]);
    array[73] = vmaxf(array[11], array[73]);
    array[11] = tmp;
    tmp = vminf(array[14], array[76]);
    array[76] = vmaxf(array[14], array[76]);
    array[14] = tmp;
    tmp = vminf(array[15], array[77]);
    array[77] = vmaxf(array[15], array[77]);
    array[15] = tmp;
    tmp = vminf(array[18], array[80]);
    array[80] = vmaxf(array[18], array[80]);
    array[18] = tmp;
    tmp = vminf(array[2], array[32]);
    array[32] = vmaxf(array[2], array[32]);
    array[2] = tmp;
    tmp = vminf(array[3], array[33]);
    array[33] = vmaxf(array[3], array[33]);
    array[3] = tmp;
    tmp = vminf(array[6], array[36]);
    array[36] = vmaxf(array[6], array[36]);
    array[6] = tmp;
    tmp = vminf(array[7], array[37]);
    array[37] = vmaxf(array[7], array[37]);
    array[7] = tmp;
    tmp = vminf(array[10], array[40]);
    array[40] = vmaxf(array[10], array[40]);
    array[10] = tmp;
    tmp = vminf(array[11], array[41]);
    array[41] = vmaxf(array[11], array[41]);
    array[11] = tmp;
    tmp = vminf(array[14], array[44]);
    array[44] = vmaxf(array[14], array[44]);
    array[14] = tmp;
    tmp = vminf(array[15], array[45]);
    array[45] = vmaxf(array[15], array[45]);
    array[15] = tmp;
    tmp = vminf(array[18], array[48]);
    array[48] = vmaxf(array[18], array[48]);
    array[18] = tmp;
    tmp = vminf(array[19], array[49]);
    array[49] = vmaxf(array[19], array[49]);
    array[19] = tmp;
    tmp = vminf(array[22], array[52]);
    array[52] = vmaxf(array[22], array[52]);
    array[22] = tmp;
    tmp = vminf(array[23], array[53]);
    array[53] = vmaxf(array[23], array[53]);
    array[23] = tmp;
    tmp = vminf(array[26], array[56]);
    array[56] = vmaxf(array[26], array[56]);
    array[26] = tmp;
    tmp = vminf(array[27], array[57]);
    array[57] = vmaxf(array[27], array[57]);
    array[27] = tmp;
    tmp = vminf(array[30], array[60]);
    array[60] = vmaxf(array[30], array[60]);
    array[30] = tmp;
    tmp = vminf(array[31], array[61]);
    array[61] = vmaxf(array[31], array[61]);
    array[31] = tmp;
    tmp = vminf(array[34], array[64]);
    array[64] = vmaxf(array[34], array[64]);
    array[34] = tmp;
    tmp = vminf(array[35], array[65]);
    array[65] = vmaxf(array[35], array[65]);
    array[35] = tmp;
    tmp = vminf(array[38], array[68]);
    array[68] = vmaxf(array[38], array[68]);
    array[38] = tmp;
    tmp = vminf(array[39], array[69]);
    array[69] = vmaxf(array[39], array[69]);
    array[39] = tmp;
    tmp = vminf(array[42], array[72]);
    array[72] = vmaxf(array[42], array[72]);
    array[42] = tmp;
    tmp = vminf(array[43], array[73]);
    array[73] = vmaxf(array[43], array[73]);
    array[43] = tmp;
    tmp = vminf(array[46], array[76]);
    array[76] = vmaxf(array[46], array[76]);
    array[46] = tmp;
    tmp = vminf(array[47], array[77]);
    array[77] = vmaxf(array[47], array[77]);
    array[47] = tmp;
    tmp = vminf(array[50], array[80]);
    array[80] = vmaxf(array[50], array[80]);
    array[50] = tmp;
    tmp = vminf(array[2], array[16]);
    array[16] = vmaxf(array[2], array[16]);
    array[2] = tmp;
    tmp = vminf(array[3], array[17]);
    array[17] = vmaxf(array[3], array[17]);
    array[3] = tmp;
    tmp = vminf(array[6], array[20]);
    array[20] = vmaxf(array[6], array[20]);
    array[6] = tmp;
    tmp = vminf(array[7], array[21]);
    array[21] = vmaxf(array[7], array[21]);
    array[7] = tmp;
    tmp = vminf(array[10], array[24]);
    array[24] = vmaxf(array[10], array[24]);
    array[10] = tmp;
    tmp = vminf(array[11], array[25]);
    array[25] = vmaxf(array[11], array[25]);
    array[11] = tmp;
    tmp = vminf(array[14], array[28]);
    array[28] = vmaxf(array[14], array[28]);
    array[14] = tmp;
    tmp = vminf(array[15], array[29]);
    array[29] = vmaxf(array[15], array[29]);
    array[15] = tmp;
    tmp = vminf(array[18], array[32]);
    array[32] = vmaxf(array[18], array[32]);
    array[18] = tmp;
    tmp = vminf(array[19], array[33]);
    array[33] = vmaxf(array[19], array[33]);
    array[19] = tmp;
    tmp = vminf(array[22], array[36]);
    array[36] = vmaxf(array[22], array[36]);
    array[22] = tmp;
    tmp = vminf(array[23], array[37]);
    array[37] = vmaxf(array[23], array[37]);
    array[23] = tmp;
    tmp = vminf(array[26], array[40]);
    array[40] = vmaxf(array[26], array[40]);
    array[26] = tmp;
    tmp = vminf(array[27], array[41]);
    array[41] = vmaxf(array[27], array[41]);
    array[27] = tmp;
    tmp = vminf(array[30], array[44]);
    array[44] = vmaxf(array[30], array[44]);
    array[30] = tmp;
    tmp = vminf(array[31], array[45]);
    array[45] = vmaxf(array[31], array[45]);
    array[31] = tmp;
    tmp = vminf(array[34], array[48]);
    array[48] = vmaxf(array[34], array[48]);
    array[34] = tmp;
    tmp = vminf(array[35], array[49]);
    array[49] = vmaxf(array[35], array[49]);
    array[35] = tmp;
    tmp = vminf(array[38], array[52]);
    array[52] = vmaxf(array[38], array[52]);
    array[38] = tmp;
    tmp = vminf(array[39], array[53]);
    array[53] = vmaxf(array[39], array[53]);
    array[39] = tmp;
    tmp = vminf(array[42], array[56]);
    array[56] = vmaxf(array[42], array[56]);
    array[42] = tmp;
    tmp = vminf(array[43], array[57]);
    array[57] = vmaxf(array[43], array[57]);
    array[43] = tmp;
    tmp = vminf(array[46], array[60]);
    array[60] = vmaxf(array[46], array[60]);
    array[46] = tmp;
    tmp = vminf(array[47], array[61]);
    array[61] = vmaxf(array[47], array[61]);
    array[47] = tmp;
    tmp = vminf(array[50], array[64]);
    array[64] = vmaxf(array[50], array[64]);
    array[50] = tmp;
    tmp = vminf(array[51], array[65]);
    array[65] = vmaxf(array[51], array[65]);
    array[51] = tmp;
    tmp = vminf(array[54], array[68]);
    array[68] = vmaxf(array[54], array[68]);
    array[54] = tmp;
    tmp = vminf(array[55], array[69]);
    array[69] = vmaxf(array[55], array[69]);
    array[55] = tmp;
    tmp = vminf(array[58], array[72]);
    array[72] = vmaxf(array[58], array[72]);
    array[58] = tmp;
    tmp = vminf(array[59], array[73]);
    array[73] = vmaxf(array[59], array[73]);
    array[59] = tmp;
    tmp = vminf(array[62], array[76]);
    array[76] = vmaxf(array[62], array[76]);
    array[62] = tmp;
    tmp = vminf(array[63], array[77]);
    array[77] = vmaxf(array[63], array[77]);
    array[63] = tmp;
    tmp = vminf(array[66], array[80]);
    array[80] = vmaxf(array[66], array[80]);
    array[66] = tmp;
    tmp = vminf(array[2], array[8]);
    array[8] = vmaxf(array[2], array[8]);
    array[2] = tmp;
    tmp = vminf(array[3], array[9]);
    array[9] = vmaxf(array[3], array[9]);
    array[3] = tmp;
    tmp = vminf(array[6], array[12]);
    array[12] = vmaxf(array[6], array[12]);
    array[6] = tmp;
    tmp = vminf(array[7], array[13]);
    array[13] = vmaxf(array[7], array[13]);
    array[7] = tmp;
    tmp = vminf(array[10], array[16]);
    array[16] = vmaxf(array[10], array[16]);
    array[10] = tmp;
    tmp = vminf(array[11], array[17]);
    array[17] = vmaxf(array[11], array[17]);
    array[11] = tmp;
    tmp = vminf(array[14], array[20]);
    array[20] = vmaxf(array[14], array[20]);
    array[14] = tmp;
    tmp = vminf(array[15], array[21]);
    array[21] = vmaxf(array[15], array[21]);
    array[15] = tmp;
    tmp = vminf(array[18], array[24]);
    array[24] = vmaxf(array[18], array[24]);
    array[18] = tmp;
    tmp = vminf(array[19], array[25]);
    array[25] = vmaxf(array[19], array[25]);
    array[19] = tmp;
    tmp = vminf(array[22], array[28]);
    array[28] = vmaxf(array[22], array[28]);
    array[22] = tmp;
    tmp = vminf(array[23], array[29]);
    array[29] = vmaxf(array[23], array[29]);
    array[23] = tmp;
    tmp = vminf(array[26], array[32]);
    array[32] = vmaxf(array[26], array[32]);
    array[26] = tmp;
    tmp = vminf(array[27], array[33]);
    array[33] = vmaxf(array[27], array[33]);
    array[27] = tmp;
    tmp = vminf(array[30], array[36]);
    array[36] = vmaxf(array[30], array[36]);
    array[30] = tmp;
    tmp = vminf(array[31], array[37]);
    array[37] = vmaxf(array[31], array[37]);
    array[31] = tmp;
    tmp = vminf(array[34], array[40]);
    array[40] = vmaxf(array[34], array[40]);
    array[34] = tmp;
    tmp = vminf(array[35], array[41]);
    array[41] = vmaxf(array[35], array[41]);
    array[35] = tmp;
    tmp = vminf(array[38], array[44]);
    array[44] = vmaxf(array[38], array[44]);
    array[38] = tmp;
    tmp = vminf(array[39], array[45]);
    array[45] = vmaxf(array[39], array[45]);
    array[39] = tmp;
    tmp = vminf(array[42], array[48]);
    array[48] = vmaxf(array[42], array[48]);
    array[42] = tmp;
    tmp = vminf(array[43], array[49]);
    array[49] = vmaxf(array[43], array[49]);
    array[43] = tmp;
    tmp = vminf(array[46], array[52]);
    array[52] = vmaxf(array[46], array[52]);
    array[46] = tmp;
    tmp = vminf(array[47], array[53]);
    array[53] = vmaxf(array[47], array[53]);
    array[47] = tmp;
    tmp = vminf(array[50], array[56]);
    array[56] = vmaxf(array[50], array[56]);
    array[50] = tmp;
    tmp = vminf(array[51], array[57]);
    array[57] = vmaxf(array[51], array[57]);
    array[51] = tmp;
    tmp = vminf(array[54], array[60]);
    array[60] = vmaxf(array[54], array[60]);
    array[54] = tmp;
    tmp = vminf(array[55], array[61]);
    array[61] = vmaxf(array[55], array[61]);
    array[55] = tmp;
    tmp = vminf(array[58], array[64]);
    array[64] = vmaxf(array[58], array[64]);
    array[58] = tmp;
    tmp = vminf(array[59], array[65]);
    array[65] = vmaxf(array[59], array[65]);
    array[59] = tmp;
    tmp = vminf(array[62], array[68]);
    array[68] = vmaxf(array[62], array[68]);
    array[62] = tmp;
    tmp = vminf(array[63], array[69]);
    array[69] = vmaxf(array[63], array[69]);
    array[63] = tmp;
    tmp = vminf(array[66], array[72]);
    array[72] = vmaxf(array[66], array[72]);
    array[66] = tmp;
    tmp = vminf(array[67], array[73]);
    array[73] = vmaxf(array[67], array[73]);
    array[67] = tmp;
    tmp = vminf(array[70], array[76]);
    array[76] = vmaxf(array[70], array[76]);
    array[70] = tmp;
    tmp = vminf(array[71], array[77]);
    array[77] = vmaxf(array[71], array[77]);
    array[71] = tmp;
    tmp = vminf(array[74], array[80]);
    array[80] = vmaxf(array[74], array[80]);
    array[74] = tmp;
    tmp = vminf(array[2], array[4]);
    array[4] = vmaxf(array[2], array[4]);
    array[2] = tmp;
    tmp = vminf(array[3], array[5]);
    array[5] = vmaxf(array[3], array[5]);
    array[3] = tmp;
    tmp = vminf(array[6], array[8]);
    array[8] = vmaxf(array[6], array[8]);
    array[6] = tmp;
    tmp = vminf(array[7], array[9]);
    array[9] = vmaxf(array[7], array[9]);
    array[7] = tmp;
    tmp = vminf(array[10], array[12]);
    array[12] = vmaxf(array[10], array[12]);
    array[10] = tmp;
    tmp = vminf(array[11], array[13]);
    array[13] = vmaxf(array[11], array[13]);
    array[11] = tmp;
    tmp = vminf(array[14], array[16]);
    array[16] = vmaxf(array[14], array[16]);
    array[14] = tmp;
    tmp = vminf(array[15], array[17]);
    array[17] = vmaxf(array[15], array[17]);
    array[15] = tmp;
    tmp = vminf(array[18], array[20]);
    array[20] = vmaxf(array[18], array[20]);
    array[18] = tmp;
    tmp = vminf(array[19], array[21]);
    array[21] = vmaxf(array[19], array[21]);
    array[19] = tmp;
    tmp = vminf(array[22], array[24]);
    array[24] = vmaxf(array[22], array[24]);
    array[22] = tmp;
    tmp = vminf(array[23], array[25]);
    array[25] = vmaxf(array[23], array[25]);
    array[23] = tmp;
    tmp = vminf(array[26], array[28]);
    array[28] = vmaxf(array[26], array[28]);
    array[26] = tmp;
    tmp = vminf(array[27], array[29]);
    array[29] = vmaxf(array[27], array[29]);
    array[27] = tmp;
    tmp = vminf(array[30], array[32]);
    array[32] = vmaxf(array[30], array[32]);
    array[30] = tmp;
    tmp = vminf(array[31], array[33]);
    array[33] = vmaxf(array[31], array[33]);
    array[31] = tmp;
    tmp = vminf(array[34], array[36]);
    array[36] = vmaxf(array[34], array[36]);
    array[34] = tmp;
    tmp = vminf(array[35], array[37]);
    array[37] = vmaxf(array[35], array[37]);
    array[35] = tmp;
    tmp = vminf(array[38], array[40]);
    array[40] = vmaxf(array[38], array[40]);
    array[38] = tmp;
    tmp = vminf(array[39], array[41]);
    array[41] = vmaxf(array[39], array[41]);
    array[39] = tmp;
    tmp = vminf(array[42], array[44]);
    array[44] = vmaxf(array[42], array[44]);
    array[42] = tmp;
    tmp = vminf(array[43], array[45]);
    array[45] = vmaxf(array[43], array[45]);
    array[43] = tmp;
    tmp = vminf(array[46], array[48]);
    array[48] = vmaxf(array[46], array[48]);
    array[46] = tmp;
    tmp = vminf(array[47], array[49]);
    array[49] = vmaxf(array[47], array[49]);
    array[47] = tmp;
    tmp = vminf(array[50], array[52]);
    array[52] = vmaxf(array[50], array[52]);
    array[50] = tmp;
    tmp = vminf(array[51], array[53]);
    array[53] = vmaxf(array[51], array[53]);
    array[51] = tmp;
    tmp = vminf(array[54], array[56]);
    array[56] = vmaxf(array[54], array[56]);
    array[54] = tmp;
    tmp = vminf(array[55], array[57]);
    array[57] = vmaxf(array[55], array[57]);
    array[55] = tmp;
    tmp = vminf(array[58], array[60]);
    array[60] = vmaxf(array[58], array[60]);
    array[58] = tmp;
    tmp = vminf(array[59], array[61]);
    array[61] = vmaxf(array[59], array[61]);
    array[59] = tmp;
    tmp = vminf(array[62], array[64]);
    array[64] = vmaxf(array[62], array[64]);
    array[62] = tmp;
    tmp = vminf(array[63], array[65]);
    array[65] = vmaxf(array[63], array[65]);
    array[63] = tmp;
    tmp = vminf(array[66], array[68]);
    array[68] = vmaxf(array[66], array[68]);
    array[66] = tmp;
    tmp = vminf(array[67], array[69]);
    array[69] = vmaxf(array[67], array[69]);
    array[67] = tmp;
    tmp = vminf(array[70], array[72]);
    array[72] = vmaxf(array[70], array[72]);
    array[70] = tmp;
    tmp = vminf(array[71], array[73]);
    array[73] = vmaxf(array[71], array[73]);
    array[71] = tmp;
    tmp = vminf(array[74], array[76]);
    array[76] = vmaxf(array[74], array[76]);
    array[74] = tmp;
    tmp = vminf(array[75], array[77]);
    array[77] = vmaxf(array[75], array[77]);
    array[75] = tmp;
    tmp = vminf(array[78], array[80]);
    array[80] = vmaxf(array[78], array[80]);
    array[78] = tmp;
    array[1] = vmaxf(array[0], array[1]);
    array[3] = vmaxf(array[2], array[3]);
    array[5] = vmaxf(array[4], array[5]);
    array[7] = vmaxf(array[6], array[7]);
    array[9] = vmaxf(array[8], array[9]);
    array[11] = vmaxf(array[10], array[11]);
    array[13] = vmaxf(array[12], array[13]);
    array[15] = vmaxf(array[14], array[15]);
    array[17] = vmaxf(array[16], array[17]);
    array[19] = vmaxf(array[18], array[19]);
    array[21] = vmaxf(array[20], array[21]);
    array[23] = vmaxf(array[22], array[23]);
    array[25] = vmaxf(array[24], array[25]);
    array[27] = vmaxf(array[26], array[27]);
    array[29] = vmaxf(array[28], array[29]);
    array[31] = vmaxf(array[30], array[31]);
    array[33] = vmaxf(array[32], array[33]);
    array[35] = vmaxf(array[34], array[35]);
    array[37] = vmaxf(array[36], array[37]);
    array[39] = vmaxf(array[38], array[39]);
    array[40] = vminf(array[40], array[41]);
    array[42] = vminf(array[42], array[43]);
    array[44] = vminf(array[44], array[45]);
    array[46] = vminf(array[46], array[47]);
    array[48] = vminf(array[48], array[49]);
    array[50] = vminf(array[50], array[51]);
    array[52] = vminf(array[52], array[53]);
    array[54] = vminf(array[54], array[55]);
    array[56] = vminf(array[56], array[57]);
    array[58] = vminf(array[58], array[59]);
    array[60] = vminf(array[60], array[61]);
    array[62] = vminf(array[62], array[63]);
    array[64] = vminf(array[64], array[65]);
    array[66] = vminf(array[66], array[67]);
    array[68] = vminf(array[68], array[69]);
    array[70] = vminf(array[70], array[71]);
    array[72] = vminf(array[72], array[73]);
    array[74] = vminf(array[74], array[75]);
    array[76] = vminf(array[76], array[77]);
    array[78] = vminf(array[78], array[79]);
    array[64] = vmaxf(array[1], array[64]);
    array[66] = vmaxf(array[3], array[66]);
    array[68] = vmaxf(array[5], array[68]);
    array[70] = vmaxf(array[7], array[70]);
    array[9] = vminf(array[9], array[72]);
    array[11] = vminf(array[11], array[74]);
    array[13] = vminf(array[13], array[76]);
    array[15] = vminf(array[15], array[78]);
    array[17] = vminf(array[17], array[80]);
    array[40] = vmaxf(array[9], array[40]);
    array[42] = vmaxf(array[11], array[42]);
    array[44] = vmaxf(array[13], array[44]);
    array[46] = vmaxf(array[15], array[46]);
    array[48] = vmaxf(array[17], array[48]);
    array[50] = vmaxf(array[19], array[50]);
    array[52] = vmaxf(array[21], array[52]);
    array[54] = vmaxf(array[23], array[54]);
    array[25] = vminf(array[25], array[56]);
    array[27] = vminf(array[27], array[58]);
    array[29] = vminf(array[29], array[60]);
    array[31] = vminf(array[31], array[62]);
    array[33] = vminf(array[33], array[64]);
    array[35] = vminf(array[35], array[66]);
    array[37] = vminf(array[37], array[68]);
    array[39] = vminf(array[39], array[70]);
    array[40] = vmaxf(array[25], array[40]);
    array[42] = vmaxf(array[27], array[42]);
    array[44] = vmaxf(array[29], array[44]);
    array[46] = vmaxf(array[31], array[46]);
    array[33] = vminf(array[33], array[48]);
    array[35] = vminf(array[35], array[50]);
    array[37] = vminf(array[37], array[52]);
    array[39] = vminf(array[39], array[54]);
    array[40] = vmaxf(array[33], array[40]);
    array[42] = vmaxf(array[35], array[42]);
    array[37] = vminf(array[37], array[44]);
    array[39] = vminf(array[39], array[46]);
    array[40] = vmaxf(array[37], array[40]);
    array[39] = vminf(array[39], array[42]);
    return vmaxf(array[39], array[40]);
}
#endif

template<typename T, typename... ARGS>
inline T median(T arg, ARGS... args)
{
    return median(std::array<T, sizeof...(args) + 1>{std::move(arg), std::move(args)...});
}

template<typename T>
inline std::array<T, 4> middle4of6(const std::array<T, 6>& array)
{
    std::array<T, 4> res;

    res[0] = std::min(array[1], array[2]);
    res[1] = std::max(array[1], array[2]);
    T left = std::min(array[0], res[1]);
    res[1] = std::max(array[0], res[1]);
    T tmp = std::min(left, res[0]);
    res[0] = std::max(left, res[0]);
    left = tmp;
    res[3] = std::min(array[4], array[5]);
    T right = std::max(array[4], array[5]);
    res[2] = std::min(array[3], right);
    right = std::max(array[3], right);
    tmp = std::min(res[2], res[3]);
    res[3] = std::max(res[2], res[3]);
    res[2] = std::max(left, tmp);
    res[1] = std::min(res[1], right);

    return res;
}

#ifdef __SSE2__
template<>
inline std::array<vfloat, 4> middle4of6(const std::array<vfloat, 6>& array)
{
    std::array<vfloat, 4> res;

    res[0] = vminf(array[1], array[2]);
    res[1] = vmaxf(array[1], array[2]);
    vfloat left = vminf(array[0], res[1]);
    res[1] = vmaxf(array[0], res[1]);
    vfloat tmp = vminf(left, res[0]);
    res[0] = vmaxf(left, res[0]);
    left = tmp;
    res[3] = vminf(array[4], array[5]);
    vfloat right = vmaxf(array[4], array[5]);
    res[2] = vminf(array[3], right);
    right = vmaxf(array[3], right);
    tmp = vminf(res[2], res[3]);
    res[3] = vmaxf(res[2], res[3]);
    res[2] = vmaxf(left, tmp);
    res[1] = vminf(res[1], right);

    return res;
}
#endif

template<typename T>
inline std::array<T, 4> middle4of6(T arg0, T arg1, T arg2, T arg3, T arg4, T arg5)
{
    return middle4of6(std::array<T, 6>{std::move(arg0), std::move(arg1), std::move(arg2), std::move(arg3), std::move(arg4), std::move(arg5)});
}

/*
 *  This file is part of RawTherapee.
 *
 *  Copyright (c) 2004-2010 Gabor Horvath <hgabor@rawtherapee.com>
 *
 *  RawTherapee is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  RawTherapee is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with RawTherapee.  If not, see <https://www.gnu.org/licenses/>.
 *
 *  Author: reine
 */
#pragma once

#include <iostream>
#include <string>
/*
 *  This file is part of RawTherapee.
 *
 *  Copyright (c) 2004-2010 Gabor Horvath <hgabor@rawtherapee.com>
 *
 *  RawTherapee is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  RawTherapee is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with RawTherapee.  If not, see <http://www.gnu.org/licenses/>.
 */
#ifndef _MYTIME_
#define _MYTIME_

#ifdef WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#elif defined __APPLE__
#include <sys/time.h>
#else
#include <ctime>
#endif

class MyTime
{

public:
#ifndef WIN32
    timespec t;
#else
    LONGLONG t;
    LONGLONG baseFrequency;
    MyTime()
    {
        LARGE_INTEGER ulf;
        QueryPerformanceFrequency(&ulf);
        baseFrequency = ulf.QuadPart;
        QueryPerformanceCounter(&ulf);
        t = ulf.QuadPart;
    }
#endif

    void set ()
    {
#ifdef WIN32
        LARGE_INTEGER ulf;
        QueryPerformanceCounter(&ulf);
        t = ulf.QuadPart;
#elif defined __APPLE__
        struct timeval tv;
        gettimeofday(&tv, NULL);
        t.tv_sec = tv.tv_sec;
        t.tv_nsec = tv.tv_usec * 1000;
#else
        clock_gettime (CLOCK_REALTIME, &t);
#endif
    }

    int etime (MyTime a)
    {
#ifndef WIN32
        return (t.tv_sec - a.t.tv_sec) * 1000000 + (t.tv_nsec - a.t.tv_nsec) / 1000;
#else
        return (t - a.t) * 1000 / (baseFrequency / 1000);
#endif
    }
};


#endif


#ifdef VERBOSE
    #define BENCHFUN StopWatch StopFun(__func__);
    #define BENCHFUNMICRO StopWatch StopFun(__func__, true);
#else
    #define BENCHFUN
    #define BENCHFUNMICRO
#endif

class StopWatch
{
public:

    explicit StopWatch(const char* msg, bool microSeconds = false) : message(msg), unit(microSeconds ? " us" : " ms"), divisor(microSeconds ? 1 : 1000)
    {
        start();
        stopped = false;
    }
    ~StopWatch()
    {
        if (!stopped) {
            stop();
        }
    }
    void start()
    {
        startTime.set();
    }
    void stop()
    {
        stopTime.set();
        const long elapsedTime = stopTime.etime(startTime) / divisor;
        std::cout << message << " took " << elapsedTime << unit << std::endl;
        stopped = true;
    }

private:
    MyTime startTime;
    MyTime stopTime;
    const std::string message;
    const std::string unit;
    const int divisor;
    bool stopped;
};


using namespace librtprocess;

rpError amaze_demosaic(int raw_width, int raw_height, int winx, int winy, int winw, int winh, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2], const std::function<bool(double)> &setProgCancel, double initGain, int border, float inputScale, float outputScale, std::size_t chunkSize, bool measure)
{
    BENCHFUN
    std::unique_ptr<StopWatch> stop;

    if (measure) {
        std::cout << "Demosaicing " << winw << "x" << winh << " image using AMaZE with " << chunkSize << " Tiles per Thread" << std::endl;
        stop.reset(new StopWatch("amaze demosaic"));
    }

    if (!validateBayerCfa(3, cfarray)) {
        return RP_WRONG_CFA;
    }
    rpError rc = RP_NO_ERROR;

    double progress = 0.0;
    setProgCancel(progress);

    const int width = winw, height = winh;
    const float clip_pt = 1.0 / initGain;
    const float clip_pt8 = 0.8 / initGain;

// this allows to pass AMAZETS to the code. On some machines larger AMAZETS is faster
// If AMAZETS is undefined it will be set to 160, which is the fastest on modern x86/64 machines
#ifndef AMAZETS
#define AMAZETS 160
#endif
    // Tile size; the image is processed in square tiles to lower memory requirements and facilitate multi-threading
    // We assure that Tile size is a multiple of 32 in the range [96;992]
    constexpr int ts = (AMAZETS & 992) < 96 ? 96 : (AMAZETS & 992);
    constexpr int tsh = ts / 2; // half of Tile size
 
    //offset of R pixel within a Bayer quartet
    int ex, ey;

    //determine GRBG coset; (ey,ex) is the offset of the R subarray
    if (fc(cfarray, 0, 0) == 1) { //first pixel is G
        if (fc(cfarray, 0, 1) == 0) {
            ey = 0;
            ex = 1;
        } else {
            ey = 1;
            ex = 0;
        }
    } else {//first pixel is R or B
        if (fc(cfarray, 0, 0) == 0) {
            ey = 0;
            ex = 0;
        } else {
            ey = 1;
            ex = 1;
        }
    }

    //shifts of pointer value to access pixels in vertical and diagonal directions
    constexpr int v1 = ts, v2 = 2 * ts, v3 = 3 * ts, p1 = -ts + 1, p2 = -2 * ts + 2, p3 = -3 * ts + 3, m1 = ts + 1, m2 = 2 * ts + 2, m3 = 3 * ts + 3;

    //tolerance to avoid dividing by zero
    constexpr float eps = 1e-5, epssq = 1e-10;       //tolerance to avoid dividing by zero

    //adaptive ratios threshold
    constexpr float arthresh = 0.75;

    //gaussian on 5x5 quincunx, sigma=1.2
    constexpr float gaussodd[4] = {0.14659727707323927f, 0.103592713382435f, 0.0732036125103057f, 0.0365543548389495f};
    //nyquist texture test threshold
    constexpr float nyqthresh = 0.5;
    //gaussian on 5x5, sigma=1.2, multiplied with nyqthresh to save some time later in loop
    // Is this really sigma=1.2????, seems more like sigma = 1.672
    constexpr float gaussgrad[6] = {nyqthresh * 0.07384411893421103f, nyqthresh * 0.06207511968171489f, nyqthresh * 0.0521818194747806f,
                                    nyqthresh * 0.03687419286733595f, nyqthresh * 0.03099732204057846f, nyqthresh * 0.018413194161458882f
                                   };
    //gaussian on 5x5 alt quincunx, sigma=1.5
    constexpr float gausseven[2] = {0.13719494435797422f, 0.05640252782101291f};
    //gaussian on quincunx grid
    constexpr float gquinc[4] = {0.169917f, 0.108947f, 0.069855f, 0.0287182f};

    typedef struct {
        float h;
        float v;
    } s_hv;

#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        int progresscounter = 0;

        constexpr int cldf = 2; // factor to multiply cache line distance. 1 = 64 bytes, 2 = 128 bytes ...
        // assign working space
        char *buffer = (char *) calloc(14 * sizeof(float) * ts * ts + sizeof(char) * ts * tsh + 18 * cldf * 64 + 63, 1);
#ifdef _OPENMP
        #pragma omp critical
#endif
        {
            if (!buffer) {
                rc = RP_MEMORY_ERROR;
            }
        }
#ifdef _OPENMP
        #pragma omp barrier
#endif
        if (!rc) {
            // aligned to 64 byte boundary
            float *data = (float*)((uintptr_t(buffer) + uintptr_t(63)) / 64 * 64);

            // green values
            float *rgbgreen         = data;
            // sum of square of horizontal gradient and square of vertical gradient
            float *delhvsqsum       = rgbgreen + ts * ts + cldf * 16;
            // gradient based directional weights for interpolation
            float *dirwts0          = delhvsqsum + ts * ts + cldf * 16;
            float *dirwts1          = dirwts0 + ts * ts + cldf * 16;
            // vertically interpolated colour differences G-R, G-B
            float *vcd              = dirwts1 + ts * ts + cldf * 16;
            // horizontally interpolated colour differences
            float *hcd              = vcd + ts * ts + cldf * 16;
            // alternative vertical interpolation
            float *vcdalt           = hcd + ts * ts + cldf * 16;
            // alternative horizontal interpolation
            float *hcdalt           = vcdalt + ts * ts + cldf * 16;
            // square of average colour difference
            float *cddiffsq         = hcdalt + ts * ts + cldf * 16;
            // weight to give horizontal vs vertical interpolation
            float *hvwt             = cddiffsq + ts * ts + 2 * cldf * 16;
            // final interpolated colour difference
            float (*Dgrb)[ts * tsh] = (float (*)[ts * tsh]) vcdalt; // there is no overlap in buffer usage => share
            // gradient in plus (NE/SW) direction
            float *delp             = cddiffsq; // there is no overlap in buffer usage => share
            // gradient in minus (NW/SE) direction
            float *delm             = delp + ts * tsh + cldf * 16;
            // diagonal interpolation of R+B
            float *rbint            = delm; // there is no overlap in buffer usage => share
            // difference between up/down interpolations of G
            float *dgintv           = hvwt + ts * tsh + cldf * 16;
            // difference between left/right interpolations of G
            float *dginth           = dgintv + ts * ts + cldf * 16;
            // horizontal and vertical curvature of interpolated G (used to refine interpolation in Nyquist texture regions)
            s_hv  *Dgrb2            = (s_hv  (*)) dgintv; // there is no overlap in buffer usage => share
            // square of diagonal colour differences
            float *Dgrbsq1m         = dginth + ts * ts + cldf * 16;
            float *Dgrbsq1p         = Dgrbsq1m + ts * tsh + cldf * 16;
            // tile raw data
            float *cfa              = Dgrbsq1p + ts * tsh + cldf * 16;
            // relative weight for combining plus and minus diagonal interpolations
            float *pmwt             = delhvsqsum;  // there is no overlap in buffer usage => share
            // interpolated colour difference R-B in minus and plus direction
            float *rbm              = vcd;  // there is no overlap in buffer usage => share
            float *rbp              = rbm + ts * tsh + cldf * 16;
            // nyquist texture flags 1=nyquist, 0=not nyquist
            unsigned char *nyquist  = (unsigned char (*)) (cfa + ts * ts + cldf * 16);            // 1
            unsigned char *nyquist2 = (unsigned char (*)) cddiffsq;
            float *nyqutest = (float(*)) (nyquist + sizeof(unsigned char) * ts * tsh + cldf * 64);                // 1

            // Main algorithm: Tile loop
            // use collapse(2) to collapse the 2 loops to one large loop, so there is better scaling
#ifdef _OPENMP
            #pragma omp for schedule(dynamic, chunkSize) collapse(2) nowait
#endif

            for (int top = winy - 16; top < winy + height; top += ts - 32) {
                for (int left = winx - 16; left < winx + width; left += ts - 32) {
                    memset(&nyquist[3 * tsh], 0, sizeof(unsigned char) * (ts - 6) * tsh);
                    //location of tile bottom edge
                    int bottom = min(top + ts, winy + height + 16);
                    //location of tile right edge
                    int right  = min(left + ts, winx + width + 16);
                    //tile width  (=ts except for right edge of image)
                    int rr1 = bottom - top;
                    //tile height (=ts except for bottom edge of image)
                    int cc1 = right - left;
                    // bookkeeping for borders
                    // min and max row/column in the tile
                    int rrmin = top < 0 ? 16 : 0;
                    int ccmin = left < 0 ? 16 : 0;
                    //int rrmax = bottom > (winy + height) ? winy + height - top : rr1;
                    int rrmax = bottom > (raw_height) ? winy + height - top : rr1;
                    //int ccmax = right > (winx + width) ? winx + width - left : cc1;
                    int ccmax = right > (raw_width) ? winx + width - left : cc1;

                    // rgb from input CFA data
                    // rgb values should be floating point number between 0 and 1
                    // after white balance multipliers are applied
                    // a 16 pixel border is added to each side of the image

                    // begin of tile initialization
#ifdef __SSE2__
                    vfloat cinScalev = F2V( inputScale );

                    //fill upper border
                    if (rrmin > 0) {
                        for (int rr = 0; rr < 16; rr++) {
                            int row = 32 - rr + top;

                            for (int cc = ccmin; cc < ccmax; cc += 4) {
                                int indx1 = rr * ts + cc;
                                vfloat tempv = LVFU(rawData[row][cc + left]) / cinScalev;
                                STVF(cfa[indx1], tempv);
                                STVF(rgbgreen[indx1], tempv );
                            }
                        }
                    }

                    // fill inner part
                    for (int rr = rrmin; rr < rrmax; rr++) {
                        int row = rr + top;
                        int cc = ccmin;
                        for (; cc < ccmax - 3; cc += 4) {
                            int indx1 = rr * ts + cc;
                            vfloat tempv = LVFU(rawData[row][cc + left]) / cinScalev;
                            STVF(cfa[indx1], tempv );
                            STVF(rgbgreen[indx1], tempv );
                        }
                        for (; cc < ccmax; ++cc) {
                            int indx1 = rr * ts + cc;
                            float temp = rawData[row][cc + left] / inputScale;
                            cfa[indx1] = temp;
                            rgbgreen[indx1] = temp;
                        }
                    }

                    //fill lower border
                    if (rrmax < rr1) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = ccmin; cc < ccmax; cc += 4) {
                                int indx1 = (rrmax + rr) * ts + cc;
                                vfloat tempv = LVFU(rawData[(winy + height - rr - 2)][left + cc]) / cinScalev;
                                STVF(cfa[indx1], tempv );
                                STVF(rgbgreen[indx1], tempv );
                            }
                    }

#else

                    //fill upper border
                    if (rrmin > 0) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = ccmin, row = 32 - rr + top; cc < ccmax; cc++) {
                                cfa[rr * ts + cc] = (rawData[row][cc + left]) / inputScale;
                                rgbgreen[rr * ts + cc] = cfa[rr * ts + cc];
                            }
                    }

                    // fill inner part
                    for (int rr = rrmin; rr < rrmax; rr++) {
                        int row = rr + top;

                        for (int cc = ccmin; cc < ccmax; cc++) {
                            int indx1 = rr * ts + cc;
                            cfa[indx1] = (rawData[row][cc + left]) / inputScale;
                            rgbgreen[indx1] = cfa[indx1];
                        }
                    }

                    //fill lower border
                    if (rrmax < rr1) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = ccmin; cc < ccmax; cc++) {
                                cfa[(rrmax + rr)*ts + cc] = (rawData[(winy + height - rr - 2)][left + cc]) / inputScale;
                                rgbgreen[(rrmax + rr)*ts + cc] = cfa[(rrmax + rr) * ts + cc];
                            }
                    }

#endif

                    //fill left border
                    if (ccmin > 0) {
                        for (int rr = rrmin; rr < rrmax; rr++)
                            for (int cc = 0, row = rr + top; cc < 16; cc++) {
                                cfa[rr * ts + cc] = (rawData[row][32 - cc + left]) / inputScale;
                                rgbgreen[rr * ts + cc] = cfa[rr * ts + cc];
                            }
                    }

                    //fill right border
                    if (ccmax < cc1) {
                        for (int rr = rrmin; rr < rrmax; rr++)
                            for (int cc = 0; cc < 16; cc++) {
                                cfa[rr * ts + ccmax + cc] = (rawData[(top + rr)][(winx + width - cc - 2)]) / inputScale;
                                rgbgreen[rr * ts + ccmax + cc] = cfa[rr * ts + ccmax + cc];
                            }
                    }

                    //also, fill the image corners
                    if (rrmin > 0 && ccmin > 0) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = 0; cc < 16; cc++) {
                                cfa[(rr)*ts + cc] = (rawData[winy + 32 - rr][winx + 32 - cc]) / inputScale;
                                rgbgreen[(rr)*ts + cc] = cfa[(rr) * ts + cc];
                            }
                    }

                    if (rrmax < rr1 && ccmax < cc1) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = 0; cc < 16; cc++) {
                                cfa[(rrmax + rr)*ts + ccmax + cc] = (rawData[(winy + height - rr - 2)][(winx + width - cc - 2)]) / inputScale;
                                rgbgreen[(rrmax + rr)*ts + ccmax + cc] = cfa[(rrmax + rr) * ts + ccmax + cc];
                            }
                    }

                    if (rrmin > 0 && ccmax < cc1) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = 0; cc < 16; cc++) {
                                cfa[(rr)*ts + ccmax + cc] = (rawData[(winy + 32 - rr)][(winx + width - cc - 2)]) / inputScale;
                                rgbgreen[(rr)*ts + ccmax + cc] = cfa[(rr) * ts + ccmax + cc];
                            }
                    }

                    if (rrmax < rr1 && ccmin > 0) {
                        for (int rr = 0; rr < 16; rr++)
                            for (int cc = 0; cc < 16; cc++) {
                                cfa[(rrmax + rr)*ts + cc] = (rawData[(winy + height - rr - 2)][(winx + 32 - cc)]) / inputScale;
                                rgbgreen[(rrmax + rr)*ts + cc] = cfa[(rrmax + rr) * ts + cc];
                            }
                    }

                    // end of tile initialization

                    // horizontal and vertical gradients
#ifdef __SSE2__
                    vfloat epsv = F2V( eps );

                    for (int rr = 2; rr < rr1 - 2; rr++) {
                        for (int indx = rr * ts; indx < rr * ts + cc1; indx += 4) {
                            vfloat delhv = vabsf( LVFU( cfa[indx + 1] ) -  LVFU( cfa[indx - 1] ) );
                            vfloat delvv = vabsf( LVF( cfa[indx + v1] ) -  LVF( cfa[indx - v1] ) );
                            STVF(dirwts1[indx], epsv + vabsf( LVFU( cfa[indx + 2] ) - LVF( cfa[indx] )) + vabsf( LVF( cfa[indx] ) - LVFU( cfa[indx - 2] )) + delhv );
                            STVF(dirwts0[indx], epsv + vabsf( LVF( cfa[indx + v2] ) - LVF( cfa[indx] )) + vabsf( LVF( cfa[indx] ) - LVF( cfa[indx - v2] )) + delvv );
                            STVF(delhvsqsum[indx], SQRV(delhv) + SQRV(delvv));
                        }
                    }

#else

                    for (int rr = 2; rr < rr1 - 2; rr++)
                        for (int cc = 2, indx = (rr) * ts + cc; cc < cc1 - 2; cc++, indx++) {
                            float delh = fabsf(cfa[indx + 1] - cfa[indx - 1]);
                            float delv = fabsf(cfa[indx + v1] - cfa[indx - v1]);
                            dirwts0[indx] = eps + fabsf(cfa[indx + v2] - cfa[indx]) + fabsf(cfa[indx] - cfa[indx - v2]) + delv;
                            dirwts1[indx] = eps + fabsf(cfa[indx + 2] - cfa[indx]) + fabsf(cfa[indx] - cfa[indx - 2]) + delh;
                            delhvsqsum[indx] = SQR(delh) + SQR(delv);
                        }

#endif

                    //interpolate vertical and horizontal colour differences
#ifdef __SSE2__
                    vfloat sgnv;

                    if( !(fc(cfarray, 4, 4) & 1) ) {
                        sgnv = _mm_set_ps( 1.f, -1.f, 1.f, -1.f );
                    } else {
                        sgnv = _mm_set_ps( -1.f, 1.f, -1.f, 1.f );
                    }

                    vfloat zd5v = F2V( 0.5f );
                    vfloat onev = F2V( 1.f );
                    vfloat arthreshv = F2V( arthresh );
                    vfloat clip_pt8v = F2V( clip_pt8 );

                    for (int rr = 4; rr < rr1 - 4; rr++) {
                        sgnv = -sgnv;

                        for (int indx = rr * ts + 4; indx < rr * ts + cc1 - 7; indx += 4) {
                            //colour ratios in each cardinal direction
                            vfloat cfav = LVF(cfa[indx]);
                            vfloat cruv = LVF(cfa[indx - v1]) * (LVF(dirwts0[indx - v2]) + LVF(dirwts0[indx])) / (LVF(dirwts0[indx - v2]) * (epsv + cfav) + LVF(dirwts0[indx]) * (epsv + LVF(cfa[indx - v2])));
                            vfloat crdv = LVF(cfa[indx + v1]) * (LVF(dirwts0[indx + v2]) + LVF(dirwts0[indx])) / (LVF(dirwts0[indx + v2]) * (epsv + cfav) + LVF(dirwts0[indx]) * (epsv + LVF(cfa[indx + v2])));
                            vfloat crlv = LVFU(cfa[indx - 1]) * (LVFU(dirwts1[indx - 2]) + LVF(dirwts1[indx])) / (LVFU(dirwts1[indx - 2]) * (epsv + cfav) + LVF(dirwts1[indx]) * (epsv + LVFU(cfa[indx - 2])));
                            vfloat crrv = LVFU(cfa[indx + 1]) * (LVFU(dirwts1[indx + 2]) + LVF(dirwts1[indx])) / (LVFU(dirwts1[indx + 2]) * (epsv + cfav) + LVF(dirwts1[indx]) * (epsv + LVFU(cfa[indx + 2])));

                            //G interpolated in vert/hor directions using Hamilton-Adams method
                            vfloat guhav = LVF(cfa[indx - v1]) + zd5v * (cfav - LVF(cfa[indx - v2]));
                            vfloat gdhav = LVF(cfa[indx + v1]) + zd5v * (cfav - LVF(cfa[indx + v2]));
                            vfloat glhav = LVFU(cfa[indx - 1]) + zd5v * (cfav - LVFU(cfa[indx - 2]));
                            vfloat grhav = LVFU(cfa[indx + 1]) + zd5v * (cfav - LVFU(cfa[indx + 2]));

                            //G interpolated in vert/hor directions using adaptive ratios
                            vfloat guarv = vself(vmaskf_lt(vabsf(onev - cruv), arthreshv), cfav * cruv, guhav);
                            vfloat gdarv = vself(vmaskf_lt(vabsf(onev - crdv), arthreshv), cfav * crdv, gdhav);
                            vfloat glarv = vself(vmaskf_lt(vabsf(onev - crlv), arthreshv), cfav * crlv, glhav);
                            vfloat grarv = vself(vmaskf_lt(vabsf(onev - crrv), arthreshv), cfav * crrv, grhav);

                            //adaptive weights for vertical/horizontal directions
                            vfloat hwtv = LVFU(dirwts1[indx - 1]) / (LVFU(dirwts1[indx - 1]) + LVFU(dirwts1[indx + 1]));
                            vfloat vwtv = LVF(dirwts0[indx - v1]) / (LVF(dirwts0[indx + v1]) + LVF(dirwts0[indx - v1]));

                            //interpolated G via adaptive weights of cardinal evaluations
                            vfloat Ginthhav = vintpf(hwtv, grhav, glhav);
                            vfloat Gintvhav = vintpf(vwtv, gdhav, guhav);

                            //interpolated colour differences
                            vfloat hcdaltv = sgnv * (Ginthhav - cfav);
                            vfloat vcdaltv = sgnv * (Gintvhav - cfav);
                            STVF(hcdalt[indx], hcdaltv);
                            STVF(vcdalt[indx], vcdaltv);

                            vmask clipmask = vorm( vorm( vmaskf_gt( cfav, clip_pt8v ), vmaskf_gt( Gintvhav, clip_pt8v ) ), vmaskf_gt( Ginthhav, clip_pt8v ));
                            guarv = vself( clipmask, guhav, guarv);
                            gdarv = vself( clipmask, gdhav, gdarv);
                            glarv = vself( clipmask, glhav, glarv);
                            grarv = vself( clipmask, grhav, grarv);

                            //use HA if highlights are (nearly) clipped
                            STVF(vcd[indx], vself( clipmask, vcdaltv, sgnv * (vintpf(vwtv, gdarv, guarv) - cfav)));
                            STVF(hcd[indx], vself( clipmask, hcdaltv, sgnv * (vintpf(hwtv, grarv, glarv) - cfav)));

                            //differences of interpolations in opposite directions
                            STVF(dgintv[indx], vminf(SQRV(guhav - gdhav), SQRV(guarv - gdarv)));
                            STVF(dginth[indx], vminf(SQRV(glhav - grhav), SQRV(glarv - grarv)));
                        }
                    }

#else

                    for (int rr = 4; rr < rr1 - 4; rr++) {
                        bool fcswitch = fc(cfarray, rr, 4) & 1;

                        for (int cc = 4, indx = rr * ts + cc; cc < cc1 - 4; cc++, indx++) {

                            //colour ratios in each cardinal direction
                            float cru = cfa[indx - v1] * (dirwts0[indx - v2] + dirwts0[indx]) / (dirwts0[indx - v2] * (eps + cfa[indx]) + dirwts0[indx] * (eps + cfa[indx - v2]));
                            float crd = cfa[indx + v1] * (dirwts0[indx + v2] + dirwts0[indx]) / (dirwts0[indx + v2] * (eps + cfa[indx]) + dirwts0[indx] * (eps + cfa[indx + v2]));
                            float crl = cfa[indx - 1] * (dirwts1[indx - 2] + dirwts1[indx]) / (dirwts1[indx - 2] * (eps + cfa[indx]) + dirwts1[indx] * (eps + cfa[indx - 2]));
                            float crr = cfa[indx + 1] * (dirwts1[indx + 2] + dirwts1[indx]) / (dirwts1[indx + 2] * (eps + cfa[indx]) + dirwts1[indx] * (eps + cfa[indx + 2]));

                            //G interpolated in vert/hor directions using Hamilton-Adams method
                            float guha = cfa[indx - v1] + xdiv2f(cfa[indx] - cfa[indx - v2]);
                            float gdha = cfa[indx + v1] + xdiv2f(cfa[indx] - cfa[indx + v2]);
                            float glha = cfa[indx - 1] + xdiv2f(cfa[indx] - cfa[indx - 2]);
                            float grha = cfa[indx + 1] + xdiv2f(cfa[indx] - cfa[indx + 2]);

                            //G interpolated in vert/hor directions using adaptive ratios
                            float guar, gdar, glar, grar;

                            if (fabsf(1.f - cru) < arthresh) {
                                guar = cfa[indx] * cru;
                            } else {
                                guar = guha;
                            }

                            if (fabsf(1.f - crd) < arthresh) {
                                gdar = cfa[indx] * crd;
                            } else {
                                gdar = gdha;
                            }

                            if (fabsf(1.f - crl) < arthresh) {
                                glar = cfa[indx] * crl;
                            } else {
                                glar = glha;
                            }

                            if (fabsf(1.f - crr) < arthresh) {
                                grar = cfa[indx] * crr;
                            } else {
                                grar = grha;
                            }

                            //adaptive weights for vertical/horizontal directions
                            float hwt = dirwts1[indx - 1] / (dirwts1[indx - 1] + dirwts1[indx + 1]);
                            float vwt = dirwts0[indx - v1] / (dirwts0[indx + v1] + dirwts0[indx - v1]);

                            //interpolated G via adaptive weights of cardinal evaluations
                            float Gintvha = vwt * gdha + (1.f - vwt) * guha;
                            float Ginthha = hwt * grha + (1.f - hwt) * glha;

                            //interpolated colour differences
                            if (fcswitch) {
                                vcd[indx] = cfa[indx] - (vwt * gdar + (1.f - vwt) * guar);
                                hcd[indx] = cfa[indx] - (hwt * grar + (1.f - hwt) * glar);
                                vcdalt[indx] = cfa[indx] - Gintvha;
                                hcdalt[indx] = cfa[indx] - Ginthha;
                            } else {
                                //interpolated colour differences
                                vcd[indx] = (vwt * gdar + (1.f - vwt) * guar) - cfa[indx];
                                hcd[indx] = (hwt * grar + (1.f - hwt) * glar) - cfa[indx];
                                vcdalt[indx] = Gintvha - cfa[indx];
                                hcdalt[indx] = Ginthha - cfa[indx];
                            }

                            fcswitch = !fcswitch;

                            if (cfa[indx] > clip_pt8 || Gintvha > clip_pt8 || Ginthha > clip_pt8) {
                                //use HA if highlights are (nearly) clipped
                                guar = guha;
                                gdar = gdha;
                                glar = glha;
                                grar = grha;
                                vcd[indx] = vcdalt[indx];
                                hcd[indx] = hcdalt[indx];
                            }

                            //differences of interpolations in opposite directions
                            dgintv[indx] = min(SQR(guha - gdha), SQR(guar - gdar));
                            dginth[indx] = min(SQR(glha - grha), SQR(glar - grar));

                        }
                    }

#endif



#ifdef __SSE2__
                    vfloat  clip_ptv = F2V( clip_pt );
                    vfloat  sgn3v;

                    if( !(fc(cfarray, 4, 4) & 1) ) {
                        sgnv = _mm_set_ps( 1.f, -1.f, 1.f, -1.f );
                    } else {
                        sgnv = _mm_set_ps( -1.f, 1.f, -1.f, 1.f );
                    }

                    sgn3v = sgnv + sgnv + sgnv;

                    for (int rr = 4; rr < rr1 - 4; rr++) {
                        vfloat nsgnv = sgnv;
                        sgnv = -sgnv;
                        sgn3v = -sgn3v;

                        for (int indx = rr * ts + 4; indx < rr * ts + cc1 - 4; indx += 4) {
                            vfloat hcdv = LVF( hcd[indx] );
                            vfloat hcdvarv = SQRV(LVFU(hcd[indx - 2]) - hcdv) + SQRV(LVFU(hcd[indx - 2]) - LVFU(hcd[indx + 2])) + SQRV(hcdv - LVFU(hcd[indx + 2]));
                            vfloat hcdaltv = LVF( hcdalt[indx] );
                            vfloat hcdaltvarv = SQRV(LVFU(hcdalt[indx - 2]) - hcdaltv) + SQRV(LVFU(hcdalt[indx - 2]) - LVFU(hcdalt[indx + 2])) + SQRV(hcdaltv - LVFU(hcdalt[indx + 2]));
                            vfloat vcdv = LVF( vcd[indx] );
                            vfloat vcdvarv = SQRV(LVF(vcd[indx - v2]) - vcdv) + SQRV(LVF(vcd[indx - v2]) - LVF(vcd[indx + v2])) + SQRV(vcdv - LVF(vcd[indx + v2]));
                            vfloat vcdaltv = LVF( vcdalt[indx] );
                            vfloat vcdaltvarv = SQRV(LVF(vcdalt[indx - v2]) - vcdaltv) + SQRV(LVF(vcdalt[indx - v2]) - LVF(vcdalt[indx + v2])) + SQRV(vcdaltv - LVF(vcdalt[indx + v2]));

                            //choose the smallest variance; this yields a smoother interpolation
                            hcdv = vself( vmaskf_lt( hcdaltvarv, hcdvarv ), hcdaltv, hcdv);
                            vcdv = vself( vmaskf_lt( vcdaltvarv, vcdvarv ), vcdaltv, vcdv);

                            //bound the interpolation in regions of high saturation
                            //vertical and horizontal G interpolations
                            vfloat Ginthv = sgnv * hcdv + LVF( cfa[indx] );
                            vfloat temp2v = sgn3v * hcdv;
                            vfloat hwtv = onev + temp2v / ( epsv + Ginthv + LVF( cfa[indx]));
                            vmask hcdmask = vmaskf_gt( nsgnv * hcdv, ZEROV );
                            vfloat hcdoldv = hcdv;
                            vfloat tempv = nsgnv * (LVF(cfa[indx]) - median( Ginthv, LVFU(cfa[indx - 1]), LVFU(cfa[indx + 1]) ));
                            hcdv = vself( vmaskf_lt( temp2v, -(LVF(cfa[indx]) + Ginthv)), tempv, vintpf(hwtv, hcdv, tempv));
                            hcdv = vself( hcdmask, hcdv, hcdoldv );
                            hcdv = vself( vmaskf_gt( Ginthv, clip_ptv), tempv, hcdv);
                            STVF(hcd[indx], hcdv);

                            vfloat Gintvv = sgnv * vcdv + LVF( cfa[indx] );
                            temp2v = sgn3v * vcdv;
                            vfloat vwtv = onev + temp2v / ( epsv + Gintvv + LVF( cfa[indx]));
                            vmask vcdmask = vmaskf_gt( nsgnv * vcdv, ZEROV );
                            vfloat vcdoldv = vcdv;
                            tempv = nsgnv * (LVF(cfa[indx]) - median( Gintvv, LVF(cfa[indx - v1]), LVF(cfa[indx + v1]) ));
                            vcdv = vself( vmaskf_lt( temp2v, -(LVF(cfa[indx]) + Gintvv)), tempv, vintpf(vwtv, vcdv, tempv));
                            vcdv = vself( vcdmask, vcdv, vcdoldv );
                            vcdv = vself( vmaskf_gt( Gintvv, clip_ptv), tempv, vcdv);
                            STVF(vcd[indx], vcdv);
                            STVFU(cddiffsq[indx], SQRV(vcdv - hcdv));
                        }

                    }

#else

                    for (int rr = 4; rr < rr1 - 4; rr++) {
                        for (int cc = 4, indx = rr * ts + cc, c = fc(cfarray, rr, cc) & 1; cc < cc1 - 4; cc++, indx++) {
                            float hcdvar = 3.f * (SQR(hcd[indx - 2]) + SQR(hcd[indx]) + SQR(hcd[indx + 2])) - SQR(hcd[indx - 2] + hcd[indx] + hcd[indx + 2]);
                            float hcdaltvar = 3.f * (SQR(hcdalt[indx - 2]) + SQR(hcdalt[indx]) + SQR(hcdalt[indx + 2])) - SQR(hcdalt[indx - 2] + hcdalt[indx] + hcdalt[indx + 2]);
                            float vcdvar = 3.f * (SQR(vcd[indx - v2]) + SQR(vcd[indx]) + SQR(vcd[indx + v2])) - SQR(vcd[indx - v2] + vcd[indx] + vcd[indx + v2]);
                            float vcdaltvar = 3.f * (SQR(vcdalt[indx - v2]) + SQR(vcdalt[indx]) + SQR(vcdalt[indx + v2])) - SQR(vcdalt[indx - v2] + vcdalt[indx] + vcdalt[indx + v2]);

                            //choose the smallest variance; this yields a smoother interpolation
                            if (hcdaltvar < hcdvar) {
                                hcd[indx] = hcdalt[indx];
                            }

                            if (vcdaltvar < vcdvar) {
                                vcd[indx] = vcdalt[indx];
                            }

                            //bound the interpolation in regions of high saturation
                            //vertical and horizontal G interpolations
                            float Gintv, Ginth;

                            if (c) {//G site
                                Ginth = -hcd[indx] + cfa[indx]; //R or B
                                Gintv = -vcd[indx] + cfa[indx]; //B or R

                                if (hcd[indx] > 0) {
                                    if (3.f * hcd[indx] > (Ginth + cfa[indx])) {
                                        hcd[indx] = -median(Ginth, cfa[indx - 1], cfa[indx + 1]) + cfa[indx];
                                    } else {
                                        float hwt = 1.f - 3.f * hcd[indx] / (eps + Ginth + cfa[indx]);
                                        hcd[indx] = hwt * hcd[indx] + (1.f - hwt) * (-median(Ginth, cfa[indx - 1], cfa[indx + 1]) + cfa[indx]);
                                    }
                                }

                                if (vcd[indx] > 0) {
                                    if (3.f * vcd[indx] > (Gintv + cfa[indx])) {
                                        vcd[indx] = -median(Gintv, cfa[indx - v1], cfa[indx + v1]) + cfa[indx];
                                    } else {
                                        float vwt = 1.f - 3.f * vcd[indx] / (eps + Gintv + cfa[indx]);
                                        vcd[indx] = vwt * vcd[indx] + (1.f - vwt) * (-median(Gintv, cfa[indx - v1], cfa[indx + v1]) + cfa[indx]);
                                    }
                                }

                                if (Ginth > clip_pt) {
                                    hcd[indx] = -median(Ginth, cfa[indx - 1], cfa[indx + 1]) + cfa[indx];
                                }

                                if (Gintv > clip_pt) {
                                    vcd[indx] = -median(Gintv, cfa[indx - v1], cfa[indx + v1]) + cfa[indx];
                                }


                            } else {//R or B site

                                Ginth = hcd[indx] + cfa[indx]; //interpolated G
                                Gintv = vcd[indx] + cfa[indx];

                                if (hcd[indx] < 0) {
                                    if (3.f * hcd[indx] < -(Ginth + cfa[indx])) {
                                        hcd[indx] = median(Ginth, cfa[indx - 1], cfa[indx + 1]) - cfa[indx];
                                    } else {
                                        float hwt = 1.f + 3.f * hcd[indx] / (eps + Ginth + cfa[indx]);
                                        hcd[indx] = hwt * hcd[indx] + (1.f - hwt) * (median(Ginth, cfa[indx - 1], cfa[indx + 1]) - cfa[indx]);
                                    }
                                }

                                if (vcd[indx] < 0) {
                                    if (3.f * vcd[indx] < -(Gintv + cfa[indx])) {
                                        vcd[indx] = median(Gintv, cfa[indx - v1], cfa[indx + v1]) - cfa[indx];
                                    } else {
                                        float vwt = 1.f + 3.f * vcd[indx] / (eps + Gintv + cfa[indx]);
                                        vcd[indx] = vwt * vcd[indx] + (1.f - vwt) * (median(Gintv, cfa[indx - v1], cfa[indx + v1]) - cfa[indx]);
                                    }
                                }

                                if (Ginth > clip_pt) {
                                    hcd[indx] = median(Ginth, cfa[indx - 1], cfa[indx + 1]) - cfa[indx];
                                }

                                if (Gintv > clip_pt) {
                                    vcd[indx] = median(Gintv, cfa[indx - v1], cfa[indx + v1]) - cfa[indx];
                                }

                                cddiffsq[indx] = SQR(vcd[indx] - hcd[indx]);
                            }

                            c = !c;
                        }
                    }

#endif



#ifdef __SSE2__
                    vfloat  epssqv = F2V( epssq );

                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        for (int indx = rr * ts + 6 + (fc(cfarray, rr, 2) & 1); indx < rr * ts + cc1 - 6; indx += 8) {
                            //compute colour difference variances in cardinal directions
                            vfloat tempv = LC2VFU(vcd[indx]);
                            vfloat uavev = tempv + LC2VFU(vcd[indx - v1]) + LC2VFU(vcd[indx - v2]) + LC2VFU(vcd[indx - v3]);
                            vfloat davev = tempv + LC2VFU(vcd[indx + v1]) + LC2VFU(vcd[indx + v2]) + LC2VFU(vcd[indx + v3]);
                            vfloat Dgrbvvaruv = SQRV(tempv - uavev) + SQRV(LC2VFU(vcd[indx - v1]) - uavev) + SQRV(LC2VFU(vcd[indx - v2]) - uavev) + SQRV(LC2VFU(vcd[indx - v3]) - uavev);
                            vfloat Dgrbvvardv = SQRV(tempv - davev) + SQRV(LC2VFU(vcd[indx + v1]) - davev) + SQRV(LC2VFU(vcd[indx + v2]) - davev) + SQRV(LC2VFU(vcd[indx + v3]) - davev);

                            vfloat hwtv = vadivapb(LC2VFU(dirwts1[indx - 1]), LC2VFU(dirwts1[indx + 1]));
                            vfloat vwtv = vadivapb(LC2VFU(dirwts0[indx - v1]), LC2VFU(dirwts0[indx + v1]));

                            tempv = LC2VFU(hcd[indx]);
                            vfloat lavev = tempv + vaddc2vfu(hcd[indx - 3]) + LC2VFU(hcd[indx - 1]);
                            vfloat ravev = tempv + vaddc2vfu(hcd[indx + 1]) + LC2VFU(hcd[indx + 3]);

                            vfloat Dgrbhvarlv = SQRV(tempv - lavev) + SQRV(LC2VFU(hcd[indx - 1]) - lavev) + SQRV(LC2VFU(hcd[indx - 2]) - lavev) + SQRV(LC2VFU(hcd[indx - 3]) - lavev);
                            vfloat Dgrbhvarrv = SQRV(tempv - ravev) + SQRV(LC2VFU(hcd[indx + 1]) - ravev) + SQRV(LC2VFU(hcd[indx + 2]) - ravev) + SQRV(LC2VFU(hcd[indx + 3]) - ravev);


                            vfloat vcdvarv = epssqv + vintpf(vwtv, Dgrbvvardv, Dgrbvvaruv);
                            vfloat hcdvarv = epssqv + vintpf(hwtv, Dgrbhvarrv, Dgrbhvarlv);

                            //compute fluctuations in up/down and left/right interpolations of colours
                            Dgrbvvaruv = LC2VFU(dgintv[indx - v1]) + LC2VFU(dgintv[indx - v2]);
                            Dgrbvvardv = LC2VFU(dgintv[indx + v1]) + LC2VFU(dgintv[indx + v2]);

                            Dgrbhvarlv = vaddc2vfu(dginth[indx - 2]);
                            Dgrbhvarrv = vaddc2vfu(dginth[indx + 1]);

                            vfloat vcdvar1v = epssqv + LC2VFU(dgintv[indx]) + vintpf(vwtv, Dgrbvvardv, Dgrbvvaruv);
                            vfloat hcdvar1v = epssqv + LC2VFU(dginth[indx]) + vintpf(hwtv, Dgrbhvarrv, Dgrbhvarlv);

                            //determine adaptive weights for G interpolation
                            vfloat varwtv = hcdvarv / (vcdvarv + hcdvarv);
                            vfloat diffwtv = hcdvar1v / (vcdvar1v + hcdvar1v);

                            //if both agree on interpolation direction, choose the one with strongest directional discrimination;
                            //otherwise, choose the u/d and l/r difference fluctuation weights
                            vmask decmask = vandm( vmaskf_gt( (zd5v - varwtv) * (zd5v - diffwtv), ZEROV ), vmaskf_lt( vabsf( zd5v - diffwtv), vabsf( zd5v - varwtv) ) );
                            STVFU(hvwt[indx >> 1], vself( decmask, varwtv, diffwtv));
                        }
                    }

#else

                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        for (int cc = 6 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc; cc < cc1 - 6; cc += 2, indx += 2) {

                            //compute colour difference variances in cardinal directions

                            float uave = vcd[indx] + vcd[indx - v1] + vcd[indx - v2] + vcd[indx - v3];
                            float dave = vcd[indx] + vcd[indx + v1] + vcd[indx + v2] + vcd[indx + v3];
                            float lave = hcd[indx] + hcd[indx - 1] + hcd[indx - 2] + hcd[indx - 3];
                            float rave = hcd[indx] + hcd[indx + 1] + hcd[indx + 2] + hcd[indx + 3];

                            //colour difference (G-R or G-B) variance in up/down/left/right directions
                            float Dgrbvvaru = SQR(vcd[indx] - uave) + SQR(vcd[indx - v1] - uave) + SQR(vcd[indx - v2] - uave) + SQR(vcd[indx - v3] - uave);
                            float Dgrbvvard = SQR(vcd[indx] - dave) + SQR(vcd[indx + v1] - dave) + SQR(vcd[indx + v2] - dave) + SQR(vcd[indx + v3] - dave);
                            float Dgrbhvarl = SQR(hcd[indx] - lave) + SQR(hcd[indx - 1] - lave) + SQR(hcd[indx - 2] - lave) + SQR(hcd[indx - 3] - lave);
                            float Dgrbhvarr = SQR(hcd[indx] - rave) + SQR(hcd[indx + 1] - rave) + SQR(hcd[indx + 2] - rave) + SQR(hcd[indx + 3] - rave);

                            float hwt = dirwts1[indx - 1] / (dirwts1[indx - 1] + dirwts1[indx + 1]);
                            float vwt = dirwts0[indx - v1] / (dirwts0[indx + v1] + dirwts0[indx - v1]);

                            float vcdvar = epssq + vwt * Dgrbvvard + (1.f - vwt) * Dgrbvvaru;
                            float hcdvar = epssq + hwt * Dgrbhvarr + (1.f - hwt) * Dgrbhvarl;

                            //compute fluctuations in up/down and left/right interpolations of colours
                            Dgrbvvaru = (dgintv[indx]) + (dgintv[indx - v1]) + (dgintv[indx - v2]);
                            Dgrbvvard = (dgintv[indx]) + (dgintv[indx + v1]) + (dgintv[indx + v2]);
                            Dgrbhvarl = (dginth[indx]) + (dginth[indx - 1]) + (dginth[indx - 2]);
                            Dgrbhvarr = (dginth[indx]) + (dginth[indx + 1]) + (dginth[indx + 2]);

                            float vcdvar1 = epssq + vwt * Dgrbvvard + (1.f - vwt) * Dgrbvvaru;
                            float hcdvar1 = epssq + hwt * Dgrbhvarr + (1.f - hwt) * Dgrbhvarl;

                            //determine adaptive weights for G interpolation
                            float varwt = hcdvar / (vcdvar + hcdvar);
                            float diffwt = hcdvar1 / (vcdvar1 + hcdvar1);

                            //if both agree on interpolation direction, choose the one with strongest directional discrimination;
                            //otherwise, choose the u/d and l/r difference fluctuation weights
                            if ((0.5 - varwt) * (0.5 - diffwt) > 0 && fabsf(0.5 - diffwt) < fabsf(0.5 - varwt)) {
                                hvwt[indx >> 1] = varwt;
                            } else {
                                hvwt[indx >> 1] = diffwt;
                            }
                        }
                    }

#endif

#ifdef __SSE2__
                    vfloat gaussg0 = F2V(gaussgrad[0]);
                    vfloat gaussg1 = F2V(gaussgrad[1]);
                    vfloat gaussg2 = F2V(gaussgrad[2]);
                    vfloat gaussg3 = F2V(gaussgrad[3]);
                    vfloat gaussg4 = F2V(gaussgrad[4]);
                    vfloat gaussg5 = F2V(gaussgrad[5]);
                    vfloat gausso0 = F2V(gaussodd[0]);
                    vfloat gausso1 = F2V(gaussodd[1]);
                    vfloat gausso2 = F2V(gaussodd[2]);
                    vfloat gausso3 = F2V(gaussodd[3]);

#endif

                    // precompute nyquist
                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        int cc = 6 + (fc(cfarray, rr, 2) & 1);
                        int indx = rr * ts + cc;

#ifdef __SSE2__

                        for (; cc < cc1 - 7; cc += 8, indx += 8) {
                            vfloat valv = (gausso0 * LC2VFU(cddiffsq[indx]) +
                                           gausso1 * (LC2VFU(cddiffsq[(indx - m1)]) + LC2VFU(cddiffsq[(indx + p1)]) +
                                                      LC2VFU(cddiffsq[(indx - p1)]) + LC2VFU(cddiffsq[(indx + m1)])) +
                                           gausso2 * (LC2VFU(cddiffsq[(indx - v2)]) + LC2VFU(cddiffsq[(indx - 2)]) +
                                                      LC2VFU(cddiffsq[(indx + 2)]) + LC2VFU(cddiffsq[(indx + v2)])) +
                                           gausso3 * (LC2VFU(cddiffsq[(indx - m2)]) + LC2VFU(cddiffsq[(indx + p2)]) +
                                                      LC2VFU(cddiffsq[(indx - p2)]) + LC2VFU(cddiffsq[(indx + m2)]))) -
                                          (gaussg0 * LC2VFU(delhvsqsum[indx]) +
                                           gaussg1 * (LC2VFU(delhvsqsum[indx - v1]) + LC2VFU(delhvsqsum[indx - 1]) +
                                                      LC2VFU(delhvsqsum[indx + 1]) + LC2VFU(delhvsqsum[indx + v1])) +
                                           gaussg2 * (LC2VFU(delhvsqsum[indx - m1]) + LC2VFU(delhvsqsum[indx + p1]) +
                                                      LC2VFU(delhvsqsum[indx - p1]) + LC2VFU(delhvsqsum[indx + m1])) +
                                           gaussg3 * (LC2VFU(delhvsqsum[indx - v2]) + LC2VFU(delhvsqsum[indx - 2]) +
                                                      LC2VFU(delhvsqsum[indx + 2]) + LC2VFU(delhvsqsum[indx + v2])) +
                                           gaussg4 * (LC2VFU(delhvsqsum[indx - v2 - 1]) + LC2VFU(delhvsqsum[indx - v2 + 1]) +
                                                      LC2VFU(delhvsqsum[indx - ts - 2]) + LC2VFU(delhvsqsum[indx - ts + 2]) +
                                                      LC2VFU(delhvsqsum[indx + ts - 2]) + LC2VFU(delhvsqsum[indx + ts + 2]) +
                                                      LC2VFU(delhvsqsum[indx + v2 - 1]) + LC2VFU(delhvsqsum[indx + v2 + 1])) +
                                           gaussg5 * (LC2VFU(delhvsqsum[indx - m2]) + LC2VFU(delhvsqsum[indx + p2]) +
                                                      LC2VFU(delhvsqsum[indx - p2]) + LC2VFU(delhvsqsum[indx + m2])));
                            STVFU(nyqutest[indx >> 1], valv);

                        }

#endif

                        for (; cc < cc1 - 6; cc += 2, indx += 2) {
                            nyqutest[indx >> 1] = (gaussodd[0] * cddiffsq[indx] +
                                                   gaussodd[1] * (cddiffsq[(indx - m1)] + cddiffsq[(indx + p1)] +
                                                                  cddiffsq[(indx - p1)] + cddiffsq[(indx + m1)]) +
                                                   gaussodd[2] * (cddiffsq[(indx - v2)] + cddiffsq[(indx - 2)] +
                                                                  cddiffsq[(indx + 2)] + cddiffsq[(indx + v2)]) +
                                                   gaussodd[3] * (cddiffsq[(indx - m2)] + cddiffsq[(indx + p2)] +
                                                                  cddiffsq[(indx - p2)] + cddiffsq[(indx + m2)])) -
                                                  (gaussgrad[0] *  delhvsqsum[indx] +
                                                   gaussgrad[1] * (delhvsqsum[indx - v1] + delhvsqsum[indx + 1] +
                                                                   delhvsqsum[indx - 1] + delhvsqsum[indx + v1]) +
                                                   gaussgrad[2] * (delhvsqsum[indx - m1] + delhvsqsum[indx + p1] +
                                                                   delhvsqsum[indx - p1] + delhvsqsum[indx + m1]) +
                                                   gaussgrad[3] * (delhvsqsum[indx - v2] + delhvsqsum[indx - 2] +
                                                                   delhvsqsum[indx + 2] + delhvsqsum[indx + v2]) +
                                                   gaussgrad[4] * (delhvsqsum[indx - v2 - 1] + delhvsqsum[indx - v2 + 1] +
                                                                   delhvsqsum[indx - ts - 2] + delhvsqsum[indx - ts + 2] +
                                                                   delhvsqsum[indx + ts - 2] + delhvsqsum[indx + ts + 2] +
                                                                   delhvsqsum[indx + v2 - 1] + delhvsqsum[indx + v2 + 1]) +
                                                   gaussgrad[5] * (delhvsqsum[indx - m2] + delhvsqsum[indx + p2] +
                                                                   delhvsqsum[indx - p2] + delhvsqsum[indx + m2]));
                        }
                    }

                    // Nyquist test
                    int nystartrow = 0;
                    int nyendrow = 0;
                    int nystartcol = ts + 1;
                    int nyendcol = 0;

                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        for (int cc = 6 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc; cc < cc1 - 6; cc += 2, indx += 2) {

                            //nyquist texture test: ask if difference of vcd compared to hcd is larger or smaller than RGGB gradients
                            if(nyqutest[indx >> 1] > 0.f) {
                                nyquist[indx >> 1] = 1;    //nyquist=1 for nyquist region
                                nystartrow = nystartrow ? nystartrow : rr;
                                nyendrow = rr;
                                nystartcol = nystartcol > cc ? cc : nystartcol;
                                nyendcol = nyendcol < cc ? cc : nyendcol;
                            }
                        }
                    }


                    bool doNyquist = nystartrow != nyendrow && nystartcol != nyendcol;

                    if(doNyquist) {
                        nyendrow ++; // because of < condition
                        nyendcol ++; // because of < condition
                        nystartcol -= (nystartcol & 1);
                        nystartrow = std::max(8, nystartrow);
                        nyendrow = std::min(rr1 - 8, nyendrow);
                        nystartcol = std::max(8, nystartcol);
                        nyendcol = std::min(cc1 - 8, nyendcol);
                        memset(&nyquist2[4 * tsh], 0, sizeof(char) * (ts - 8) * tsh);

#ifdef __SSE2__
                        vint fourvb = _mm_set1_epi8(4);
                        vint onevb = _mm_set1_epi8(1);

#endif

                        for (int rr = nystartrow; rr < nyendrow; rr++) {
#ifdef __SSE2__

                            for (int indx = rr * ts; indx < rr * ts + cc1; indx += 32) {
                                vint nyquisttemp1v = _mm_adds_epi8(_mm_load_si128((vint*)&nyquist[(indx - v2) >> 1]), _mm_loadu_si128((vint*)&nyquist[(indx - m1) >> 1]));
                                vint nyquisttemp2v = _mm_adds_epi8(_mm_loadu_si128((vint*)&nyquist[(indx + p1) >> 1]), _mm_loadu_si128((vint*)&nyquist[(indx - 2) >> 1]));
                                vint nyquisttemp3v = _mm_adds_epi8(_mm_loadu_si128((vint*)&nyquist[(indx +  2) >> 1]), _mm_loadu_si128((vint*)&nyquist[(indx - p1) >> 1]));
                                vint valv = _mm_load_si128((vint*)&nyquist[indx >> 1]);
                                vint nyquisttemp4v = _mm_adds_epi8(_mm_loadu_si128((vint*)&nyquist[(indx + m1) >> 1]), _mm_load_si128((vint*)&nyquist[(indx + v2) >> 1]));
                                nyquisttemp1v = _mm_adds_epi8(nyquisttemp1v, nyquisttemp3v);
                                nyquisttemp2v = _mm_adds_epi8(nyquisttemp2v, nyquisttemp4v);
                                nyquisttemp1v = _mm_adds_epi8(nyquisttemp1v, nyquisttemp2v);
                                valv = vselc(_mm_cmpgt_epi8(nyquisttemp1v, fourvb), onevb, valv);
                                valv = vselinotzero(_mm_cmplt_epi8(nyquisttemp1v, fourvb), valv);
                                _mm_store_si128((vint*)&nyquist2[indx >> 1], valv);
                            }

#else

                            for (int indx = rr * ts + nystartcol + (fc(cfarray, rr, 2) & 1); indx < rr * ts + nyendcol; indx += 2) {
                                unsigned int nyquisttemp = (nyquist[(indx - v2) >> 1] + nyquist[(indx - m1) >> 1] + nyquist[(indx + p1) >> 1] +
                                                            nyquist[(indx - 2) >> 1] + nyquist[(indx + 2) >> 1] +
                                                            nyquist[(indx - p1) >> 1] + nyquist[(indx + m1) >> 1] + nyquist[(indx + v2) >> 1]);
                                //if most of your neighbours are named Nyquist, it's likely that you're one too, or not
                                nyquist2[indx >> 1] = nyquisttemp > 4 ? 1 : (nyquisttemp < 4 ? 0 : nyquist[indx >> 1]);
                            }

#endif
                        }

                        // end of Nyquist test

                        // in areas of Nyquist texture, do area interpolation
                        for (int rr = nystartrow; rr < nyendrow; rr++)
                            for (int indx = rr * ts + nystartcol + (fc(cfarray, rr, 2) & 1); indx < rr * ts + nyendcol; indx += 2) {

                                if (nyquist2[indx >> 1]) {
                                    // area interpolation

                                    float sumcfa = 0.f, sumh = 0.f, sumv = 0.f, sumsqh = 0.f, sumsqv = 0.f, areawt = 0.f;

                                    for (int i = -6; i < 7; i += 2) {
                                        int indx1 = indx + (i * ts) - 6;

                                        for (int j = -6; j < 7; j += 2, indx1 += 2) {
                                            if (nyquist2[indx1 >> 1]) {
                                                float cfatemp = cfa[indx1];
                                                sumcfa += cfatemp;
                                                sumh += (cfa[indx1 - 1] + cfa[indx1 + 1]);
                                                sumv += (cfa[indx1 - v1] + cfa[indx1 + v1]);
                                                sumsqh += SQR(cfatemp - cfa[indx1 - 1]) + SQR(cfatemp - cfa[indx1 + 1]);
                                                sumsqv += SQR(cfatemp - cfa[indx1 - v1]) + SQR(cfatemp - cfa[indx1 + v1]);
                                                areawt += 1;
                                            }
                                        }
                                    }

                                    //horizontal and vertical colour differences, and adaptive weight
                                    sumh = sumcfa - xdiv2f(sumh);
                                    sumv = sumcfa - xdiv2f(sumv);
                                    areawt = xdiv2f(areawt);
                                    float hcdvar = epssq + fabsf(areawt * sumsqh - sumh * sumh);
                                    float vcdvar = epssq + fabsf(areawt * sumsqv - sumv * sumv);
                                    hvwt[indx >> 1] = hcdvar / (vcdvar + hcdvar);

                                    // end of area interpolation

                                }
                            }
                    }


                    //populate G at R/B sites
                    for (int rr = 8; rr < rr1 - 8; rr++)
                        for (int indx = rr * ts + 8 + (fc(cfarray, rr, 2) & 1); indx < rr * ts + cc1 - 8; indx += 2) {

                            //first ask if one gets more directional discrimination from nearby B/R sites
                            float hvwtalt = xdivf(hvwt[(indx - m1) >> 1] + hvwt[(indx + p1) >> 1] + hvwt[(indx - p1) >> 1] + hvwt[(indx + m1) >> 1], 2);

                            hvwt[indx >> 1] = fabsf(0.5f - hvwt[indx >> 1]) < fabsf(0.5f - hvwtalt) ? hvwtalt : hvwt[indx >> 1];
                            //a better result was obtained from the neighbours

                            Dgrb[0][indx >> 1] = intp(hvwt[indx >> 1], vcd[indx], hcd[indx]); //evaluate colour differences

                            rgbgreen[indx] = cfa[indx] + Dgrb[0][indx >> 1]; //evaluate G (finally!)

                            //local curvature in G (preparation for nyquist refinement step)
                            Dgrb2[indx >> 1].h = nyquist2[indx >> 1] ? SQR(rgbgreen[indx] - xdiv2f(rgbgreen[indx - 1] + rgbgreen[indx + 1])) : 0.f;
                            Dgrb2[indx >> 1].v = nyquist2[indx >> 1] ? SQR(rgbgreen[indx] - xdiv2f(rgbgreen[indx - v1] + rgbgreen[indx + v1])) : 0.f;
                        }


                    //end of standard interpolation

                    // refine Nyquist areas using G curvatures
                    if(doNyquist) {
                        for (int rr = nystartrow; rr < nyendrow; rr++)
                            for (int indx = rr * ts + nystartcol + (fc(cfarray, rr, 2) & 1); indx < rr * ts + nyendcol; indx += 2) {

                                if (nyquist2[indx >> 1]) {
                                    //local averages (over Nyquist pixels only) of G curvature squared
                                    float gvarh = epssq + (gquinc[0] * Dgrb2[indx >> 1].h +
                                                           gquinc[1] * (Dgrb2[(indx - m1) >> 1].h + Dgrb2[(indx + p1) >> 1].h + Dgrb2[(indx - p1) >> 1].h + Dgrb2[(indx + m1) >> 1].h) +
                                                           gquinc[2] * (Dgrb2[(indx - v2) >> 1].h + Dgrb2[(indx - 2) >> 1].h + Dgrb2[(indx + 2) >> 1].h + Dgrb2[(indx + v2) >> 1].h) +
                                                           gquinc[3] * (Dgrb2[(indx - m2) >> 1].h + Dgrb2[(indx + p2) >> 1].h + Dgrb2[(indx - p2) >> 1].h + Dgrb2[(indx + m2) >> 1].h));
                                    float gvarv = epssq + (gquinc[0] * Dgrb2[indx >> 1].v +
                                                           gquinc[1] * (Dgrb2[(indx - m1) >> 1].v + Dgrb2[(indx + p1) >> 1].v + Dgrb2[(indx - p1) >> 1].v + Dgrb2[(indx + m1) >> 1].v) +
                                                           gquinc[2] * (Dgrb2[(indx - v2) >> 1].v + Dgrb2[(indx - 2) >> 1].v + Dgrb2[(indx + 2) >> 1].v + Dgrb2[(indx + v2) >> 1].v) +
                                                           gquinc[3] * (Dgrb2[(indx - m2) >> 1].v + Dgrb2[(indx + p2) >> 1].v + Dgrb2[(indx - p2) >> 1].v + Dgrb2[(indx + m2) >> 1].v));
                                    //use the results as weights for refined G interpolation
                                    Dgrb[0][indx >> 1] = (hcd[indx] * gvarv + vcd[indx] * gvarh) / (gvarv + gvarh);
                                    rgbgreen[indx] = cfa[indx] + Dgrb[0][indx >> 1];
                                }
                            }
                    }


#ifdef __SSE2__

                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        if((fc(cfarray, rr, 2) & 1) == 0) {
                            for (int cc = 6, indx = rr * ts + cc; cc < cc1 - 6; cc += 8, indx += 8) {
                                vfloat tempv = LC2VFU(cfa[indx + 1]);
                                vfloat Dgrbsq1pv = (SQRV(tempv - LC2VFU(cfa[indx + 1 - p1])) + SQRV(tempv - LC2VFU(cfa[indx + 1 + p1])));
                                STVFU(delp[indx >> 1], vabsf(LC2VFU(cfa[indx + p1]) - LC2VFU(cfa[indx - p1])));
                                STVFU(delm[indx >> 1], vabsf(LC2VFU(cfa[indx + m1]) - LC2VFU(cfa[indx - m1])));
                                vfloat Dgrbsq1mv = (SQRV(tempv - LC2VFU(cfa[indx + 1 - m1])) + SQRV(tempv - LC2VFU(cfa[indx + 1 + m1])));
                                STVFU(Dgrbsq1m[indx >> 1], Dgrbsq1mv );
                                STVFU(Dgrbsq1p[indx >> 1], Dgrbsq1pv );
                            }
                        } else {
                            for (int cc = 6, indx = rr * ts + cc; cc < cc1 - 6; cc += 8, indx += 8) {
                                vfloat tempv = LC2VFU(cfa[indx]);
                                vfloat Dgrbsq1pv = (SQRV(tempv - LC2VFU(cfa[indx - p1])) + SQRV(tempv - LC2VFU(cfa[indx + p1])));
                                STVFU(delp[indx >> 1], vabsf(LC2VFU(cfa[indx + 1 + p1]) - LC2VFU(cfa[indx + 1 - p1])));
                                STVFU(delm[indx >> 1], vabsf(LC2VFU(cfa[indx + 1 + m1]) - LC2VFU(cfa[indx + 1 - m1])));
                                vfloat Dgrbsq1mv = (SQRV(tempv - LC2VFU(cfa[indx - m1])) + SQRV(tempv - LC2VFU(cfa[indx + m1])));
                                STVFU(Dgrbsq1m[indx >> 1], Dgrbsq1mv );
                                STVFU(Dgrbsq1p[indx >> 1], Dgrbsq1pv );
                            }
                        }
                    }

#else

                    for (int rr = 6; rr < rr1 - 6; rr++) {
                        if((fc(cfarray, rr, 2) & 1) == 0) {
                            for (int cc = 6, indx = rr * ts + cc; cc < cc1 - 6; cc += 2, indx += 2) {
                                delp[indx >> 1] = fabsf(cfa[indx + p1] - cfa[indx - p1]);
                                delm[indx >> 1] = fabsf(cfa[indx + m1] - cfa[indx - m1]);
                                Dgrbsq1p[indx >> 1] = (SQR(cfa[indx + 1] - cfa[indx + 1 - p1]) + SQR(cfa[indx + 1] - cfa[indx + 1 + p1]));
                                Dgrbsq1m[indx >> 1] = (SQR(cfa[indx + 1] - cfa[indx + 1 - m1]) + SQR(cfa[indx + 1] - cfa[indx + 1 + m1]));
                            }
                        } else {
                            for (int cc = 6, indx = rr * ts + cc; cc < cc1 - 6; cc += 2, indx += 2) {
                                Dgrbsq1p[indx >> 1] = (SQR(cfa[indx] - cfa[indx - p1]) + SQR(cfa[indx] - cfa[indx + p1]));
                                Dgrbsq1m[indx >> 1] = (SQR(cfa[indx] - cfa[indx - m1]) + SQR(cfa[indx] - cfa[indx + m1]));
                                delp[indx >> 1] = fabsf(cfa[indx + 1 + p1] - cfa[indx + 1 - p1]);
                                delm[indx >> 1] = fabsf(cfa[indx + 1 + m1] - cfa[indx + 1 - m1]);
                            }
                        }
                    }

#endif

                    // diagonal interpolation correction

#ifdef __SSE2__
                    vfloat gausseven0v = F2V(gausseven[0]);
                    vfloat gausseven1v = F2V(gausseven[1]);
#endif

                    for (int rr = 8; rr < rr1 - 8; rr++) {
#ifdef __SSE2__

                        for (int indx = rr * ts + 8 + (fc(cfarray, rr, 2) & 1), indx1 = indx >> 1; indx < rr * ts + cc1 - 8; indx += 8, indx1 += 4) {

                            //diagonal colour ratios
                            vfloat cfav = LC2VFU(cfa[indx]);

                            vfloat temp1v = LC2VFU(cfa[indx + m1]);
                            vfloat temp2v = LC2VFU(cfa[indx + m2]);
                            vfloat rbsev = vmul2f(temp1v) / (epsv + cfav + temp2v );
                            rbsev = vself(vmaskf_lt(vabsf(onev - rbsev), arthreshv), cfav * rbsev, temp1v + zd5v * (cfav - temp2v));

                            temp1v = LC2VFU(cfa[indx - m1]);
                            temp2v = LC2VFU(cfa[indx - m2]);
                            vfloat rbnwv = vmul2f(temp1v) / (epsv + cfav + temp2v );
                            rbnwv = vself(vmaskf_lt(vabsf(onev - rbnwv), arthreshv), cfav * rbnwv, temp1v + zd5v * (cfav - temp2v));

                            temp1v = epsv + LVFU(delm[indx1]);
                            vfloat wtsev = temp1v + LVFU(delm[(indx + m1) >> 1]) + LVFU(delm[(indx + m2) >> 1]); //same as for wtu,wtd,wtl,wtr
                            vfloat wtnwv = temp1v + LVFU(delm[(indx - m1) >> 1]) + LVFU(delm[(indx - m2) >> 1]);

                            vfloat rbmv = (wtsev * rbnwv + wtnwv * rbsev) / (wtsev + wtnwv);

                            temp1v = median(rbmv , LC2VFU(cfa[indx - m1]), LC2VFU(cfa[indx + m1]));
                            vfloat wtv = vmul2f(cfav - rbmv) / (epsv + rbmv + cfav);
                            temp2v = vintpf(wtv, rbmv, temp1v);

                            temp2v = vself(vmaskf_lt(rbmv + rbmv, cfav), temp1v, temp2v);
                            temp2v = vself(vmaskf_lt(rbmv, cfav), temp2v, rbmv);
                            STVFU(rbm[indx1], vself(vmaskf_gt(temp2v, clip_ptv), median(temp2v , LC2VFU(cfa[indx - m1]), LC2VFU(cfa[indx + m1])), temp2v ));


                            temp1v = LC2VFU(cfa[indx + p1]);
                            temp2v = LC2VFU(cfa[indx + p2]);
                            vfloat rbnev = vmul2f(temp1v) / (epsv + cfav + temp2v );
                            rbnev = vself(vmaskf_lt(vabsf(onev - rbnev), arthreshv), cfav * rbnev, temp1v + zd5v * (cfav - temp2v));

                            temp1v = LC2VFU(cfa[indx - p1]);
                            temp2v = LC2VFU(cfa[indx - p2]);
                            vfloat rbswv = vmul2f(temp1v) / (epsv + cfav + temp2v );
                            rbswv = vself(vmaskf_lt(vabsf(onev - rbswv), arthreshv), cfav * rbswv, temp1v + zd5v * (cfav - temp2v));

                            temp1v = epsv + LVFU(delp[indx1]);
                            vfloat wtnev = temp1v + LVFU(delp[(indx + p1) >> 1]) + LVFU(delp[(indx + p2) >> 1]);
                            vfloat wtswv = temp1v + LVFU(delp[(indx - p1) >> 1]) + LVFU(delp[(indx - p2) >> 1]);

                            vfloat rbpv = (wtnev * rbswv + wtswv * rbnev) / (wtnev + wtswv);

                            temp1v = median(rbpv , LC2VFU(cfa[indx - p1]), LC2VFU(cfa[indx + p1]));
                            wtv = vmul2f(cfav - rbpv) / (epsv + rbpv + cfav);
                            temp2v = vintpf(wtv, rbpv, temp1v);

                            temp2v = vself(vmaskf_lt(rbpv + rbpv, cfav), temp1v, temp2v);
                            temp2v = vself(vmaskf_lt(rbpv, cfav), temp2v, rbpv);
                            STVFU(rbp[indx1], vself(vmaskf_gt(temp2v, clip_ptv), median(temp2v , LC2VFU(cfa[indx - p1]), LC2VFU(cfa[indx + p1])), temp2v ));

                            vfloat rbvarmv = epssqv + (gausseven0v * (LVFU(Dgrbsq1m[(indx - v1) >> 1]) + LVFU(Dgrbsq1m[(indx - 1) >> 1]) + LVFU(Dgrbsq1m[(indx + 1) >> 1]) + LVFU(Dgrbsq1m[(indx + v1) >> 1])) +
                                                       gausseven1v * (LVFU(Dgrbsq1m[(indx - v2 - 1) >> 1]) + LVFU(Dgrbsq1m[(indx - v2 + 1) >> 1]) + LVFU(Dgrbsq1m[(indx - 2 - v1) >> 1]) + LVFU(Dgrbsq1m[(indx + 2 - v1) >> 1]) +
                                                               LVFU(Dgrbsq1m[(indx - 2 + v1) >> 1]) + LVFU(Dgrbsq1m[(indx + 2 + v1) >> 1]) + LVFU(Dgrbsq1m[(indx + v2 - 1) >> 1]) + LVFU(Dgrbsq1m[(indx + v2 + 1) >> 1])));
                            STVFU(pmwt[indx1] , rbvarmv / ((epssqv + (gausseven0v * (LVFU(Dgrbsq1p[(indx - v1) >> 1]) + LVFU(Dgrbsq1p[(indx - 1) >> 1]) + LVFU(Dgrbsq1p[(indx + 1) >> 1]) + LVFU(Dgrbsq1p[(indx + v1) >> 1])) +
                                                            gausseven1v * (LVFU(Dgrbsq1p[(indx - v2 - 1) >> 1]) + LVFU(Dgrbsq1p[(indx - v2 + 1) >> 1]) + LVFU(Dgrbsq1p[(indx - 2 - v1) >> 1]) + LVFU(Dgrbsq1p[(indx + 2 - v1) >> 1]) +
                                                                    LVFU(Dgrbsq1p[(indx - 2 + v1) >> 1]) + LVFU(Dgrbsq1p[(indx + 2 + v1) >> 1]) + LVFU(Dgrbsq1p[(indx + v2 - 1) >> 1]) + LVFU(Dgrbsq1p[(indx + v2 + 1) >> 1])))) + rbvarmv));

                        }

#else

                        for (int cc = 8 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc, indx1 = indx >> 1; cc < cc1 - 8; cc += 2, indx += 2, indx1++) {

                            //diagonal colour ratios
                            float crse = xmul2f(cfa[indx + m1]) / (eps + cfa[indx] + (cfa[indx + m2]));
                            float crnw = xmul2f(cfa[indx - m1]) / (eps + cfa[indx] + (cfa[indx - m2]));
                            float crne = xmul2f(cfa[indx + p1]) / (eps + cfa[indx] + (cfa[indx + p2]));
                            float crsw = xmul2f(cfa[indx - p1]) / (eps + cfa[indx] + (cfa[indx - p2]));
                            //colour differences in diagonal directions
                            float rbse, rbnw, rbne, rbsw;

                            //assign B/R at R/B sites
                            if (fabsf(1.f - crse) < arthresh) {
                                rbse = cfa[indx] * crse;    //use this if more precise diag interp is necessary
                            } else {
                                rbse = (cfa[indx + m1]) + xdiv2f(cfa[indx] - cfa[indx + m2]);
                            }

                            if (fabsf(1.f - crnw) < arthresh) {
                                rbnw = cfa[indx] * crnw;
                            } else {
                                rbnw = (cfa[indx - m1]) + xdiv2f(cfa[indx] - cfa[indx - m2]);
                            }

                            if (fabsf(1.f - crne) < arthresh) {
                                rbne = cfa[indx] * crne;
                            } else {
                                rbne = (cfa[indx + p1]) + xdiv2f(cfa[indx] - cfa[indx + p2]);
                            }

                            if (fabsf(1.f - crsw) < arthresh) {
                                rbsw = cfa[indx] * crsw;
                            } else {
                                rbsw = (cfa[indx - p1]) + xdiv2f(cfa[indx] - cfa[indx - p2]);
                            }

                            float wtse = eps + delm[indx1] + delm[(indx + m1) >> 1] + delm[(indx + m2) >> 1]; //same as for wtu,wtd,wtl,wtr
                            float wtnw = eps + delm[indx1] + delm[(indx - m1) >> 1] + delm[(indx - m2) >> 1];
                            float wtne = eps + delp[indx1] + delp[(indx + p1) >> 1] + delp[(indx + p2) >> 1];
                            float wtsw = eps + delp[indx1] + delp[(indx - p1) >> 1] + delp[(indx - p2) >> 1];


                            rbm[indx1] = (wtse * rbnw + wtnw * rbse) / (wtse + wtnw);
                            rbp[indx1] = (wtne * rbsw + wtsw * rbne) / (wtne + wtsw);

                            //variance of R-B in plus/minus directions
                            float rbvarm = epssq + (gausseven[0] * (Dgrbsq1m[(indx - v1) >> 1] + Dgrbsq1m[(indx - 1) >> 1] + Dgrbsq1m[(indx + 1) >> 1] + Dgrbsq1m[(indx + v1) >> 1]) +
                                                    gausseven[1] * (Dgrbsq1m[(indx - v2 - 1) >> 1] + Dgrbsq1m[(indx - v2 + 1) >> 1] + Dgrbsq1m[(indx - 2 - v1) >> 1] + Dgrbsq1m[(indx + 2 - v1) >> 1] +
                                                                    Dgrbsq1m[(indx - 2 + v1) >> 1] + Dgrbsq1m[(indx + 2 + v1) >> 1] + Dgrbsq1m[(indx + v2 - 1) >> 1] + Dgrbsq1m[(indx + v2 + 1) >> 1]));
                            pmwt[indx1] = rbvarm / ((epssq + (gausseven[0] * (Dgrbsq1p[(indx - v1) >> 1] + Dgrbsq1p[(indx - 1) >> 1] + Dgrbsq1p[(indx + 1) >> 1] + Dgrbsq1p[(indx + v1) >> 1]) +
                                                              gausseven[1] * (Dgrbsq1p[(indx - v2 - 1) >> 1] + Dgrbsq1p[(indx - v2 + 1) >> 1] + Dgrbsq1p[(indx - 2 - v1) >> 1] + Dgrbsq1p[(indx + 2 - v1) >> 1] +
                                                                      Dgrbsq1p[(indx - 2 + v1) >> 1] + Dgrbsq1p[(indx + 2 + v1) >> 1] + Dgrbsq1p[(indx + v2 - 1) >> 1] + Dgrbsq1p[(indx + v2 + 1) >> 1]))) + rbvarm);

                            //bound the interpolation in regions of high saturation

                            if (rbp[indx1] < cfa[indx]) {
                                if (xmul2f(rbp[indx1]) < cfa[indx]) {
                                    rbp[indx1] = median(rbp[indx1] , cfa[indx - p1], cfa[indx + p1]);
                                } else {
                                    float pwt = xmul2f(cfa[indx] - rbp[indx1]) / (eps + rbp[indx1] + cfa[indx]);
                                    rbp[indx1] = pwt * rbp[indx1] + (1.f - pwt) * median(rbp[indx1], cfa[indx - p1], cfa[indx + p1]);
                                }
                            }

                            if (rbm[indx1] < cfa[indx]) {
                                if (xmul2f(rbm[indx1]) < cfa[indx]) {
                                    rbm[indx1] = median(rbm[indx1] , cfa[indx - m1], cfa[indx + m1]);
                                } else {
                                    float mwt = xmul2f(cfa[indx] - rbm[indx1]) / (eps + rbm[indx1] + cfa[indx]);
                                    rbm[indx1] = mwt * rbm[indx1] + (1.f - mwt) * median(rbm[indx1], cfa[indx - m1], cfa[indx + m1]);
                                }
                            }

                            if (rbp[indx1] > clip_pt) {
                                rbp[indx1] = median(rbp[indx1], cfa[indx - p1], cfa[indx + p1]);
                            }

                            if (rbm[indx1] > clip_pt) {
                                rbm[indx1] = median(rbm[indx1], cfa[indx - m1], cfa[indx + m1]);
                            }
                        }

#endif
                    }

#ifdef __SSE2__
                    vfloat zd25v = F2V(0.25f);
#endif

                    for (int rr = 10; rr < rr1 - 10; rr++)
#ifdef __SSE2__
                        for (int indx = rr * ts + 10 + (fc(cfarray, rr, 2) & 1), indx1 = indx >> 1; indx < rr * ts + cc1 - 10; indx += 8, indx1 += 4) {

                            //first ask if one gets more directional discrimination from nearby B/R sites
                            vfloat pmwtaltv = zd25v * (LVFU(pmwt[(indx - m1) >> 1]) + LVFU(pmwt[(indx + p1) >> 1]) + LVFU(pmwt[(indx - p1) >> 1]) + LVFU(pmwt[(indx + m1) >> 1]));
                            vfloat tempv = LVFU(pmwt[indx1]);
                            tempv = vself(vmaskf_lt(vabsf(zd5v - tempv), vabsf(zd5v - pmwtaltv)), pmwtaltv, tempv);
                            STVFU(pmwt[indx1], tempv);
                            STVFU(rbint[indx1], zd5v * (LC2VFU(cfa[indx]) + vintpf(tempv, LVFU(rbp[indx1]), LVFU(rbm[indx1]))));
                        }

#else

                        for (int cc = 10 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc, indx1 = indx >> 1; cc < cc1 - 10; cc += 2, indx += 2, indx1++) {

                            //first ask if one gets more directional discrimination from nearby B/R sites
                            float pmwtalt = xdivf(pmwt[(indx - m1) >> 1] + pmwt[(indx + p1) >> 1] + pmwt[(indx - p1) >> 1] + pmwt[(indx + m1) >> 1], 2);

                            if (fabsf(0.5 - pmwt[indx1]) < fabsf(0.5 - pmwtalt)) {
                                pmwt[indx1] = pmwtalt;   //a better result was obtained from the neighbours
                            }

                            rbint[indx1] = xdiv2f(cfa[indx] + rbm[indx1] * (1.f - pmwt[indx1]) + rbp[indx1] * pmwt[indx1]); //this is R+B, interpolated
                        }

#endif

                    for (int rr = 12; rr < rr1 - 12; rr++)
#ifdef __SSE2__
                        for (int indx = rr * ts + 12 + (fc(cfarray, rr, 2) & 1), indx1 = indx >> 1; indx < rr * ts + cc1 - 12; indx += 8, indx1 += 4) {
                            vmask copymask = vmaskf_ge(vabsf(zd5v - LVFU(pmwt[indx1])), vabsf(zd5v - LVFU(hvwt[indx1])));

                            if(_mm_movemask_ps((vfloat)copymask)) { // if for any of the 4 pixels the condition is true, do the maths for all 4 pixels and mask the unused out at the end
                                //now interpolate G vertically/horizontally using R+B values
                                //unfortunately, since G interpolation cannot be done diagonally this may lead to colour shifts
                                //colour ratios for G interpolation
                                vfloat rbintv = LVFU(rbint[indx1]);

                                //interpolated G via adaptive ratios or Hamilton-Adams in each cardinal direction
                                vfloat cruv = vmul2f(LC2VFU(cfa[indx - v1])) / (epsv + rbintv + LVFU(rbint[(indx1 - v1)]));
                                vfloat guv = rbintv * cruv;
                                vfloat gu2v = LC2VFU(cfa[indx - v1]) + zd5v * (rbintv - LVFU(rbint[(indx1 - v1)]));
                                guv = vself(vmaskf_lt(vabsf(onev - cruv), arthreshv), guv, gu2v);

                                vfloat crdv = vmul2f(LC2VFU(cfa[indx + v1])) / (epsv + rbintv + LVFU(rbint[(indx1 + v1)]));
                                vfloat gdv = rbintv * crdv;
                                vfloat gd2v = LC2VFU(cfa[indx + v1]) + zd5v * (rbintv - LVFU(rbint[(indx1 + v1)]));
                                gdv = vself(vmaskf_lt(vabsf(onev - crdv), arthreshv), gdv, gd2v);

                                vfloat Gintvv = (LC2VFU(dirwts0[indx - v1]) * gdv + LC2VFU(dirwts0[indx + v1]) * guv) / (LC2VFU(dirwts0[indx + v1]) + LC2VFU(dirwts0[indx - v1]));
                                vfloat Gint1v = median(Gintvv , LC2VFU(cfa[indx - v1]), LC2VFU(cfa[indx + v1]));
                                vfloat vwtv = vmul2f(rbintv - Gintvv) / (epsv + Gintvv + rbintv);
                                vfloat Gint2v = vintpf(vwtv, Gintvv, Gint1v);
                                Gint1v = vself(vmaskf_lt(vmul2f(Gintvv), rbintv), Gint1v, Gint2v);
                                Gintvv = vself(vmaskf_lt(Gintvv, rbintv), Gint1v, Gintvv);
                                Gintvv = vself(vmaskf_gt(Gintvv, clip_ptv), median(Gintvv, LC2VFU(cfa[indx - v1]), LC2VFU(cfa[indx + v1])), Gintvv);

                                vfloat crlv = vmul2f(LC2VFU(cfa[indx - 1])) / (epsv + rbintv + LVFU(rbint[(indx1 - 1)]));
                                vfloat glv = rbintv * crlv;
                                vfloat gl2v = LC2VFU(cfa[indx - 1]) + zd5v * (rbintv - LVFU(rbint[(indx1 - 1)]));
                                glv = vself(vmaskf_lt(vabsf(onev - crlv), arthreshv), glv, gl2v);

                                vfloat crrv = vmul2f(LC2VFU(cfa[indx + 1])) / (epsv + rbintv + LVFU(rbint[(indx1 + 1)]));
                                vfloat grv = rbintv * crrv;
                                vfloat gr2v = LC2VFU(cfa[indx + 1]) + zd5v * (rbintv - LVFU(rbint[(indx1 + 1)]));
                                grv = vself(vmaskf_lt(vabsf(onev - crrv), arthreshv), grv, gr2v);

                                vfloat Ginthv = (LC2VFU(dirwts1[indx - 1]) * grv + LC2VFU(dirwts1[indx + 1]) * glv) / (LC2VFU(dirwts1[indx - 1]) + LC2VFU(dirwts1[indx + 1]));
                                vfloat Gint1h = median(Ginthv , LC2VFU(cfa[indx - 1]), LC2VFU(cfa[indx + 1]));
                                vfloat hwtv = vmul2f(rbintv - Ginthv) / (epsv + Ginthv + rbintv);
                                vfloat Gint2h = vintpf(hwtv, Ginthv, Gint1h);
                                Gint1h = vself(vmaskf_lt(vmul2f(Ginthv), rbintv), Gint1h, Gint2h);
                                Ginthv = vself(vmaskf_lt(Ginthv, rbintv), Gint1h, Ginthv);
                                Ginthv = vself(vmaskf_gt(Ginthv, clip_ptv), median(Ginthv, LC2VFU(cfa[indx - 1]), LC2VFU(cfa[indx + 1])), Ginthv);

                                vfloat greenv = vself(copymask, vintpf(LVFU(hvwt[indx1]), Gintvv, Ginthv), LC2VFU(rgbgreen[indx]));
                                STC2VFU(rgbgreen[indx], greenv);

                                STVFU(Dgrb[0][indx1], vself(copymask, greenv - LC2VFU(cfa[indx]), LVFU(Dgrb[0][indx1])));
                            }
                        }

#else

                        for (int cc = 12 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc, indx1 = indx >> 1; cc < cc1 - 12; cc += 2, indx += 2, indx1++) {

                            if (fabsf(0.5 - pmwt[indx >> 1]) < fabsf(0.5 - hvwt[indx >> 1]) ) {
                                continue;
                            }

                            //now interpolate G vertically/horizontally using R+B values
                            //unfortunately, since G interpolation cannot be done diagonally this may lead to colour shifts

                            //colour ratios for G interpolation
                            float cru = cfa[indx - v1] * 2.0 / (eps + rbint[indx1] + rbint[(indx1 - v1)]);
                            float crd = cfa[indx + v1] * 2.0 / (eps + rbint[indx1] + rbint[(indx1 + v1)]);
                            float crl = cfa[indx - 1] * 2.0 / (eps + rbint[indx1] + rbint[(indx1 - 1)]);
                            float crr = cfa[indx + 1] * 2.0 / (eps + rbint[indx1] + rbint[(indx1 + 1)]);

                            //interpolation of G in four directions
                            float gu, gd, gl, gr;

                            //interpolated G via adaptive ratios or Hamilton-Adams in each cardinal direction
                            if (fabsf(1.f - cru) < arthresh) {
                                gu = rbint[indx1] * cru;
                            } else {
                                gu = cfa[indx - v1] + xdiv2f(rbint[indx1] - rbint[(indx1 - v1)]);
                            }

                            if (fabsf(1.f - crd) < arthresh) {
                                gd = rbint[indx1] * crd;
                            } else {
                                gd = cfa[indx + v1] + xdiv2f(rbint[indx1] - rbint[(indx1 + v1)]);
                            }

                            if (fabsf(1.f - crl) < arthresh) {
                                gl = rbint[indx1] * crl;
                            } else {
                                gl = cfa[indx - 1] + xdiv2f(rbint[indx1] - rbint[(indx1 - 1)]);
                            }

                            if (fabsf(1.f - crr) < arthresh) {
                                gr = rbint[indx1] * crr;
                            } else {
                                gr = cfa[indx + 1] + xdiv2f(rbint[indx1] - rbint[(indx1 + 1)]);
                            }

                            //interpolated G via adaptive weights of cardinal evaluations
                            float Gintv = (dirwts0[indx - v1] * gd + dirwts0[indx + v1] * gu) / (dirwts0[indx + v1] + dirwts0[indx - v1]);
                            float Ginth = (dirwts1[indx - 1] * gr + dirwts1[indx + 1] * gl) / (dirwts1[indx - 1] + dirwts1[indx + 1]);

                            //bound the interpolation in regions of high saturation
                            if (Gintv < rbint[indx1]) {
                                if (2 * Gintv < rbint[indx1]) {
                                    Gintv = median(Gintv , cfa[indx - v1], cfa[indx + v1]);
                                } else {
                                    float vwt = 2.0 * (rbint[indx1] - Gintv) / (eps + Gintv + rbint[indx1]);
                                    Gintv = vwt * Gintv + (1.f - vwt) * median(Gintv, cfa[indx - v1], cfa[indx + v1]);
                                }
                            }

                            if (Ginth < rbint[indx1]) {
                                if (2 * Ginth < rbint[indx1]) {
                                    Ginth = median(Ginth , cfa[indx - 1], cfa[indx + 1]);
                                } else {
                                    float hwt = 2.0 * (rbint[indx1] - Ginth) / (eps + Ginth + rbint[indx1]);
                                    Ginth = hwt * Ginth + (1.f - hwt) * median(Ginth, cfa[indx - 1], cfa[indx + 1]);
                                }
                            }

                            if (Ginth > clip_pt) {
                                Ginth = median(Ginth, cfa[indx - 1], cfa[indx + 1]);
                            }

                            if (Gintv > clip_pt) {
                                Gintv = median(Gintv, cfa[indx - v1], cfa[indx + v1]);
                            }

                            rgbgreen[indx] = Ginth * (1.f - hvwt[indx1]) + Gintv * hvwt[indx1];
                            Dgrb[0][indx >> 1] = rgbgreen[indx] - cfa[indx];
                        }

#endif

                    //end of diagonal interpolation correction

                    //fancy chrominance interpolation
                    //(ey,ex) is location of R site
                    for (int rr = 13 - ey; rr < rr1 - 12; rr += 2)
                        for (int indx1 = (rr * ts + 13 - ex) >> 1; indx1 < (rr * ts + cc1 - 12) >> 1; indx1++) { //B coset
                            Dgrb[1][indx1] = Dgrb[0][indx1]; //split out G-B from G-R
                            Dgrb[0][indx1] = 0;
                        }

#ifdef __SSE2__
                    vfloat oned325v = F2V( 1.325f );
                    vfloat zd175v = F2V( 0.175f );
                    vfloat zd075v = F2V( 0.075f );
#endif

                    for (int rr = 14; rr < rr1 - 14; rr++)
#ifdef __SSE2__
                        for (int cc = 14 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc, c = 1 - fc(cfarray, rr, cc) / 2; cc < cc1 - 14; cc += 8, indx += 8) {
                            vfloat tempv = epsv + vabsf(LVFU(Dgrb[c][(indx - m1) >> 1]) - LVFU(Dgrb[c][(indx + m1) >> 1]));
                            vfloat temp2v = epsv + vabsf(LVFU(Dgrb[c][(indx + p1) >> 1]) - LVFU(Dgrb[c][(indx - p1) >> 1]));
                            vfloat wtnwv = onev / (tempv + vabsf(LVFU(Dgrb[c][(indx - m1) >> 1]) - LVFU(Dgrb[c][(indx - m3) >> 1])) + vabsf(LVFU(Dgrb[c][(indx + m1) >> 1]) - LVFU(Dgrb[c][(indx - m3) >> 1])));
                            vfloat wtnev = onev / (temp2v + vabsf(LVFU(Dgrb[c][(indx + p1) >> 1]) - LVFU(Dgrb[c][(indx + p3) >> 1])) + vabsf(LVFU(Dgrb[c][(indx - p1) >> 1]) - LVFU(Dgrb[c][(indx + p3) >> 1])));
                            vfloat wtswv = onev / (temp2v + vabsf(LVFU(Dgrb[c][(indx - p1) >> 1]) - LVFU(Dgrb[c][(indx + m3) >> 1])) + vabsf(LVFU(Dgrb[c][(indx + p1) >> 1]) - LVFU(Dgrb[c][(indx - p3) >> 1])));
                            vfloat wtsev = onev / (tempv + vabsf(LVFU(Dgrb[c][(indx + m1) >> 1]) - LVFU(Dgrb[c][(indx - p3) >> 1])) + vabsf(LVFU(Dgrb[c][(indx - m1) >> 1]) - LVFU(Dgrb[c][(indx + m3) >> 1])));

                            STVFU(Dgrb[c][indx >> 1], (wtnwv * (oned325v * LVFU(Dgrb[c][(indx - m1) >> 1]) - zd175v * LVFU(Dgrb[c][(indx - m3) >> 1]) - zd075v * (LVFU(Dgrb[c][(indx - m1 - 2) >> 1]) + LVFU(Dgrb[c][(indx - m1 - v2) >> 1])) ) +
                                                       wtnev * (oned325v * LVFU(Dgrb[c][(indx + p1) >> 1]) - zd175v * LVFU(Dgrb[c][(indx + p3) >> 1]) - zd075v * (LVFU(Dgrb[c][(indx + p1 + 2) >> 1]) + LVFU(Dgrb[c][(indx + p1 + v2) >> 1])) ) +
                                                       wtswv * (oned325v * LVFU(Dgrb[c][(indx - p1) >> 1]) - zd175v * LVFU(Dgrb[c][(indx - p3) >> 1]) - zd075v * (LVFU(Dgrb[c][(indx - p1 - 2) >> 1]) + LVFU(Dgrb[c][(indx - p1 - v2) >> 1])) ) +
                                                       wtsev * (oned325v * LVFU(Dgrb[c][(indx + m1) >> 1]) - zd175v * LVFU(Dgrb[c][(indx + m3) >> 1]) - zd075v * (LVFU(Dgrb[c][(indx + m1 + 2) >> 1]) + LVFU(Dgrb[c][(indx + m1 + v2) >> 1])) )) / (wtnwv + wtnev + wtswv + wtsev));
                        }

#else

                        for (int cc = 14 + (fc(cfarray, rr, 2) & 1), indx = rr * ts + cc, c = 1 - fc(cfarray, rr, cc) / 2; cc < cc1 - 14; cc += 2, indx += 2) {
                            float wtnw = 1.f / (eps + fabsf(Dgrb[c][(indx - m1) >> 1] - Dgrb[c][(indx + m1) >> 1]) + fabsf(Dgrb[c][(indx - m1) >> 1] - Dgrb[c][(indx - m3) >> 1]) + fabsf(Dgrb[c][(indx + m1) >> 1] - Dgrb[c][(indx - m3) >> 1]));
                            float wtne = 1.f / (eps + fabsf(Dgrb[c][(indx + p1) >> 1] - Dgrb[c][(indx - p1) >> 1]) + fabsf(Dgrb[c][(indx + p1) >> 1] - Dgrb[c][(indx + p3) >> 1]) + fabsf(Dgrb[c][(indx - p1) >> 1] - Dgrb[c][(indx + p3) >> 1]));
                            float wtsw = 1.f / (eps + fabsf(Dgrb[c][(indx - p1) >> 1] - Dgrb[c][(indx + p1) >> 1]) + fabsf(Dgrb[c][(indx - p1) >> 1] - Dgrb[c][(indx + m3) >> 1]) + fabsf(Dgrb[c][(indx + p1) >> 1] - Dgrb[c][(indx - p3) >> 1]));
                            float wtse = 1.f / (eps + fabsf(Dgrb[c][(indx + m1) >> 1] - Dgrb[c][(indx - m1) >> 1]) + fabsf(Dgrb[c][(indx + m1) >> 1] - Dgrb[c][(indx - p3) >> 1]) + fabsf(Dgrb[c][(indx - m1) >> 1] - Dgrb[c][(indx + m3) >> 1]));

                            Dgrb[c][indx >> 1] = (wtnw * (1.325f * Dgrb[c][(indx - m1) >> 1] - 0.175f * Dgrb[c][(indx - m3) >> 1] - 0.075f * Dgrb[c][(indx - m1 - 2) >> 1] - 0.075f * Dgrb[c][(indx - m1 - v2) >> 1] ) +
                                                  wtne * (1.325f * Dgrb[c][(indx + p1) >> 1] - 0.175f * Dgrb[c][(indx + p3) >> 1] - 0.075f * Dgrb[c][(indx + p1 + 2) >> 1] - 0.075f * Dgrb[c][(indx + p1 + v2) >> 1] ) +
                                                  wtsw * (1.325f * Dgrb[c][(indx - p1) >> 1] - 0.175f * Dgrb[c][(indx - p3) >> 1] - 0.075f * Dgrb[c][(indx - p1 - 2) >> 1] - 0.075f * Dgrb[c][(indx - p1 - v2) >> 1] ) +
                                                  wtse * (1.325f * Dgrb[c][(indx + m1) >> 1] - 0.175f * Dgrb[c][(indx + m3) >> 1] - 0.075f * Dgrb[c][(indx + m1 + 2) >> 1] - 0.075f * Dgrb[c][(indx + m1 + v2) >> 1] )) / (wtnw + wtne + wtsw + wtse);
                        }

#endif

#ifdef __SSE2__
                    int offset;
                    vfloat twov = F2V(2.f);
                    vfloat coutscalev = F2V(outputScale);
                    vmask selmask;

                    if((fc(cfarray, 16, 2) & 1) == 1) {
                        selmask = _mm_set_epi32(0xffffffff, 0, 0xffffffff, 0);
                        offset = 1;
                    } else {
                        selmask = _mm_set_epi32(0, 0xffffffff, 0, 0xffffffff);
                        offset = 0;
                    }

#endif

                    for (int rr = 16; rr < rr1 - 16; rr++) {
                        int row = rr + top;
                        int col = left + 16;
                        int indx = rr * ts + 16;
#ifdef __SSE2__
                        offset = 1 - offset;
                        selmask = vnotm(selmask);

                        for (; indx < rr * ts + cc1 - 18 - (cc1 & 1); indx += 4, col += 4) {
                            vfloat greenv = LVF(rgbgreen[indx]);
                            vfloat temp00v = vdup(LVFU(hvwt[(indx - v1) >> 1]));
                            vfloat temp01v = vdup(LVFU(hvwt[(indx + v1) >> 1]));
                            vfloat tempv =  onev / (temp00v + twov - vdup(LVFU(hvwt[(indx + 1 + offset) >> 1])) - vdup(LVFU(hvwt[(indx - 1 + offset) >> 1])) + temp01v);

                            vfloat redv1  = greenv - (temp00v * vdup(LVFU(Dgrb[0][(indx - v1) >> 1])) + (onev - vdup(LVFU(hvwt[(indx + 1 + offset) >> 1]))) * vdup(LVFU(Dgrb[0][(indx + 1 + offset) >> 1])) + (onev - vdup(LVFU(hvwt[(indx - 1 + offset) >> 1]))) * vdup(LVFU(Dgrb[0][(indx - 1 + offset) >> 1])) + temp01v * vdup(LVFU(Dgrb[0][(indx + v1) >> 1]))) * tempv;
                            vfloat bluev1 = greenv - (temp00v * vdup(LVFU(Dgrb[1][(indx - v1) >> 1])) + (onev - vdup(LVFU(hvwt[(indx + 1 + offset) >> 1]))) * vdup(LVFU(Dgrb[1][(indx + 1 + offset) >> 1])) + (onev - vdup(LVFU(hvwt[(indx - 1 + offset) >> 1]))) * vdup(LVFU(Dgrb[1][(indx - 1 + offset) >> 1])) + temp01v * vdup(LVFU(Dgrb[1][(indx + v1) >> 1]))) * tempv;
                            vfloat redv2  = greenv - vdup(LVFU(Dgrb[0][indx >> 1]));
                            vfloat bluev2 = greenv - vdup(LVFU(Dgrb[1][indx >> 1]));
                            STVFU(red[row][col], coutscalev * vself(selmask, redv1, redv2));
                            STVFU(blue[row][col], coutscalev * vself(selmask, bluev1, bluev2));
                        }

                        if(offset == 0) {
                            for (; indx < rr * ts + cc1 - 16 - (cc1 & 1); indx++, col++) {
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);

                                indx++;
                                col++;
                                red[row][col] = outputScale * (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);
                            }

                            if(cc1 & 1) { // width of tile is odd
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);
                            }
                        } else {
                            for (; indx < rr * ts + cc1 - 16 - (cc1 & 1); indx++, col++) {
                                red[row][col] = outputScale * (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);

                                indx++;
                                col++;
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);
                            }

                            if(cc1 & 1) { // width of tile is odd
                                red[row][col] = outputScale * (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);
                            }
                        }

#else

                        if((fc(cfarray, rr, 2) & 1) == 1) {
                            for (; indx < rr * ts + cc1 - 16 - (cc1 & 1); indx++, col++) {
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);

                                indx++;
                                col++;
                                red[row][col] = outputScale* (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);
                            }

                            if(cc1 & 1) { // width of tile is odd
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);
                            }
                        } else {
                            for (; indx < rr * ts + cc1 - 16 - (cc1 & 1); indx++, col++) {
                                red[row][col] = outputScale * (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);

                                indx++;
                                col++;
                                float temp =  1.f / (hvwt[(indx - v1) >> 1] + 2.f - hvwt[(indx + 1) >> 1] - hvwt[(indx - 1) >> 1] + hvwt[(indx + v1) >> 1]);
                                red[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[0][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[0][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[0][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[0][(indx + v1) >> 1]) *
                                                            temp);
                                blue[row][col] = outputScale * (rgbgreen[indx] - ((hvwt[(indx - v1) >> 1]) * Dgrb[1][(indx - v1) >> 1] + (1.f - hvwt[(indx + 1) >> 1]) * Dgrb[1][(indx + 1) >> 1] + (1.f - hvwt[(indx - 1) >> 1]) * Dgrb[1][(indx - 1) >> 1] + (hvwt[(indx + v1) >> 1]) * Dgrb[1][(indx + v1) >> 1]) *
                                                             temp);
                            }

                            if(cc1 & 1) { // width of tile is odd
                                red[row][col] = outputScale * (rgbgreen[indx] - Dgrb[0][indx >> 1]);
                                blue[row][col] = outputScale * (rgbgreen[indx] - Dgrb[1][indx >> 1]);
                            }
                        }

#endif
                    }

                    // copy smoothed results back to image matrix
                    for (int rr = 16; rr < rr1 - 16; rr++) {
                        int row = rr + top;
                        int cc = 16;
#ifdef __SSE2__

                        for (; cc < cc1 - 19; cc += 4) {
                            STVFU(green[row][cc + left], LVF(rgbgreen[rr * ts + cc]) * coutscalev);
                        }

#endif

                        for (; cc < cc1 - 16; cc++) {
                            green[row][cc + left] = outputScale * rgbgreen[rr * ts + cc];
                        }
                    }

                    progresscounter++;

                    if(progresscounter % 32 == 0) {
#ifdef _OPENMP
                        #pragma omp critical (amazeprogress)
#endif
                        {
                            progress += 32.0 * SQR(ts - 32) / (height * width);
                            progress = std::min(progress, 1.0);
                            setProgCancel(progress);
                        }
                    }
                }
            }  //end of main loop
        }
        // clean up
        if (buffer) {
            free(buffer);
        }
    }
    if(border < 4 && rc == RP_NO_ERROR) {
        rc = bayerborder_demosaic(width, height, 3, rawData, red, green, blue, cfarray);
    }

    setProgCancel(1.0);

    return rc;
}

/*
 *  This file is part of RawTherapee.
 *
 *  Copyright (c) 2004-2010 Gabor Horvath <hgabor@rawtherapee.com>
 *
 *  RawTherapee is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  RawTherapee is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with RawTherapee.  If not, see <http://www.gnu.org/licenses/>.
 */
#include <algorithm>

/*
 * This file is part of librtprocess.
 *
 * Copyright (c) 2018 Carlo Vaccari
 * Copyright (c) 2019 Ingo Weyrich
 *
 * librtprocess is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the license, or
 * (at your option) any later version.
 *
 * librtprocess is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with librtprocess.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <iostream>

namespace librtprocess {

inline int fc(const unsigned cfa[6][6], unsigned row,  unsigned col) {
    return cfa[row % 6][col % 6];
}

inline bool isgreen(const  unsigned cfa[6][6], unsigned row,  unsigned col) {
    return cfa[row % 3][col % 3] & 1;
}

inline bool validateXtransCfa(const  unsigned cfa[6][6]) {
    // rough check for xtrans cfa correctness, to be completed
    int count[3] = {};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            ++count[cfa[i][j]];
        }
    }
    // xtrans 6x6 grid always has 8 reds, 20 greens and 8 blues
    if(count[0] == 8 && count[2] == 8 && count[1] == 20) {
        bool perRoworColumn = true;
        // for each row/column of xtrans 6x6 grid the following has to be valid
        // 1) number of reds == number of blues
        // 2) number of reds is either one or two
        // 3) number of reds + number of greens + number of blues == 6
        // First check rows
        for (int i = 0; i < 6; ++i) {
            int countpr[3] = {};
            for (int j = 0; j < 6; ++j) {
                ++countpr[cfa[i][j]];
            }
            if (countpr[0] != countpr[2] || countpr[0] < 1 || countpr[0] > 2 || (countpr[1] + 2 * countpr[0] != 6)) {
                perRoworColumn = false;
                break;
            }
        }
        if (perRoworColumn) {
            // Rows are valid, check columns
            for (int i = 0; i < 6; ++i) {
                int countpc[3] = {};
                for (int j = 0; j < 6; ++j) {
                    ++countpc[cfa[j][i]];
                }
                if (countpc[0] != countpc[2] || countpc[0] < 1 || countpc[0] > 2 || (countpc[1] + 2 * countpc[0] != 6)) {
                    perRoworColumn = false;
                    break;
                }
            }
            if (perRoworColumn) {
                // Columns are also valid
                // now check green neighborhood
                bool checkGreens = true;
                for (int i = 1; i < 5; ++i) {
                    for (int j = 1; j < 5; ++j) {
                        if (cfa[i][j] == 1) {
                            // for each cross around a green pixel the following has to be valid
                            // 1) number of reds == number blues
                            // 2) number of reds is either one or two
                            // 3) if number of reds is two, then right and left pixel of cross must have same color
                            int lcount[3] = {};
                            lcount[cfa[i - 1][j]]++;
                            lcount[cfa[i + 1][j]]++;
                            lcount[cfa[i][j - 1]]++;
                            lcount[cfa[i][j + 1]]++;
                            if (lcount[0] != lcount[2] || (lcount[0] != 1 && lcount[0] != 2) || (lcount[0] == 2 && cfa[i][j - 1] != cfa[i][j + 1])) {
                                checkGreens = false;
                                break;
                            }
                        }
                    }
                    if (!checkGreens) {
                        break;
                    }
                }
                if (checkGreens) {
                    return true;
                }
            }
        }
    }
    
    std::cerr << "librtprocess : Wrong color filter for xtrans array: " << std::endl;
    for (int i = 0; i < 6; ++i) {
        std::cerr << cfa[i][0] << " " << cfa[i][1] << " " << cfa[i][2] << " " << cfa[i][3] << " " << cfa[i][4] << " " << cfa[i][5] << std::endl;
    }

    return false;
}
}


using namespace librtprocess;

rpError bayerborder_demosaic(int winw, int winh, int lborders, const float * const *rawData, float **red, float **green, float **blue, const unsigned cfarray[2][2])
{
    BENCHFUN
    if (!validateBayerCfa(3, cfarray)) {
        return RP_WRONG_CFA;
    }

    int bord = lborders;
    int width = winw;
    int height = winh;

    for (int i = 0; i < height; i++) {

        float sum[6];

        for (int j = 0; j < bord; j++) { //first few columns
            for (int c = 0; c < 6; c++) {
                sum[c] = 0;
            }

            for (int i1 = i - 1; i1 < i + 2; i1++)
                for (int j1 = j - 1; j1 < j + 2; j1++) {
                    if ((i1 > -1) && (i1 < height) && (j1 > -1)) {
                        int c = fc(cfarray, i1, j1);
                        sum[c] += rawData[i1][j1];
                        sum[c + 3]++;
                    }
                }

            int c = fc(cfarray, i, j);

            if (c == 1) {
                red[i][j] = sum[0] / sum[3];
                green[i][j] = rawData[i][j];
                blue[i][j] = sum[2] / sum[5];
            } else {
                green[i][j] = sum[1] / sum[4];

                if (c == 0) {
                    red[i][j] = rawData[i][j];
                    blue[i][j] = sum[2] / sum[5];
                } else {
                    red[i][j] = sum[0] / sum[3];
                    blue[i][j] = rawData[i][j];
                }
            }
        }//j

        for (int j = width - bord; j < width; j++) { //last few columns
            for (int c = 0; c < 6; c++) {
                sum[c] = 0;
            }

            for (int i1 = i - 1; i1 < i + 2; i1++)
                for (int j1 = j - 1; j1 < j + 2; j1++) {
                    if ((i1 > -1) && (i1 < height ) && (j1 < width)) {
                        int c = fc(cfarray, i1, j1);
                        sum[c] += rawData[i1][j1];
                        sum[c + 3]++;
                    }
                }

            int c = fc(cfarray, i, j);

            if (c == 1) {
                red[i][j] = sum[0] / sum[3];
                green[i][j] = rawData[i][j];
                blue[i][j] = sum[2] / sum[5];
            } else {
                green[i][j] = sum[1] / sum[4];

                if (c == 0) {
                    red[i][j] = rawData[i][j];
                    blue[i][j] = sum[2] / sum[5];
                } else {
                    red[i][j] = sum[0] / sum[3];
                    blue[i][j] = rawData[i][j];
                }
            }
        }//j
    }//i

    for (int i = 0; i < bord; i++) {

        float sum[6];

        for (int j = bord; j < width - bord; j++) { //first few rows
            for (int c = 0; c < 6; c++) {
                sum[c] = 0;
            }

            for (int i1 = i - 1; i1 < i + 2; i1++)
                for (int j1 = j - 1; j1 < j + 2; j1++) {
                    if ((i1 > -1) && (i1 < height) && (j1 > -1)) {
                        int c = fc(cfarray, i1, j1);
                        sum[c] += rawData[i1][j1];
                        sum[c + 3]++;
                    }
                }

            int c = fc(cfarray, i, j);

            if (c == 1) {
                red[i][j] = sum[0] / sum[3];
                green[i][j] = rawData[i][j];
                blue[i][j] = sum[2] / sum[5];
            } else {
                green[i][j] = sum[1] / sum[4];

                if (c == 0) {
                    red[i][j] = rawData[i][j];
                    blue[i][j] = sum[2] / sum[5];
                } else {
                    red[i][j] = sum[0] / sum[3];
                    blue[i][j] = rawData[i][j];
                }
            }
        }//j
    }

    for (int i = height - bord; i < height; i++) {

        float sum[6];

        for (int j = bord; j < width - bord; j++) { //last few rows
            for (int c = 0; c < 6; c++) {
                sum[c] = 0;
            }

            for (int i1 = i - 1; i1 < i + 2; i1++)
                for (int j1 = j - 1; j1 < j + 2; j1++) {
                    if ((i1 > -1) && (i1 < height) && (j1 < width)) {
                        int c = fc(cfarray, i1, j1);
                        sum[c] += rawData[i1][j1];
                        sum[c + 3]++;
                    }
                }

            int c = fc(cfarray, i, j);

            if (c == 1) {
                red[i][j] = sum[0] / sum[3];
                green[i][j] = rawData[i][j];
                blue[i][j] = sum[2] / sum[5];
            } else {
                green[i][j] = sum[1] / sum[4];

                if (c == 0) {
                    red[i][j] = rawData[i][j];
                    blue[i][j] = sum[2] / sum[5];
                } else {
                    red[i][j] = sum[0] / sum[3];
                    blue[i][j] = rawData[i][j];
                }
            }
        }//j
    }

    return RP_NO_ERROR;
}

void xtransborder_demosaic(int winw, int winh, int border, const float * const *rawData, float **red, float **green, float **blue, const unsigned xtrans[6][6])
{
    BENCHFUN
    const int height = winh, width = winw;

    const float weight[3][3] = {
                                {0.25f, 0.5f, 0.25f},
                                {0.5f,  0.f,  0.5f},
                                {0.25f, 0.5f, 0.25f}
                               };

    for (int row = 0; row < height; row++) {
        for (int col = 0; col < width; col++) {
            if (col == border && row >= border && row < height - border) {
                col = width - border;
            }

            float sum[6] = {0.f};

            for (int y = std::max(0, row - 1), v = row == 0 ? 0 : -1; y <= std::min(row + 1, height - 1); y++, v++)
                for (int x = std::max(0, col - 1), h = col == 0 ? 0 : -1; x <= std::min(col + 1, width - 1); x++, h++) {
                    int f = fc(xtrans, y, x);
                    sum[f] += rawData[y][x] * weight[v + 1][h + 1];
                    sum[f + 3] += weight[v + 1][h + 1];
                }

            switch(fc(xtrans, row, col)) {
                case 0:
                    red[row][col] = rawData[row][col];
                    green[row][col] = (sum[1] / sum[4]);
                    blue[row][col] = (sum[2] / sum[5]);
                    break;

                case 1:
                    if(sum[3] == 0.f) { // at the 4 corner pixels it can happen, that we have only green pixels in 2x2 area
                        red[row][col] = green[row][col] = blue[row][col] = rawData[row][col];
                    } else {
                        red[row][col] = (sum[0] / sum[3]);
                        green[row][col] = rawData[row][col];
                        blue[row][col] = (sum[2] / sum[5]);
                    }

                    break;

                case 2:
                    red[row][col] = (sum[0] / sum[3]);
                    green[row][col] = (sum[1] / sum[4]);
                    blue[row][col] = rawData[row][col];
            }
        }
    }
}


// ---------------- Interfaz Rcpp ----------------
#include <cmath>
#include <vector>

// raw:       mosaico RGGB en sRGB, valores en [0, 1].
// clip:      recorta la salida a [0, 1].
// sigma:     sin uso; se mantiene por compatibilidad de la llamada.
// linearize: true = interpola en RGB lineal y vuelve a codificar.
// init_gain: AMaZE considera saturados los valores próximos a 1/init_gain.
// [[Rcpp::export]]
Rcpp::NumericVector amaze_rggb_cpp(
    Rcpp::NumericMatrix raw,
    bool clip = true,
    double sigma = 0.05,
    bool linearize = false,
    double init_gain = 1.0) {

  (void) sigma;
  const int h = raw.nrow(), w = raw.ncol();

  if (h < 34 || w < 34 || h % 2 || w % 2) {
    Rcpp::stop("La matriz RGGB debe tener dimensiones pares y al menos 34x34.");
  }
  if (!std::isfinite(init_gain) || init_gain <= 0.0) {
    Rcpp::stop("init_gain debe ser un valor positivo.");
  }

  const float scale = 65535.f;
  std::vector<float> in(static_cast<size_t>(h) * w), r(in), g(in), b(in);
  std::vector<float*> pin(h), pr(h), pg(h), pb(h);

  for (int i = 0; i < h; ++i) {
    pin[i] = &in[static_cast<size_t>(i) * w];
    pr[i]  = &r[static_cast<size_t>(i) * w];
    pg[i]  = &g[static_cast<size_t>(i) * w];
    pb[i]  = &b[static_cast<size_t>(i) * w];
    for (int j = 0; j < w; ++j) {
      double v = raw(i, j);
      if (!std::isfinite(v) || v < 0.0 || v > 1.0) {
        Rcpp::stop("Los valores de entrada deben ser finitos y estar entre 0 y 1.");
      }
      if (linearize)
        v = (v <= 0.04045) ? v / 12.92 : std::pow((v + 0.055) / 1.055, 2.4);
      pin[i][j] = static_cast<float>(v) * scale;
    }
  }

  const unsigned cfa[2][2] = {{0, 1}, {1, 2}};
  const rpError rc = amaze_demosaic(
      w, h, 0, 0, w, h, pin.data(), pr.data(), pg.data(), pb.data(), cfa,
      [](double) { return false; }, init_gain, 0, scale, scale);

  if (rc != RP_NO_ERROR) Rcpp::stop("AMaZE ha fallado (código %d).", static_cast<int>(rc));

  Rcpp::NumericVector out(h * w * 3);
  const std::vector<float>* ch[3] = {&r, &g, &b};

  for (int k = 0; k < 3; ++k)
    for (int j = 0; j < w; ++j)
      for (int i = 0; i < h; ++i) {
        double v = (*ch[k])[static_cast<size_t>(i) * w + j] / scale;
        if (linearize)
          v = (v <= 0.0031308) ? 12.92 * v : 1.055 * std::pow(v, 1.0 / 2.4) - 0.055;
        if (clip) v = std::min(1.0, std::max(0.0, v));
        out[i + h * j + h * w * k] = v;
      }

  out.attr("dim") = Rcpp::Dimension(h, w, 3);
  return out;
}