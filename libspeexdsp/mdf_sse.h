/* Copyright (C) 2003-2008 Jean-Marc Valin
 * Copyright (C) 2026 SpeexDSP contributors
 */
/**
   @file mdf_sse.h
   @brief SSE floating-point kernels for the MDF acoustic echo canceller
*/
/*
   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions
   are met:

   - Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions and the following disclaimer in the
   documentation and/or other materials provided with the distribution.

   - Neither the name of the Xiph.org Foundation nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
   A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE FOUNDATION OR
   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#ifndef MDF_SSE_H
#define MDF_SSE_H

#include <xmmintrin.h>

#define OVERRIDE_MDF_RESIDUAL_WINDOW
static inline void mdf_residual_window(spx_word16_t *y, const spx_word16_t *window, const spx_word16_t *last_y, int N)
{
   int i = 0;
   for (; i + 3 < N; i += 4)
      _mm_storeu_ps(y + i, _mm_mul_ps(_mm_loadu_ps(window + i), _mm_loadu_ps(last_y + i)));
   for (; i < N; i++)
      y[i] = window[i] * last_y[i];
}

#define OVERRIDE_POWER_SPECTRUM
static inline void power_spectrum(const spx_word16_t *X, spx_word32_t *ps, int N)
{
   int i, j;
   ps[0] = X[0] * X[0];
   for (i = 1, j = 1; i + 7 < N - 1; i += 8, j += 4)
   {
      __m128 x0 = _mm_loadu_ps(X + i);
      __m128 x1 = _mm_loadu_ps(X + i + 4);
      __m128 xr = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(2, 0, 2, 0));
      __m128 xi = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(3, 1, 3, 1));
      _mm_storeu_ps(ps + j, _mm_add_ps(_mm_mul_ps(xr, xr), _mm_mul_ps(xi, xi)));
   }
   for (; i < N - 1; i += 2, j++)
      ps[j] = X[i] * X[i] + X[i + 1] * X[i + 1];
   ps[j] = X[i] * X[i];
}

#define OVERRIDE_POWER_SPECTRUM_ACCUM
static inline void power_spectrum_accum(const spx_word16_t *X, spx_word32_t *ps, int N)
{
   int i, j;
   ps[0] += X[0] * X[0];
   for (i = 1, j = 1; i + 7 < N - 1; i += 8, j += 4)
   {
      __m128 x0 = _mm_loadu_ps(X + i);
      __m128 x1 = _mm_loadu_ps(X + i + 4);
      __m128 xr = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(2, 0, 2, 0));
      __m128 xi = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(3, 1, 3, 1));
      __m128 p = _mm_add_ps(_mm_mul_ps(xr, xr), _mm_mul_ps(xi, xi));
      _mm_storeu_ps(ps + j, _mm_add_ps(_mm_loadu_ps(ps + j), p));
   }
   for (; i < N - 1; i += 2, j++)
      ps[j] += X[i] * X[i] + X[i + 1] * X[i + 1];
   ps[j] += X[i] * X[i];
}

/* Register-blocked 8-complex-bin SSE spectral multiply-accumulate.
   Each output bin accumulates across blocks j = 0..M-1 in the exact same
   IEEE-754 order as the scalar loop (0 ULP diff at -ffp-contract=off). */
#define OVERRIDE_SPECTRAL_MUL_ACCUM
static inline void spectral_mul_accum(const spx_word16_t *X, const spx_word32_t *Y, spx_word16_t *acc, int N, int M)
{
   int i, j;
   float a0 = 0.0f, an = 0.0f;
   for (j = 0; j < M; j++)
   {
      a0 += X[j * N] * Y[j * N];
      an += X[j * N + N - 1] * Y[j * N + N - 1];
   }
   acc[0] = a0;
   acc[N - 1] = an;

   for (i = 1; i + 15 < N - 1; i += 16)
   {
      __m128 ar0 = _mm_setzero_ps(), ai0 = _mm_setzero_ps();
      __m128 ar1 = _mm_setzero_ps(), ai1 = _mm_setzero_ps();
      const float *xp = X + i;
      const float *yp = Y + i;
      for (j = 0; j < M; j++)
      {
         __m128 x0 = _mm_loadu_ps(xp);
         __m128 x1 = _mm_loadu_ps(xp + 4);
         __m128 y0 = _mm_loadu_ps(yp);
         __m128 y1 = _mm_loadu_ps(yp + 4);
         __m128 xr0 = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 xi0 = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(3, 1, 3, 1));
         __m128 yr0 = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 yi0 = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(3, 1, 3, 1));
         ar0 = _mm_add_ps(ar0, _mm_sub_ps(_mm_mul_ps(xr0, yr0), _mm_mul_ps(xi0, yi0)));
         ai0 = _mm_add_ps(ai0, _mm_add_ps(_mm_mul_ps(xi0, yr0), _mm_mul_ps(xr0, yi0)));

         __m128 x2 = _mm_loadu_ps(xp + 8);
         __m128 x3 = _mm_loadu_ps(xp + 12);
         __m128 y2 = _mm_loadu_ps(yp + 8);
         __m128 y3 = _mm_loadu_ps(yp + 12);
         __m128 xr1 = _mm_shuffle_ps(x2, x3, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 xi1 = _mm_shuffle_ps(x2, x3, _MM_SHUFFLE(3, 1, 3, 1));
         __m128 yr1 = _mm_shuffle_ps(y2, y3, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 yi1 = _mm_shuffle_ps(y2, y3, _MM_SHUFFLE(3, 1, 3, 1));
         ar1 = _mm_add_ps(ar1, _mm_sub_ps(_mm_mul_ps(xr1, yr1), _mm_mul_ps(xi1, yi1)));
         ai1 = _mm_add_ps(ai1, _mm_add_ps(_mm_mul_ps(xi1, yr1), _mm_mul_ps(xr1, yi1)));

         xp += N;
         yp += N;
      }
      _mm_storeu_ps(acc + i,      _mm_unpacklo_ps(ar0, ai0));
      _mm_storeu_ps(acc + i + 4,  _mm_unpackhi_ps(ar0, ai0));
      _mm_storeu_ps(acc + i + 8,  _mm_unpacklo_ps(ar1, ai1));
      _mm_storeu_ps(acc + i + 12, _mm_unpackhi_ps(ar1, ai1));
   }

   for (; i + 7 < N - 1; i += 8)
   {
      __m128 ar = _mm_setzero_ps(), ai = _mm_setzero_ps();
      const float *xp = X + i;
      const float *yp = Y + i;
      for (j = 0; j < M; j++)
      {
         __m128 x0 = _mm_loadu_ps(xp);
         __m128 x1 = _mm_loadu_ps(xp + 4);
         __m128 y0 = _mm_loadu_ps(yp);
         __m128 y1 = _mm_loadu_ps(yp + 4);
         __m128 xr = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 xi = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(3, 1, 3, 1));
         __m128 yr = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(2, 0, 2, 0));
         __m128 yi = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(3, 1, 3, 1));
         ar = _mm_add_ps(ar, _mm_sub_ps(_mm_mul_ps(xr, yr), _mm_mul_ps(xi, yi)));
         ai = _mm_add_ps(ai, _mm_add_ps(_mm_mul_ps(xi, yr), _mm_mul_ps(xr, yi)));
         xp += N;
         yp += N;
      }
      _mm_storeu_ps(acc + i,     _mm_unpacklo_ps(ar, ai));
      _mm_storeu_ps(acc + i + 4, _mm_unpackhi_ps(ar, ai));
   }

   for (; i < N - 1; i += 2)
   {
      float tr = 0.0f, ti = 0.0f;
      for (j = 0; j < M; j++)
      {
         tr += (X[j * N + i] * Y[j * N + i] - X[j * N + i + 1] * Y[j * N + i + 1]);
         ti += (X[j * N + i + 1] * Y[j * N + i] + X[j * N + i] * Y[j * N + i + 1]);
      }
      acc[i] = tr;
      acc[i + 1] = ti;
   }
}
#define spectral_mul_accum16 spectral_mul_accum

/* Fused weighted conjugate cross-spectrum + weight gradient update directly
   into W[], avoiding the per-block scratch round-trip through st->PHI. */
#define OVERRIDE_MDF_GRADIENT_UPDATE
static inline void mdf_weighted_spectral_mul_conj_accum(
   const spx_float_t *w, const spx_float_t p,
   const spx_word16_t *X, const spx_word16_t *Y,
   spx_word32_t *W, int N)
{
   int i, j;
   __m128 vp = _mm_set1_ps(p);
   __m128 neg0 = _mm_set1_ps(-0.0f);
   W[0] += (p * w[0]) * (X[0] * Y[0]);
   for (i = 1, j = 1; i + 7 < N - 1; i += 8, j += 4)
   {
      __m128 vw = _mm_mul_ps(vp, _mm_loadu_ps(w + j));
      __m128 x0 = _mm_loadu_ps(X + i);
      __m128 x1 = _mm_loadu_ps(X + i + 4);
      __m128 y0 = _mm_loadu_ps(Y + i);
      __m128 y1 = _mm_loadu_ps(Y + i + 4);
      __m128 xr = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(2, 0, 2, 0));
      __m128 xi = _mm_shuffle_ps(x0, x1, _MM_SHUFFLE(3, 1, 3, 1));
      __m128 yr = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(2, 0, 2, 0));
      __m128 yi = _mm_shuffle_ps(y0, y1, _MM_SHUFFLE(3, 1, 3, 1));
      __m128 pr = _mm_mul_ps(vw, _mm_add_ps(_mm_mul_ps(xr, yr), _mm_mul_ps(xi, yi)));
      __m128 nxi = _mm_xor_ps(xi, neg0);
      __m128 pi = _mm_mul_ps(vw, _mm_add_ps(_mm_mul_ps(nxi, yr), _mm_mul_ps(xr, yi)));
      __m128 p0 = _mm_unpacklo_ps(pr, pi);
      __m128 p1 = _mm_unpackhi_ps(pr, pi);
      _mm_storeu_ps(W + i,     _mm_add_ps(_mm_loadu_ps(W + i), p0));
      _mm_storeu_ps(W + i + 4, _mm_add_ps(_mm_loadu_ps(W + i + 4), p1));
   }
   for (; i < N - 1; i += 2, j++)
   {
      float wt = p * w[j];
      W[i]     += wt * (X[i] * Y[i] + X[i + 1] * Y[i + 1]);
      W[i + 1] += wt * (-X[i + 1] * Y[i] + X[i] * Y[i + 1]);
   }
   W[i] += (p * w[j]) * (X[i] * Y[i]);
}

#endif /* MDF_SSE_H */
