/* Copyright (C) 2007-2008 Jean-Marc Valin
 * Copyright (C) 2008 Thorvald Natvig
 */
/**
   @file resample_sse.h
   @brief Resampler functions (SSE version)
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

#include <stddef.h>
#include <xmmintrin.h>

#define OVERRIDE_INNER_PRODUCT_SINGLE
static inline float inner_product_single(const float *a, const float *b, unsigned int len)
{
   size_t i;
   float ret;
   __m128 sum = _mm_setzero_ps();
   for (i=0;i<len;i+=8)
   {
      sum = _mm_add_ps(sum, _mm_mul_ps(_mm_loadu_ps(a+i), _mm_loadu_ps(b+i)));
      sum = _mm_add_ps(sum, _mm_mul_ps(_mm_loadu_ps(a+i+4), _mm_loadu_ps(b+i+4)));
   }
   sum = _mm_add_ps(sum, _mm_movehl_ps(sum, sum));
   sum = _mm_add_ss(sum, _mm_shuffle_ps(sum, sum, 0x55));
   _mm_store_ss(&ret, sum);
   return ret;
}

#define OVERRIDE_INTERPOLATE_PRODUCT_SINGLE
static inline float interpolate_product_single(const float *a, const float *b, unsigned int len, const spx_uint32_t oversample, float *frac) {
  size_t i;
  float ret;
  __m128 sum = _mm_setzero_ps();
  __m128 f = _mm_loadu_ps(frac);
  for(i=0;i<len;i+=2)
  {
    sum = _mm_add_ps(sum, _mm_mul_ps(_mm_load1_ps(a+i), _mm_loadu_ps(b)));
    b += oversample;
    sum = _mm_add_ps(sum, _mm_mul_ps(_mm_load1_ps(a+i+1), _mm_loadu_ps(b)));
    b += oversample;
  }
   sum = _mm_mul_ps(f, sum);
   sum = _mm_add_ps(sum, _mm_movehl_ps(sum, sum));
   sum = _mm_add_ss(sum, _mm_shuffle_ps(sum, sum, 0x55));
   _mm_store_ss(&ret, sum);
   return ret;
}

#if defined(__x86_64__) || defined(_M_X64)
/* Compute 4 independent output samples in parallel so the 4 SSE addps
   accumulation chains overlap in the out-of-order pipeline while keeping
   each sample's exact IEEE-754 operation sequence identical to the
   single-output kernel above. */
#define OVERRIDE_INNER_PRODUCT_SINGLE_4
static inline void inner_product_single_4(
   const float *a0, const float *b0,
   const float *a1, const float *b1,
   const float *a2, const float *b2,
   const float *a3, const float *b3,
   unsigned int len, float out[4])
{
   size_t i;
   __m128 sum0 = _mm_setzero_ps();
   __m128 sum1 = _mm_setzero_ps();
   __m128 sum2 = _mm_setzero_ps();
   __m128 sum3 = _mm_setzero_ps();
   for (i=0;i<len;i+=8)
   {
      sum0 = _mm_add_ps(sum0, _mm_mul_ps(_mm_loadu_ps(a0+i), _mm_loadu_ps(b0+i)));
      sum1 = _mm_add_ps(sum1, _mm_mul_ps(_mm_loadu_ps(a1+i), _mm_loadu_ps(b1+i)));
      sum2 = _mm_add_ps(sum2, _mm_mul_ps(_mm_loadu_ps(a2+i), _mm_loadu_ps(b2+i)));
      sum3 = _mm_add_ps(sum3, _mm_mul_ps(_mm_loadu_ps(a3+i), _mm_loadu_ps(b3+i)));

      sum0 = _mm_add_ps(sum0, _mm_mul_ps(_mm_loadu_ps(a0+i+4), _mm_loadu_ps(b0+i+4)));
      sum1 = _mm_add_ps(sum1, _mm_mul_ps(_mm_loadu_ps(a1+i+4), _mm_loadu_ps(b1+i+4)));
      sum2 = _mm_add_ps(sum2, _mm_mul_ps(_mm_loadu_ps(a2+i+4), _mm_loadu_ps(b2+i+4)));
      sum3 = _mm_add_ps(sum3, _mm_mul_ps(_mm_loadu_ps(a3+i+4), _mm_loadu_ps(b3+i+4)));
   }
   sum0 = _mm_add_ps(sum0, _mm_movehl_ps(sum0, sum0));
   sum0 = _mm_add_ss(sum0, _mm_shuffle_ps(sum0, sum0, 0x55));
   _mm_store_ss(&out[0], sum0);

   sum1 = _mm_add_ps(sum1, _mm_movehl_ps(sum1, sum1));
   sum1 = _mm_add_ss(sum1, _mm_shuffle_ps(sum1, sum1, 0x55));
   _mm_store_ss(&out[1], sum1);

   sum2 = _mm_add_ps(sum2, _mm_movehl_ps(sum2, sum2));
   sum2 = _mm_add_ss(sum2, _mm_shuffle_ps(sum2, sum2, 0x55));
   _mm_store_ss(&out[2], sum2);

   sum3 = _mm_add_ps(sum3, _mm_movehl_ps(sum3, sum3));
   sum3 = _mm_add_ss(sum3, _mm_shuffle_ps(sum3, sum3, 0x55));
   _mm_store_ss(&out[3], sum3);
}

#define OVERRIDE_INTERPOLATE_PRODUCT_SINGLE_4
static inline void interpolate_product_single_4(
   const float *a0, const float *b0, const float *f0,
   const float *a1, const float *b1, const float *f1,
   const float *a2, const float *b2, const float *f2,
   const float *a3, const float *b3, const float *f3,
   unsigned int len, const spx_uint32_t oversample, float out[4])
{
   size_t i;
   __m128 sum0 = _mm_setzero_ps();
   __m128 sum1 = _mm_setzero_ps();
   __m128 sum2 = _mm_setzero_ps();
   __m128 sum3 = _mm_setzero_ps();
   for (i=0;i<len;i+=2)
   {
      sum0 = _mm_add_ps(sum0, _mm_mul_ps(_mm_load1_ps(a0+i), _mm_loadu_ps(b0)));
      sum1 = _mm_add_ps(sum1, _mm_mul_ps(_mm_load1_ps(a1+i), _mm_loadu_ps(b1)));
      sum2 = _mm_add_ps(sum2, _mm_mul_ps(_mm_load1_ps(a2+i), _mm_loadu_ps(b2)));
      sum3 = _mm_add_ps(sum3, _mm_mul_ps(_mm_load1_ps(a3+i), _mm_loadu_ps(b3)));
      b0 += oversample;
      b1 += oversample;
      b2 += oversample;
      b3 += oversample;

      sum0 = _mm_add_ps(sum0, _mm_mul_ps(_mm_load1_ps(a0+i+1), _mm_loadu_ps(b0)));
      sum1 = _mm_add_ps(sum1, _mm_mul_ps(_mm_load1_ps(a1+i+1), _mm_loadu_ps(b1)));
      sum2 = _mm_add_ps(sum2, _mm_mul_ps(_mm_load1_ps(a2+i+1), _mm_loadu_ps(b2)));
      sum3 = _mm_add_ps(sum3, _mm_mul_ps(_mm_load1_ps(a3+i+1), _mm_loadu_ps(b3)));
      b0 += oversample;
      b1 += oversample;
      b2 += oversample;
      b3 += oversample;
   }
   sum0 = _mm_mul_ps(_mm_loadu_ps(f0), sum0);
   sum0 = _mm_add_ps(sum0, _mm_movehl_ps(sum0, sum0));
   sum0 = _mm_add_ss(sum0, _mm_shuffle_ps(sum0, sum0, 0x55));
   _mm_store_ss(&out[0], sum0);

   sum1 = _mm_mul_ps(_mm_loadu_ps(f1), sum1);
   sum1 = _mm_add_ps(sum1, _mm_movehl_ps(sum1, sum1));
   sum1 = _mm_add_ss(sum1, _mm_shuffle_ps(sum1, sum1, 0x55));
   _mm_store_ss(&out[1], sum1);

   sum2 = _mm_mul_ps(_mm_loadu_ps(f2), sum2);
   sum2 = _mm_add_ps(sum2, _mm_movehl_ps(sum2, sum2));
   sum2 = _mm_add_ss(sum2, _mm_shuffle_ps(sum2, sum2, 0x55));
   _mm_store_ss(&out[2], sum2);

   sum3 = _mm_mul_ps(_mm_loadu_ps(f3), sum3);
   sum3 = _mm_add_ps(sum3, _mm_movehl_ps(sum3, sum3));
   sum3 = _mm_add_ss(sum3, _mm_shuffle_ps(sum3, sum3, 0x55));
   _mm_store_ss(&out[3], sum3);
}
#endif

#ifdef USE_SSE2
#include <emmintrin.h>
#define OVERRIDE_INNER_PRODUCT_DOUBLE

static inline double inner_product_double(const float *a, const float *b, unsigned int len)
{
   int i;
   double ret;
   __m128d sum1 = _mm_setzero_pd();
   __m128d sum2 = _mm_setzero_pd();
   __m128d sum;
   __m128 t;
   for (i=0;i<len;i+=8)
   {
      t = _mm_mul_ps(_mm_loadu_ps(a+i), _mm_loadu_ps(b+i));
      sum1 = _mm_add_pd(sum1, _mm_cvtps_pd(t));
      sum2 = _mm_add_pd(sum2, _mm_cvtps_pd(_mm_movehl_ps(t, t)));

      t = _mm_mul_ps(_mm_loadu_ps(a+i+4), _mm_loadu_ps(b+i+4));
      sum1 = _mm_add_pd(sum1, _mm_cvtps_pd(t));
      sum2 = _mm_add_pd(sum2, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
   }
   sum = _mm_add_pd(sum1, sum2);
   sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
   _mm_store_sd(&ret, sum);
   return ret;
}

#define OVERRIDE_INTERPOLATE_PRODUCT_DOUBLE
static inline double interpolate_product_double(const float *a, const float *b, unsigned int len, const spx_uint32_t oversample, float *frac) {
  size_t i;
  double ret;
  __m128d sum;
  __m128d sum1 = _mm_setzero_pd();
  __m128d sum2 = _mm_setzero_pd();
  __m128 f = _mm_loadu_ps(frac);
  __m128d f1 = _mm_cvtps_pd(f);
  __m128d f2 = _mm_cvtps_pd(_mm_movehl_ps(f,f));
  __m128 t;
  for(i=0;i<len;i+=2)
  {
    t = _mm_mul_ps(_mm_load1_ps(a+i), _mm_loadu_ps(b));
    sum1 = _mm_add_pd(sum1, _mm_cvtps_pd(t));
    sum2 = _mm_add_pd(sum2, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
    b += oversample;

    t = _mm_mul_ps(_mm_load1_ps(a+i+1), _mm_loadu_ps(b));
    sum1 = _mm_add_pd(sum1, _mm_cvtps_pd(t));
    sum2 = _mm_add_pd(sum2, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
    b += oversample;
  }
  sum1 = _mm_mul_pd(f1, sum1);
  sum2 = _mm_mul_pd(f2, sum2);
  sum = _mm_add_pd(sum1, sum2);
  sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
  _mm_store_sd(&ret, sum);
  return ret;
}

#if defined(__x86_64__) || defined(_M_X64)
#define OVERRIDE_INTERPOLATE_PRODUCT_DOUBLE_4
static inline void interpolate_product_double_4(
   const float *a0, const float *b0, const float *f0,
   const float *a1, const float *b1, const float *f1,
   const float *a2, const float *b2, const float *f2,
   const float *a3, const float *b3, const float *f3,
   unsigned int len, const spx_uint32_t oversample, double out[4])
{
   size_t i;
   __m128d s0a = _mm_setzero_pd(), s0b = _mm_setzero_pd();
   __m128d s1a = _mm_setzero_pd(), s1b = _mm_setzero_pd();
   __m128d s2a = _mm_setzero_pd(), s2b = _mm_setzero_pd();
   __m128d s3a = _mm_setzero_pd(), s3b = _mm_setzero_pd();
   __m128 t, fv;
   __m128d sum;
   for (i=0;i<len;i+=2)
   {
      t = _mm_mul_ps(_mm_load1_ps(a0+i), _mm_loadu_ps(b0));
      s0a = _mm_add_pd(s0a, _mm_cvtps_pd(t));
      s0b = _mm_add_pd(s0b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a1+i), _mm_loadu_ps(b1));
      s1a = _mm_add_pd(s1a, _mm_cvtps_pd(t));
      s1b = _mm_add_pd(s1b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a2+i), _mm_loadu_ps(b2));
      s2a = _mm_add_pd(s2a, _mm_cvtps_pd(t));
      s2b = _mm_add_pd(s2b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a3+i), _mm_loadu_ps(b3));
      s3a = _mm_add_pd(s3a, _mm_cvtps_pd(t));
      s3b = _mm_add_pd(s3b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      b0 += oversample;
      b1 += oversample;
      b2 += oversample;
      b3 += oversample;

      t = _mm_mul_ps(_mm_load1_ps(a0+i+1), _mm_loadu_ps(b0));
      s0a = _mm_add_pd(s0a, _mm_cvtps_pd(t));
      s0b = _mm_add_pd(s0b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a1+i+1), _mm_loadu_ps(b1));
      s1a = _mm_add_pd(s1a, _mm_cvtps_pd(t));
      s1b = _mm_add_pd(s1b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a2+i+1), _mm_loadu_ps(b2));
      s2a = _mm_add_pd(s2a, _mm_cvtps_pd(t));
      s2b = _mm_add_pd(s2b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      t = _mm_mul_ps(_mm_load1_ps(a3+i+1), _mm_loadu_ps(b3));
      s3a = _mm_add_pd(s3a, _mm_cvtps_pd(t));
      s3b = _mm_add_pd(s3b, _mm_cvtps_pd(_mm_movehl_ps(t, t)));
      b0 += oversample;
      b1 += oversample;
      b2 += oversample;
      b3 += oversample;
   }
   fv = _mm_loadu_ps(f0);
   sum = _mm_add_pd(_mm_mul_pd(_mm_cvtps_pd(fv), s0a), _mm_mul_pd(_mm_cvtps_pd(_mm_movehl_ps(fv, fv)), s0b));
   sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
   _mm_store_sd(&out[0], sum);

   fv = _mm_loadu_ps(f1);
   sum = _mm_add_pd(_mm_mul_pd(_mm_cvtps_pd(fv), s1a), _mm_mul_pd(_mm_cvtps_pd(_mm_movehl_ps(fv, fv)), s1b));
   sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
   _mm_store_sd(&out[1], sum);

   fv = _mm_loadu_ps(f2);
   sum = _mm_add_pd(_mm_mul_pd(_mm_cvtps_pd(fv), s2a), _mm_mul_pd(_mm_cvtps_pd(_mm_movehl_ps(fv, fv)), s2b));
   sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
   _mm_store_sd(&out[2], sum);

   fv = _mm_loadu_ps(f3);
   sum = _mm_add_pd(_mm_mul_pd(_mm_cvtps_pd(fv), s3a), _mm_mul_pd(_mm_cvtps_pd(_mm_movehl_ps(fv, fv)), s3b));
   sum = _mm_add_sd(sum, _mm_unpackhi_pd(sum, sum));
   _mm_store_sd(&out[3], sum);
}
#endif

#endif
