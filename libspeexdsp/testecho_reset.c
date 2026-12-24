/* Copyright (C) 2026 SpeexDSP contributors */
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

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include "speex/speex_echo.h"
#include "speex/speex_preprocess.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void gen_frame(spx_int16_t *mic, spx_int16_t *spk, int nn, int C, int K,
                      int frame_idx, int phase)
{
   int i, c, k;
   for (i = 0; i < nn; i++) {
      int t = frame_idx * nn + i + phase * 31;
      for (k = 0; k < K; k++) {
         double v = sin(0.073 * (double)t + (double)k * 1.1) * 7000.0
                  + cos(0.191 * (double)t + (double)k * 0.7) * 3500.0;
         spk[i * K + k] = (spx_int16_t)v;
      }
      for (c = 0; c < C; c++) {
         int td = (t > 24 + c * 7) ? (t - 24 - c * 7) : 0;
         double v = sin(0.073 * (double)td + (double)c * 1.1) * 4500.0
                  + cos(0.191 * (double)td + (double)c * 0.7) * 2000.0
                  + sin(0.313 * (double)t + (double)c * 0.5) * 1000.0;
         mic[i * C + c] = (spx_int16_t)v;
      }
   }
}

static int test_reset_matches_fresh(int C, int K)
{
   const int NN = 160;
   const int TAIL = 640;
   const int SR = 16000;
   SpeexEchoState *es_reset = speex_echo_state_init_mc(NN, TAIL, C, K);
   SpeexEchoState *es_fresh = speex_echo_state_init_mc(NN, TAIL, C, K);
   spx_int16_t *mic = (spx_int16_t *)malloc((size_t)(NN * C) * sizeof(*mic));
   spx_int16_t *spk = (spx_int16_t *)malloc((size_t)(NN * K) * sizeof(*spk));
   spx_int16_t *out_r = (spx_int16_t *)malloc((size_t)(NN * C) * sizeof(*out_r));
   spx_int16_t *out_f = (spx_int16_t *)malloc((size_t)(NN * C) * sizeof(*out_f));
   int sr = SR;
   int f, i, diffs = 0;
   int err = 0;

   speex_echo_ctl(es_reset, SPEEX_ECHO_SET_SAMPLING_RATE, &sr);
   speex_echo_ctl(es_fresh, SPEEX_ECHO_SET_SAMPLING_RATE, &sr);

   /* Adapt es_reset strongly so W, foreground, X, last_y, prop, leak_estimate are non-zero */
   for (f = 0; f < 80; f++) {
      gen_frame(mic, spk, NN, C, K, f, 0);
      speex_echo_cancellation(es_reset, mic, spk, out_r);
   }

   speex_echo_state_reset(es_reset);

   /* Post-reset output must match a freshly initialized state bit-for-bit */
   for (f = 0; f < 10; f++) {
      gen_frame(mic, spk, NN, C, K, f, 5);
      speex_echo_cancellation(es_reset, mic, spk, out_r);
      speex_echo_cancellation(es_fresh, mic, spk, out_f);
      for (i = 0; i < NN * C; i++) {
         if (out_r[i] != out_f[i])
            diffs++;
      }
   }
   if (diffs != 0) {
      fprintf(stderr, "echo reset (%dx%d): %d differing samples vs fresh state\n", C, K, diffs);
      err++;
   }

   /* For mono, also verify preprocess echo residual matches fresh state immediately after reset */
   if (C == 1 && K == 1) {
      SpeexPreprocessState *pp_r = speex_preprocess_state_init(NN, SR);
      SpeexPreprocessState *pp_f = speex_preprocess_state_init(NN, SR);
      spx_int16_t *sig_r = (spx_int16_t *)malloc((size_t)NN * sizeof(*sig_r));
      spx_int16_t *sig_f = (spx_int16_t *)malloc((size_t)NN * sizeof(*sig_f));
      int pp_diffs = 0;

      for (f = 0; f < 80; f++) {
         gen_frame(mic, spk, NN, 1, 1, f, 0);
         speex_echo_cancellation(es_reset, mic, spk, out_r);
      }
      speex_echo_state_reset(es_reset);

      speex_echo_state_destroy(es_fresh);
      es_fresh = speex_echo_state_init_mc(NN, TAIL, 1, 1);
      speex_echo_ctl(es_fresh, SPEEX_ECHO_SET_SAMPLING_RATE, &sr);

      speex_preprocess_ctl(pp_r, SPEEX_PREPROCESS_SET_ECHO_STATE, es_reset);
      speex_preprocess_ctl(pp_f, SPEEX_PREPROCESS_SET_ECHO_STATE, es_fresh);

      /* One post-reset echo frame shifts last_y[frame_size..N-1] into last_y[0..frame_size-1]
         and updates leak_estimate > 0, exposing any un-cleared second half of last_y. */
      memset(mic, 0, (size_t)NN * sizeof(*mic));
      memset(spk, 0, (size_t)NN * sizeof(*spk));
      speex_echo_cancellation(es_reset, mic, spk, out_r);
      speex_echo_cancellation(es_fresh, mic, spk, out_f);

      for (i = 0; i < NN; i++) {
         sig_r[i] = sig_f[i] = (spx_int16_t)(sin(0.15 * (double)i) * 4000.0);
      }
      speex_preprocess_run(pp_r, sig_r);
      speex_preprocess_run(pp_f, sig_f);
      for (i = 0; i < NN; i++) {
         if (sig_r[i] != sig_f[i])
            pp_diffs++;
      }
      if (pp_diffs != 0) {
         fprintf(stderr, "echo reset mono residual via preprocess: %d differing samples\n", pp_diffs);
         err++;
      }
      free(sig_r);
      free(sig_f);
      speex_preprocess_state_destroy(pp_r);
      speex_preprocess_state_destroy(pp_f);
   }

   free(mic);
   free(spk);
   free(out_r);
   free(out_f);
   speex_echo_state_destroy(es_reset);
   speex_echo_state_destroy(es_fresh);
   return err;
}

int main(void)
{
   int err = 0;
   err += test_reset_matches_fresh(1, 1);
   err += test_reset_matches_fresh(2, 1);
   err += test_reset_matches_fresh(1, 2);
   err += test_reset_matches_fresh(2, 2);
   return err != 0;
}
