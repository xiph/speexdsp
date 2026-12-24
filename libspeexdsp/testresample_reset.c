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

#include "speex/speex_resampler.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int check_reset_int(spx_uint32_t nb_channels, spx_uint32_t in_rate,
                           spx_uint32_t out_rate, int quality)
{
   int err = 0;
   SpeexResamplerState *st = speex_resampler_init(nb_channels, in_rate, out_rate, quality, &err);
   SpeexResamplerState *fresh = speex_resampler_init(nb_channels, in_rate, out_rate, quality, &err);
   const spx_uint32_t n_in = 512;
   const spx_uint32_t n_out = 2048;
   spx_int16_t *in = (spx_int16_t *)malloc(n_in * nb_channels * sizeof(*in));
   spx_int16_t *out1 = (spx_int16_t *)malloc(n_out * nb_channels * sizeof(*out1));
   spx_int16_t *out2 = (spx_int16_t *)malloc(n_out * nb_channels * sizeof(*out2));
   spx_uint32_t i, c, il, ol, il2, ol2;
   int errors = 0;

   if (!st || !fresh || !in || !out1 || !out2) {
      fprintf(stderr, "Allocation failed\n");
      return 1;
   }

   /* Prime all channels with non-zero history */
   for (i = 0; i < n_in; i++) {
      for (c = 0; c < nb_channels; c++) {
         in[i * nb_channels + c] = (spx_int16_t)(12000 - (int)((i * 13 + c * 997) % 4000));
      }
   }
   il = n_in;
   ol = n_out;
   speex_resampler_process_interleaved_int(st, in, &il, out1, &ol);

   /* Reset state and feed silence: every channel must output all zeros */
   speex_resampler_reset_mem(st);
   memset(in, 0, n_in * nb_channels * sizeof(*in));
   memset(out1, 0, n_out * nb_channels * sizeof(*out1));
   il = 256;
   ol = n_out;
   speex_resampler_process_interleaved_int(st, in, &il, out1, &ol);
   for (i = 0; i < ol; i++) {
      for (c = 0; c < nb_channels; c++) {
         if (out1[i * nb_channels + c] != 0) {
            fprintf(stderr,
                    "int reset_mem(%u ch, %u->%u Q%d): ch %u sample %u = %d (expected 0)\n",
                    nb_channels, in_rate, out_rate, quality, c, i,
                    (int)out1[i * nb_channels + c]);
            errors++;
            goto done;
         }
      }
   }

   /* Also verify post-reset impulse response matches a freshly initialized state */
   speex_resampler_reset_mem(st);
   for (i = 0; i < 256; i++) {
      for (c = 0; c < nb_channels; c++) {
         in[i * nb_channels + c] = (i == 0) ? (spx_int16_t)(10000 - c * 1000) : 0;
      }
   }
   il = 256; ol = n_out;
   il2 = 256; ol2 = n_out;
   speex_resampler_process_interleaved_int(st, in, &il, out1, &ol);
   speex_resampler_process_interleaved_int(fresh, in, &il2, out2, &ol2);
   if (il != il2 || ol != ol2 || memcmp(out1, out2, ol * nb_channels * sizeof(*out1)) != 0) {
      fprintf(stderr, "int reset_mem(%u ch, %u->%u Q%d): diverged from fresh state\n",
              nb_channels, in_rate, out_rate, quality);
      errors++;
   }

done:
   free(in);
   free(out1);
   free(out2);
   speex_resampler_destroy(st);
   speex_resampler_destroy(fresh);
   return errors;
}

#ifndef DISABLE_FLOAT_API
static int check_reset_float(spx_uint32_t nb_channels, spx_uint32_t in_rate,
                             spx_uint32_t out_rate, int quality)
{
   int err = 0;
   SpeexResamplerState *st = speex_resampler_init(nb_channels, in_rate, out_rate, quality, &err);
   SpeexResamplerState *fresh = speex_resampler_init(nb_channels, in_rate, out_rate, quality, &err);
   const spx_uint32_t n_in = 512;
   const spx_uint32_t n_out = 2048;
   float *in = (float *)malloc(n_in * nb_channels * sizeof(*in));
   float *out1 = (float *)malloc(n_out * nb_channels * sizeof(*out1));
   float *out2 = (float *)malloc(n_out * nb_channels * sizeof(*out2));
   spx_uint32_t i, c, il, ol, il2, ol2;
   int errors = 0;

   if (!st || !fresh || !in || !out1 || !out2) {
      fprintf(stderr, "Allocation failed\n");
      return 1;
   }

   for (i = 0; i < n_in; i++) {
      for (c = 0; c < nb_channels; c++) {
         in[i * nb_channels + c] = 10000.0f - (float)((i * 17 + c * 733) % 3000);
      }
   }
   il = n_in;
   ol = n_out;
   speex_resampler_process_interleaved_float(st, in, &il, out1, &ol);

   speex_resampler_reset_mem(st);
   memset(in, 0, n_in * nb_channels * sizeof(*in));
   memset(out1, 0, n_out * nb_channels * sizeof(*out1));
   il = 256;
   ol = n_out;
   speex_resampler_process_interleaved_float(st, in, &il, out1, &ol);
   for (i = 0; i < ol; i++) {
      for (c = 0; c < nb_channels; c++) {
         if (out1[i * nb_channels + c] != 0.0f) {
            fprintf(stderr,
                    "float reset_mem(%u ch, %u->%u Q%d): ch %u sample %u = %f (expected 0)\n",
                    nb_channels, in_rate, out_rate, quality, c, i,
                    out1[i * nb_channels + c]);
            errors++;
            goto done;
         }
      }
   }

   speex_resampler_reset_mem(st);
   for (i = 0; i < 256; i++) {
      for (c = 0; c < nb_channels; c++) {
         in[i * nb_channels + c] = (i == 0) ? (float)(10000 - (int)c * 1000) : 0.0f;
      }
   }
   il = 256; ol = n_out;
   il2 = 256; ol2 = n_out;
   speex_resampler_process_interleaved_float(st, in, &il, out1, &ol);
   speex_resampler_process_interleaved_float(fresh, in, &il2, out2, &ol2);
   if (il != il2 || ol != ol2 || memcmp(out1, out2, ol * nb_channels * sizeof(*out1)) != 0) {
      fprintf(stderr, "float reset_mem(%u ch, %u->%u Q%d): diverged from fresh state\n",
              nb_channels, in_rate, out_rate, quality);
      errors++;
   }

done:
   free(in);
   free(out1);
   free(out2);
   speex_resampler_destroy(st);
   speex_resampler_destroy(fresh);
   return errors;
}
#endif

int main(void)
{
   int errors = 0;
   errors += check_reset_int(1, 16000, 48000, 4);
   errors += check_reset_int(2, 16000, 48000, 4);
   errors += check_reset_int(2, 48000, 44100, 5);
   errors += check_reset_int(4, 48000, 16000, 8);
#ifndef DISABLE_FLOAT_API
   errors += check_reset_float(1, 16000, 48000, 4);
   errors += check_reset_float(2, 16000, 48000, 4);
   errors += check_reset_float(2, 48000, 44100, 5);
   errors += check_reset_float(4, 48000, 16000, 10);
#endif
   return errors != 0;
}
