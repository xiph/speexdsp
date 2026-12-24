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

#include "speex/speex_buffer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int test_write_overwrite(void)
{
   SpeexBuffer *buf = speex_buffer_init(8);
   char out[9];
   int got;
   int err = 0;

   speex_buffer_write(buf, (void *)"123456", 6);
   speex_buffer_write(buf, (void *)"ABCD", 4);
   memset(out, 0, sizeof(out));
   got = speex_buffer_read(buf, out, 8);
   if (got != 8 || memcmp(out, "3456ABCD", 8) != 0) {
      fprintf(stderr, "write overwrite: got %d \"%.8s\" (expected \"3456ABCD\")\n", got, out);
      err++;
   }

   /* Exact fill followed by 1-byte overwrite exercises write_ptr == size wrap */
   speex_buffer_write(buf, (void *)"12345678", 8);
   speex_buffer_write(buf, (void *)"X", 1);
   memset(out, 0, sizeof(out));
   got = speex_buffer_read(buf, out, 8);
   if (got != 8 || memcmp(out, "2345678X", 8) != 0) {
      fprintf(stderr, "exact fill + 1 overwrite: got %d \"%.8s\" (expected \"2345678X\")\n", got, out);
      err++;
   }

   speex_buffer_destroy(buf);
   return err;
}

static int test_writezeros_overwrite(void)
{
   SpeexBuffer *buf = speex_buffer_init(8);
   char out[8];
   const char expected[8] = {'3', '4', '5', '6', 0, 0, 0, 0};
   int got;
   int err = 0;

   speex_buffer_write(buf, (void *)"123456", 6);
   speex_buffer_writezeros(buf, 4);
   got = speex_buffer_read(buf, out, 8);
   if (got != 8 || memcmp(out, expected, 8) != 0) {
      fprintf(stderr, "writezeros overwrite mismatch (got %d)\n", got);
      err++;
   }
   speex_buffer_destroy(buf);
   return err;
}

static int test_reference_fifo(void)
{
   const int CAP = 16;
   SpeexBuffer *buf = speex_buffer_init(CAP);
   unsigned char ref[16];
   int ref_len = 0;
   unsigned int rng = 0x12345678u;
   int step;
   int err = 0;

   for (step = 0; step < 500; step++) {
      rng = rng * 1664525u + 1013904223u;
      unsigned int op = (rng >> 28) % 3u;
      unsigned int n = ((rng >> 20) % 24u) + 1u;
      unsigned char tmp[24], out[24];

      if (op == 0) {
         unsigned int i;
         for (i = 0; i < n; i++)
            tmp[i] = (unsigned char)((step * 7 + (int)i) & 0xff);
         speex_buffer_write(buf, tmp, (int)n);
         for (i = 0; i < n; i++) {
            if (ref_len == CAP) {
               memmove(ref, ref + 1, CAP - 1);
               ref[CAP - 1] = tmp[i];
            } else {
               ref[ref_len++] = tmp[i];
            }
         }
      } else if (op == 1) {
         unsigned int i;
         speex_buffer_writezeros(buf, (int)n);
         for (i = 0; i < n; i++) {
            if (ref_len == CAP) {
               memmove(ref, ref + 1, CAP - 1);
               ref[CAP - 1] = 0;
            } else {
               ref[ref_len++] = 0;
            }
         }
      } else {
         int req = (int)((n % 18u) + 1u);
         int exp_got = (req < ref_len) ? req : ref_len;
         int got;
         memset(out, 0xCC, sizeof(out));
         got = speex_buffer_read(buf, out, req);
         if (got != exp_got || memcmp(out, ref, (size_t)exp_got) != 0) {
            fprintf(stderr, "FIFO mismatch at step %d (got=%d exp=%d)\n", step, got, exp_got);
            err++;
            break;
         }
         /* Verify zero padding when req > available */
         for (int k = exp_got; k < req; k++) {
            if (out[k] != 0) {
               fprintf(stderr, "Zero-pad mismatch at step %d offset %d\n", step, k);
               err++;
               break;
            }
         }
         memmove(ref, ref + exp_got, (size_t)(ref_len - exp_got));
         ref_len -= exp_got;
      }

      if (speex_buffer_get_available(buf) != ref_len) {
         fprintf(stderr, "available mismatch at step %d: got %d exp %d\n",
                 step, speex_buffer_get_available(buf), ref_len);
         err++;
         break;
      }
   }

   speex_buffer_destroy(buf);
   return err;
}

int main(void)
{
   int err = 0;
   err += test_write_overwrite();
   err += test_writezeros_overwrite();
   err += test_reference_fifo();
   return err != 0;
}
