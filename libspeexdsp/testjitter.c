#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include "speex/speex_jitter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

union jbpdata {
  unsigned int idx;
  unsigned char data[4];
};

void synthIn(JitterBufferPacket *in, union jbpdata *d, int idx, int span) {
  d->idx = idx;

  in->data = (char*)d->data;
  in->len = sizeof(*d);
  in->timestamp = idx * 10;
  in->span = span * 10;
  in->sequence = idx;
  in->user_data = 0;
}

static int errors;

void jitterFill(JitterBuffer *jb) {
   char buffer[65536];
   JitterBufferPacket in, out;
   union jbpdata d;
   int i;

   out.data = buffer;

   jitter_buffer_reset(jb);

   for(i=0;i<100;++i) {
     synthIn(&in, &d, i, 1);
     jitter_buffer_put(jb, &in);

     out.len = 65536;
     if (jitter_buffer_get(jb, &out, 10, NULL) != JITTER_BUFFER_OK) {
       printf("Fill test failed iteration %d\n", i);
       errors++;
     }
     if (out.timestamp != i * 10) {
       printf("Fill test expected %d got %d\n", i*10, out.timestamp);
       errors++;
     }
     jitter_buffer_tick(jb);
   }
}

/* Packets for the destroy callback test. Nothing is really freed until the
   end, so that a packet released twice is reported instead of crashing. */
#define MAX_OWNED 16
static char *owned_data[MAX_OWNED];
static int owned_released[MAX_OWNED];
static int nb_owned;
static int nb_destroyed;
static int owned_errors;

static void ownedFail(const char *msg) {
   printf("Destroy callback test: %s\n", msg);
   owned_errors++;
}

static void ownedRelease(void *data) {
   int i;
   for (i=0;i<nb_owned;i++) {
      if (owned_data[i] == data)
         break;
   }
   if (i == nb_owned)
      ownedFail("released an unknown packet");
   else if (owned_released[i])
      ownedFail("packet released twice");
   else
      owned_released[i] = 1;
}

static void ownedDestroy(void *data) {
   nb_destroyed++;
   ownedRelease(data);
}

static char *ownedPut(JitterBuffer *jb, unsigned int timestamp) {
   JitterBufferPacket in;
   char *data = malloc(4);

   owned_data[nb_owned] = data;
   owned_released[nb_owned++] = 0;
   in.data = data;
   in.len = 4;
   in.timestamp = timestamp;
   in.span = 10;
   in.sequence = 0;
   in.user_data = 0;
   jitter_buffer_put(jb, &in);
   return data;
}

/* With a destroy callback, the buffer keeps the pointers it is given: packets
   that are returned belong to the caller, and all the others must go through
   the callback, exactly once in both cases. */
static int jitterDestroyCallback(void) {
   JitterBufferPacket out;
   char *first;
   int i, destroyed;
   JitterBuffer *jb = jitter_buffer_init(10);

   jitter_buffer_ctl(jb, JITTER_BUFFER_SET_DESTROY_CALLBACK, (void*)ownedDestroy);

   first = ownedPut(jb, 0);
   ownedPut(jb, 10);
   ownedPut(jb, 20);

   if (jitter_buffer_get(jb, &out, 10, NULL) != JITTER_BUFFER_OK || out.data != first)
      ownedFail("did not get the first packet back");
   else
      ownedRelease(out.data);
   if (jitter_buffer_get_another(jb, &out) == JITTER_BUFFER_OK)
      ownedFail("got another packet when there was only one");
   jitter_buffer_tick(jb);

   /* Move well past the packets that were put */
   for (i=0;i<9;i++) {
      if (jitter_buffer_get(jb, &out, 10, NULL) == JITTER_BUFFER_OK)
         ownedRelease(out.data);
      jitter_buffer_tick(jb);
   }

   /* Too late to be inserted: there is no way to tell, so it must be destroyed */
   destroyed = nb_destroyed;
   ownedPut(jb, 0);
   if (nb_destroyed != destroyed+1 || !owned_released[nb_owned-1])
      ownedFail("late packet was not destroyed");

   /* Still queued when the buffer goes away */
   ownedPut(jb, jitter_buffer_get_pointer_timestamp(jb));
   ownedPut(jb, jitter_buffer_get_pointer_timestamp(jb)+10);
   jitter_buffer_destroy(jb);

   for (i=0;i<nb_owned;i++) {
      if (!owned_released[i])
         ownedFail("packet leaked");
      free(owned_data[i]);
   }
   if (!owned_errors)
      printf("Destroy callback: %d packets, %d destroyed\n", nb_owned, nb_destroyed);
   return owned_errors;
}

static int jitterGetAnotherBounds(void) {
   int err = 0;
   int i;
   JitterBuffer *jb = jitter_buffer_init(10);
   char p1_data[8] = {'1','2','3','4','5','6','7','8'};
   char p2_data[64];
   char p3_data[12] = {'a','b','c','d','e','f','g','h','i','j','k','l'};
   char guarded[80];
   char *small_heap = (char *)malloc(16);
   JitterBufferPacket in, out;

   for (i = 0; i < (int)sizeof(p2_data); i++)
      p2_data[i] = (char)('A' + (i % 26));

   /* Case 1: oversized packet into heap buffer + guarded buffer */
   in.data = p1_data; in.len = sizeof(p1_data); in.timestamp = 100; in.span = 10; in.sequence = 1; in.user_data = 0;
   jitter_buffer_put(jb, &in);
   in.data = p2_data; in.len = sizeof(p2_data); in.timestamp = 100; in.span = 10; in.sequence = 2; in.user_data = 0;
   jitter_buffer_put(jb, &in);
   in.data = p2_data; in.len = sizeof(p2_data); in.timestamp = 100; in.span = 10; in.sequence = 3; in.user_data = 0;
   jitter_buffer_put(jb, &in);
   /* Case 2: smaller packet fits within caller capacity */
   in.data = p3_data; in.len = sizeof(p3_data); in.timestamp = 100; in.span = 10; in.sequence = 4; in.user_data = 0;
   jitter_buffer_put(jb, &in);

   out.data = guarded;
   out.len = sizeof(guarded);
   if (jitter_buffer_get(jb, &out, 10, NULL) != JITTER_BUFFER_OK || out.len != sizeof(p1_data)) {
      printf("GetAnother bounds: initial get failed\n");
      err++;
   }

   /* Exact-size heap allocation catches any out-of-bounds write under ASan */
   out.data = small_heap;
   out.len = 16;
   if (jitter_buffer_get_another(jb, &out) != JITTER_BUFFER_OK || out.len != 16 || memcmp(small_heap, p2_data, 16) != 0) {
      printf("GetAnother bounds: heap truncation failed (len=%u)\n", out.len);
      err++;
   }

   /* Sentinel bytes catch out-of-bounds write without ASan */
   memset(guarded, 0x5A, sizeof(guarded));
   out.data = guarded;
   out.len = 16;
   if (jitter_buffer_get_another(jb, &out) != JITTER_BUFFER_OK || out.len != 16 || memcmp(guarded, p2_data, 16) != 0) {
      printf("GetAnother bounds: guarded truncation failed (len=%u)\n", out.len);
      err++;
   }
   for (i = 16; i < (int)sizeof(guarded); i++) {
      if ((unsigned char)guarded[i] != 0x5A) {
         printf("GetAnother bounds: wrote past buffer at offset %d\n", i);
         err++;
         break;
      }
   }

   /* Smaller packet must update out.len to the actual packet length */
   memset(guarded, 0x5A, sizeof(guarded));
   out.data = guarded;
   out.len = 32;
   if (jitter_buffer_get_another(jb, &out) != JITTER_BUFFER_OK || out.len != sizeof(p3_data) || memcmp(guarded, p3_data, sizeof(p3_data)) != 0) {
      printf("GetAnother bounds: normal smaller packet failed (len=%u)\n", out.len);
      err++;
   }

   free(small_heap);
   jitter_buffer_destroy(jb);
   return err;
}

int main()
{
   char buffer[65536];
   JitterBufferPacket in, out;
   union jbpdata d;
   int i;

   JitterBuffer *jb = jitter_buffer_init(10);

   out.data = buffer;

   /* Frozen sender case */
   jitterFill(jb);
   for(i=0;i<100;++i) {
     out.len = 65536;
     jitter_buffer_get(jb, &out, 10, NULL);
     jitter_buffer_tick(jb);
   }
   synthIn(&in, &d, 100, 1);
   jitter_buffer_put(jb, &in);
   out.len = 65536;
   if (jitter_buffer_get(jb, &out, 10, NULL) != JITTER_BUFFER_OK) {
     printf("Failed frozen sender resynchronize\n");
     errors++;
   } else {
     printf("Frozen sender: Jitter %d\n", out.timestamp - 100*10);
   }
   jitter_buffer_destroy(jb);

   errors += jitterDestroyCallback();
   errors += jitterGetAnotherBounds();
   return errors != 0;
}
