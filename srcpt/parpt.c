/* parpt.c -- Ο δικός μας «παράλληλος βρόχος» με Pthreads (δες parpt.h). */
#include "parpt.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <unistd.h>

int par_nthreads(void) {
  static int nt = 0;                              /* υπολογίζεται μία φορά */
  if (nt == 0) {
    const char *s = getenv("PT_NUM_THREADS");
    nt = s ? atoi(s) : (int)sysconf(_SC_NPROCESSORS_ONLN);   /* αλλιώς: όσοι πυρήνες */
    if (nt < 1) nt = 1;
    if (nt > PAR_MAXT) nt = PAR_MAXT;
  }
  return nt;
}

/* Μία «δουλειά» par_for: κοινή για όλα τα νήματα. */
typedef struct {
  int64_t n, chunk;          /* πόσες επαναλήψεις, και πόσες ανά κομμάτι */
  _Atomic int64_t next;      /* η πρώτη επανάληψη που δεν έχει δοθεί σε κανέναν */
  par_body_t body;           /* τι κάνει κάθε κομμάτι */
  void *arg;
} job_t;

typedef struct { job_t *job; int tid; } worker_t;

/* Αυτό εκτελεί κάθε νήμα: παίρνει κομμάτια μέχρι να τελειώσουν. */
static void *worker(void *p) {
  worker_t *w = p;
  job_t *J = w->job;
  for (;;) {
    /* atomic: «δώσε μου την τρέχουσα τιμή του next και αύξησέ τη κατά chunk»,
     * σε ΕΝΑ αδιαίρετο βήμα. Δύο νήματα δεν μπορούν να πάρουν το ίδιο κομμάτι. */
    int64_t lo = atomic_fetch_add(&J->next, J->chunk);
    if (lo >= J->n) break;                         /* δεν έμεινε δουλειά */
    int64_t hi = lo + J->chunk < J->n ? lo + J->chunk : J->n;
    J->body(lo, hi, w->tid, J->arg);
  }
  return NULL;
}

void par_for(int64_t n, int64_t chunk, par_body_t body, void *arg) {
  int nt = par_nthreads();
  job_t J;
  J.n = n; J.chunk = chunk; J.body = body; J.arg = arg;
  atomic_init(&J.next, 0);
  pthread_t th[PAR_MAXT];
  worker_t w[PAR_MAXT];
  for (int t = 0; t < nt; t++) { w[t].job = &J; w[t].tid = t; }
  for (int t = 1; t < nt; t++) pthread_create(&th[t], NULL, worker, &w[t]);   /* νήματα 1..nt-1 */
  worker(&w[0]);                                   /* το κύριο νήμα δουλεύει κι αυτό, ως νήμα 0 */
  for (int t = 1; t < nt; t++) pthread_join(th[t], NULL);                     /* περίμενε όλα */
}
