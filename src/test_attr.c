/* test_attr.c -- υπολογίζει P και Fattr και συγκρίνει το Fattr με το -ref.mat */
#include "data.h"
#include "prob.h"
#include "attr.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* max|x − x_ref| / max|x_ref|, όπως το ορίζει η εκφώνηση */
static double rel_err(const double *x, const double *ref, int64_t len) {
  double e = 0, m = 0;
  for (int64_t k = 0; k < len; k++) { e = fmax(e, fabs(x[k] - ref[k])); m = fmax(m, fabs(ref[k])); }
  return e / m;
}

int main(int argc, char **argv) {
  graph_t W; state_t S; ref_t R;
  if (argc != 2 || read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R)) return 1;
  double *beta = malloc(W.n * sizeof *beta), *P = malloc(W.nnz * sizeof *P);
  double *Fattr = malloc(2 * W.n * sizeof *Fattr);
  compute_P(&W, S.u, beta, P);
  double t = now();
  compute_attr(&W, P, S.Y0, Fattr);
  t = now() - t;
  double sx = 0, sy = 0;   /* το άθροισμα όλων των δυνάμεων έλξης: πρέπει να είναι ~0 */
  for (int64_t i = 0; i < W.n; i++) { sx += Fattr[2 * i]; sy += Fattr[2 * i + 1]; }
  printf("%s: έλξη σε %.4f s | σφάλμα Fattr = %.2e | άθροισμα δυνάμεων = (%.1e, %.1e)\n",
         argv[1], t, rel_err(Fattr, R.Fattr, 2 * W.n), sx, sy);
  return 0;
}
