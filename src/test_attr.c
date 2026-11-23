/* test_attr.c -- υπολογίζει P και Fattr και συγκρίνει το Fattr με το -ref.mat */
#include "data.h"
#include "prob.h"
#include "attr.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
  const char *g = strrchr(argv[1], '/'); g = g ? g + 1 : argv[1];
  printf("\n=== test_attr: %s ===\n", g);
  printf("  %-26s %12.4f s\n", "time (attraction)", t);
  printf("  %-26s %12.2e    (expected: ~1e-5 weighted, 0 unweighted)\n", "F_attr rel. error", rel_err(Fattr, R.Fattr, 2 * W.n));
  printf("  %-26s %12.1e %.1e   (expected: ~0)\n", "sum of all forces (x, y)", sx, sy);
  return 0;
}
