/* test_prob.c -- υπολογίζει β και P και τα συγκρίνει με το -ref.mat */
#include "data.h"
#include "prob.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
  graph_t W; state_t S; ref_t R;
  if (argc != 2 || read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R)) return 1;
  double *beta = malloc(W.n * sizeof *beta), *P = malloc(W.nnz * sizeof *P);
  double t = now();
  compute_P(&W, S.u, beta, P);
  t = now() - t;
  double err = 0, sum = 0;
  for (int64_t i = 0; i < W.n; i++) err = fmax(err, fabs(beta[i] - R.beta[i]));
  for (int64_t k = 0; k < W.nnz; k++) sum += P[k];
  const char *g = strrchr(argv[1], '/'); g = g ? g + 1 : argv[1];
  printf("\n=== test_prob: %s ===\n", g);
  printf("  %-26s %12.4f s\n", "time (P)", t);
  printf("  %-26s %12.2e    (expected: ~1e-4 weighted, 0 unweighted)\n", "max |beta - beta_ref|", err);
  printf("  %-26s %12.10f    (expected: 1)\n", "sum of all p_ij", sum);
  return 0;
}
