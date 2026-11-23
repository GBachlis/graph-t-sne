/* test_rep.c -- άπωση με Barnes–Hut: χρόνοι και σύγκριση με την αναφορά.
 * Χρήση: ./test_rep data/<graph> [m] [theta]   (προεπιλογή: m = 8, theta από το αρχείο)
 * Για μικρούς γράφους (n <= 50000) συγκρίνει επιπλέον θ = 0 με την άμεση άπωση. */
#include "data.h"
#include "tree.h"
#include "rep.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static double rel_err(const double *x, const double *ref, int64_t len) {
  double e = 0, m = 0;
  for (int64_t k = 0; k < len; k++) { e = fmax(e, fabs(x[k] - ref[k])); m = fmax(m, fabs(ref[k])); }
  return e / m;
}

int main(int argc, char **argv) {
  state_t S; ref_t R;
  if (argc < 2 || read_state(argv[1], &S) || read_ref(argv[1], &R)) return 1;
  int m = argc > 2 ? atoi(argv[2]) : 8;
  double theta = argc > 3 ? atof(argv[3]) : S.theta;
  int64_t n = S.n;
  double *Frep = malloc(2 * n * sizeof *Frep);

  tree_t T;
  double t0 = now();
  tree_build(&T, S.Y0, n, m);
  double t1 = now();
  tree_com(&T, S.Y0);
  double t2 = now();
  int64_t visits;
  double Z = compute_rep(&T, S.Y0, theta, Frep, &visits);
  double t3 = now();

  const char *g = strrchr(argv[1], '/'); g = g ? g + 1 : argv[1];
  printf("\n=== test_rep (Barnes-Hut): %s (m = %d, theta = %g) ===\n", g, m, theta);
  printf("  %-26s %12.4f s\n", "time (tree build)", t1 - t0);
  printf("  %-26s %12.4f s\n", "time (centers of mass)", t2 - t1);
  printf("  %-26s %12.4f s\n", "time (B-H walk)", t3 - t2);
  printf("  %-26s %12.2e    (limit: ~1e-2)\n", "Z rel. error", fabs(Z - R.Z) / R.Z);
  printf("  %-26s %12.2e    (limit: ~1e-2)\n", "F_rep rel. error", rel_err(Frep, R.Frep, 2 * n));
  printf("  %-26s %12.0f\n", "cells visited per point", (double)visits / n);

  if (n <= 50000) {                       /* έλεγχος: θ = 0 πρέπει να δίνει το άμεσο άθροισμα */
    double *F0 = malloc(2 * n * sizeof *F0), *Fe = malloc(2 * n * sizeof *Fe);
    double a = now();
    double Z0 = compute_rep(&T, S.Y0, 0.0, F0, NULL);
    double b = now();
    double Ze = compute_rep_exact(S.Y0, n, Fe);
    double c = now();
    printf("  check: B-H with theta = 0 vs direct sum\n");
    printf("  %-26s %12.1e    (expected: ~1e-14, round-off only)\n", "Z difference", fabs(Z0 - Ze) / Ze);
    printf("  %-26s %12.1e    (expected: ~1e-14, round-off only)\n", "F_rep difference", rel_err(F0, Fe, 2 * n));
    printf("  %-26s %12.4f s\n", "time (B-H, theta = 0)", b - a);
    printf("  %-26s %12.4f s\n", "time (direct O(n^2))", c - b);
    free(F0); free(Fe);
  }
  tree_free(&T);
  return 0;
}
