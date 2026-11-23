/* test_rep_exact.c -- άμεση άπωση O(n²), σύγκριση με το -ref.mat.
 * Μόνο για μικρούς γράφους (k49): για τον Amazon θα ήθελε λεπτά. */
#include "data.h"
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
  if (argc != 2 || read_state(argv[1], &S) || read_ref(argv[1], &R)) return 1;
  double *Frep = malloc(2 * S.n * sizeof *Frep);
  double t = now();
  double Z = compute_rep_exact(S.Y0, S.n, Frep);
  t = now() - t;
  double sx = 0, sy = 0;
  for (int64_t i = 0; i < S.n; i++) { sx += Frep[2 * i]; sy += Frep[2 * i + 1]; }
  const char *g = strrchr(argv[1], '/'); g = g ? g + 1 : argv[1];
  printf("\n=== test_rep_exact: %s ===\n", g);
  printf("  %-26s %12.4f s\n", "time (direct O(n^2))", t);
  printf("  %-26s %12.6g    (reference %.6g)\n", "Z", Z, R.Z);
  printf("  %-26s %12.2e    (expected: ~1e-4, the reference is B-H at theta 0.1)\n", "Z rel. error", fabs(Z - R.Z) / R.Z);
  printf("  %-26s %12.2e    (expected: ~1e-4)\n", "F_rep rel. error", rel_err(Frep, R.Frep, 2 * S.n));
  printf("  %-26s %12.1e %.1e   (expected: ~0)\n", "sum of all forces (x, y)", sx, sy);
  return 0;
}
