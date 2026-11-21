/* test_rep_exact.c -- άμεση άπωση O(n²), σύγκριση με το -ref.mat.
 * Μόνο για μικρούς γράφους (k49): για τον Amazon θα ήθελε λεπτά. */
#include "data.h"
#include "rep.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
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
  printf("%s: άμεση άπωση σε %.2f s | Z = %.6g (αναφορά %.6g, σχετ. σφάλμα %.2e) | σφάλμα Frep = %.2e | άθροισμα = (%.1e, %.1e)\n",
         argv[1], t, Z, R.Z, fabs(Z - R.Z) / R.Z, rel_err(Frep, R.Frep, 2 * S.n), sx, sy);
  return 0;
}
