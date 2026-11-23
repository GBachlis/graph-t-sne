/* test_rep.c -- άπωση με Barnes–Hut: χρόνοι και σύγκριση με την αναφορά.
 * Χρήση: ./test_rep data/<graph> [m] [theta]   (προεπιλογή: m = 8, theta από το αρχείο)
 * Για μικρούς γράφους (n <= 50000) συγκρίνει επιπλέον θ = 0 με την άμεση άπωση. */
#include "data.h"
#include "tree.h"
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

  printf("%s, m = %d, θ = %g: κατασκευή %.4f s, κέντρα μάζας %.4f s, διάσχιση %.4f s\n",
         argv[1], m, theta, t1 - t0, t2 - t1, t3 - t2);
  printf("  σφάλμα Z = %.2e | σφάλμα Frep = %.2e | κελιά ανά σημείο: %.0f\n",
         fabs(Z - R.Z) / R.Z, rel_err(Frep, R.Frep, 2 * n), (double)visits / n);

  if (n <= 50000) {                       /* έλεγχος: θ = 0 πρέπει να δίνει το άμεσο άθροισμα */
    double *F0 = malloc(2 * n * sizeof *F0), *Fe = malloc(2 * n * sizeof *Fe);
    double a = now();
    double Z0 = compute_rep(&T, S.Y0, 0.0, F0, NULL);
    double b = now();
    double Ze = compute_rep_exact(S.Y0, n, Fe);
    double c = now();
    printf("  θ = 0 έναντι άμεσης: διαφορά Z = %.1e, διαφορά Frep = %.1e (χρόνοι %.2f s και %.2f s)\n",
           fabs(Z0 - Ze) / Ze, rel_err(F0, Fe, 2 * n), b - a, c - b);
    free(F0); free(Fe);
  }
  tree_free(&T);
  return 0;
}
