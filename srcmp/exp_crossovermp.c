/* exp_crossovermp.c -- Πείραμα, έκδοση OpenMP: ΠΑΡΑΛΛΗΛΗ άμεση άπωση O(n²)
 * έναντι ΠΑΡΑΛΛΗΛΟΥ Barnes–Hut, για τα πρώτα n σημεία του Y0, για διάφορα n.
 * Ίδιο με το σειριακό exp_crossover.c· αλλάζουν μόνο τα includes (*mp.h),
 * άρα τρέχουν οι παράλληλες compute_rep_exact, tree_build, tree_com, compute_rep.
 * Χρήση: OMP_NUM_THREADS=2 ./exp_crossover_omp data/<graph> [m] [theta]
 * Τυπώνει πίνακα και γράφει τα αποτελέσματα στο results/crossover_par.csv */
#include "data.h"
#include "treemp.h"
#include "repmp.h"
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
static double median(double *v, int k) {
  qsort(v, k, sizeof *v, cmp_double);
  return k % 2 ? v[k / 2] : 0.5 * (v[k / 2 - 1] + v[k / 2]);
}

int main(int argc, char **argv) {
  state_t S;
  if (argc < 2 || read_state(argv[1], &S)) { fprintf(stderr, "usage: %s data/<graph> [m] [theta]\n", argv[0]); return 1; }
  int m = argc > 2 ? atoi(argv[2]) : 16;
  double theta = argc > 3 ? atof(argv[3]) : S.theta;
  const char *gname = strrchr(argv[1], '/');
  gname = gname ? gname + 1 : argv[1];

  int64_t sizes[] = {125, 250, 500, 1000, 2000, 4000, 8000, 16000, 32000, 64000};
  int nsizes = sizeof sizes / sizeof sizes[0];
  double *Frep = malloc(2 * S.n * sizeof *Frep);

  mkdir("results", 0755);
  int threads = omp_get_max_threads();                 /* πόσα νήματα (OMP_NUM_THREADS) */
  FILE *f = fopen("results/crossover_par.csv", "r");
  int fresh = (f == NULL);
  if (f) fclose(f);
  f = fopen("results/crossover_par.csv", "a");
  if (fresh) fprintf(f, "graph,version,threads,n,m,theta,reps,t_exact,t_bh\n");

  printf("\n=== exp_crossover_omp: %s (first n points of Y0, m = %d, theta = %g, threads = %d) ===\n",
         gname, m, theta, threads);
  printf("  %8s %6s %14s %14s %14s\n", "n", "reps", "direct (s)", "B-H (s)", "direct / B-H");
  for (int s = 0; s < nsizes; s++) {
    int64_t n = sizes[s] < S.n ? sizes[s] : S.n;       /* όχι πάνω από όσα σημεία υπάρχουν */
    /* μικρό n: πολλές επαναλήψεις, για να μετρηθεί σωστά ένας πολύ μικρός χρόνος */
    int reps = (int)(2e8 / ((double)n * n));
    if (reps < 3) reps = 3;
    if (reps > 999) reps = 999;
    double *te = malloc(reps * sizeof *te), *tb = malloc(reps * sizeof *tb);
    for (int r = 0; r < reps; r++) {
      double a = now();
      compute_rep_exact(S.Y0, n, Frep);                  /* άμεση */
      double b = now();
      tree_t T;                                          /* Barnes–Hut: δέντρο + κέντρα + διάσχιση */
      tree_build(&T, S.Y0, n, m);
      tree_com(&T, S.Y0);
      compute_rep(&T, S.Y0, theta, Frep, NULL);
      tree_free(&T);
      double c = now();
      te[r] = b - a; tb[r] = c - b;
    }
    double me = median(te, reps), mb = median(tb, reps);
    printf("  %8lld %6d %14.6f %14.6f %14.2f\n", (long long)n, reps, me, mb, me / mb);
    fprintf(f, "%s,omp,%d,%lld,%d,%g,%d,%.9f,%.9f\n", gname, threads, (long long)n, m, theta, reps, me, mb);
    free(te); free(tb);
    if (n == S.n) break;                                 /* φτάσαμε σε όλα τα σημεία */
  }
  printf("  (direct / B-H < 1: the direct sum is faster)\n");
  fclose(f);
  free(Frep);
  return 0;
}
