/* maincl.c -- Έκδοση OpenCilk: μία κλίση του t-SNE για έναν γράφο.
 * Πόσοι workers (νήματα): με τη μεταβλητή CILK_NWORKERS, π.χ.
 *   CILK_NWORKERS=4 ./tsne_cilk data/k49_norm_10NN
 *
 * Χρήση: ./tsne_cilk data/<graph> [m] [theta] [reps]
 *   m     : χωρητικότητα φύλλου του quadtree (προεπιλογή 16, από τα πειράματα)
 *   theta : παράμετρος Barnes–Hut (προεπιλογή: από το -Y0.mat, δηλαδή 0.5)
 *   reps  : πόσες φορές να τρέξει κάθε φάση· κρατάμε τη διάμεσο (προεπιλογή 1)
 *
 * Γράφει:
 *   results/<version>/<graph>/beta.bin, Fattr.bin, Frep.bin, grad.bin  (σκέτοι doubles)
 *   results/<version>/<graph>/info.txt                                 (Z, παράμετροι, διάταξη)
 *   μία γραμμή στο results/timings.csv                       (χρόνοι και σφάλματα)
 */
#include "data.h"
#include "probcl.h"
#include "attrcl.h"
#include "treecl.h"
#include "repcl.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <cilk/cilk_api.h>

#define MAXREPS 101
enum { PH_P, PH_ATTR, PH_BUILD, PH_COM, PH_WALK, NPH };   /* οι 5 φάσεις */
static const char *phase_name[NPH] = {"P (step 1)", "attraction (step 2)", "tree build (step 3a)",
                                      "centers of mass (3a)", "B-H walk (step 3b)"};

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* max|x − x_ref| / max|x_ref|, όπως το ορίζει η εκφώνηση */
static double rel_err(const double *x, const double *ref, int64_t len) {
  double e = 0, m = 0;
  for (int64_t k = 0; k < len; k++) { e = fmax(e, fabs(x[k] - ref[k])); m = fmax(m, fabs(ref[k])); }
  return e / m;
}

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

/* η διάμεσος k τιμών (τις ταξινομεί) */
static double median(double *v, int k) {
  qsort(v, k, sizeof *v, cmp_double);
  return k % 2 ? v[k / 2] : 0.5 * (v[k / 2 - 1] + v[k / 2]);
}

/* γράφει len doubles σε δυαδικό αρχείο <dir>/<name>.bin */
static void save(const char *dir, const char *name, const double *x, int64_t len) {
  char path[4096];
  snprintf(path, sizeof path, "%s/%s.bin", dir, name);
  FILE *f = fopen(path, "wb");
  if (!f) { perror(path); return; }
  fwrite(x, sizeof *x, len, f);
  fclose(f);
}

int main(int argc, char **argv) {
  if (argc < 2) {
    fprintf(stderr, "usage: %s data/<graph> [m] [theta] [reps]\n", argv[0]);
    return 1;
  }
  graph_t W; state_t S; ref_t R;
  if (read_graph(argv[1], &W) || read_state(argv[1], &S)) return 1;
  /* Το reference είναι προαιρετικό: για έναν νέο γράφο μπορεί να μην υπάρχει. */
  char refpath[4096];
  snprintf(refpath, sizeof refpath, "%s-ref.mat", argv[1]);
  FILE *rf = fopen(refpath, "rb");
  int have_ref = 0;
  memset(&R, 0, sizeof R);
  if (rf) { fclose(rf); have_ref = (read_ref(argv[1], &R) == 0); }
  int m = argc > 2 ? atoi(argv[2]) : 16;
  double theta = argc > 3 ? atof(argv[3]) : S.theta;
  int reps = argc > 4 ? atoi(argv[4]) : 1;
  if (reps < 1) reps = 1;
  if (reps > MAXREPS) reps = MAXREPS;
  int64_t n = W.n;
  const char *gname = strrchr(argv[1], '/');          /* "data/k49_norm_10NN" -> "k49_norm_10NN" */
  gname = gname ? gname + 1 : argv[1];
  const char *version = "cilk";                      /* ποια έκδοση είμαστε */
  int threads = __cilkrts_get_nworkers();            /* πόσοι workers (CILK_NWORKERS) */

  double *beta  = malloc(n * sizeof *beta);
  double *P     = malloc(W.nnz * sizeof *P);
  double *Fattr = malloc(2 * n * sizeof *Fattr);
  double *Frep  = malloc(2 * n * sizeof *Frep);
  double *grad  = malloc(2 * n * sizeof *grad);
  double t[NPH][MAXREPS], Z = 0;
  int64_t visits = 0;

  /* ---- οι 5 φάσεις, reps φορές ---- */
  for (int r = 0; r < reps; r++) {
    double a = now();
    compute_P(&W, S.u, beta, P);                         /* βήμα 1 */
    double b = now();
    compute_attr(&W, P, S.Y0, Fattr);                    /* βήμα 2 */
    double c = now();
    tree_t T;
    tree_build(&T, S.Y0, n, m);                          /* βήμα 3α: δέντρο */
    double d = now();
    tree_com(&T, S.Y0);                                  /* βήμα 3α: κέντρα μάζας */
    double e = now();
    Z = compute_rep(&T, S.Y0, theta, Frep, &visits);     /* βήμα 3β: Barnes–Hut */
    double f = now();
    tree_free(&T);
    t[PH_P][r] = b - a;  t[PH_ATTR][r] = c - b;  t[PH_BUILD][r] = d - c;
    t[PH_COM][r] = e - d; t[PH_WALK][r] = f - e;
  }

  /* ---- βήμα 4: η κλίση ---- */
  for (int64_t k = 0; k < 2 * n; k++) grad[k] = 4.0 * (Fattr[k] - Frep[k]);

  /* ---- χρόνοι: διάμεσος κάθε φάσης ---- */
  double tm[NPH], total = 0;
  for (int p = 0; p < NPH; p++) { tm[p] = median(t[p], reps); total += tm[p]; }

  /* ---- σύγκριση με την αναφορά ---- */
  double eb = NAN, ea = NAN, er = NAN, ez = NAN;      /* NAN = δεν υπάρχει reference */
  if (have_ref) {
    eb = 0;
    for (int64_t i = 0; i < n; i++) eb = fmax(eb, fabs(beta[i] - R.beta[i]));
    ea = rel_err(Fattr, R.Fattr, 2 * n);
    er = rel_err(Frep, R.Frep, 2 * n);
    ez = fabs(Z - R.Z) / R.Z;
  }
  double cpp = (double)visits / n;

  printf("\n=== tsne_%s: %s ===\n", version, gname);
  printf("  n = %lld   nnz = %lld   m = %d   theta = %g   reps = %d   threads = %d\n\n",
         (long long)n, (long long)W.nnz, m, theta, reps, threads);
  printf("  %-26s %12s\n", "phase", "time (s)");
  for (int p = 0; p < NPH; p++) printf("  %-26s %12.4f\n", phase_name[p], tm[p]);
  printf("  %-26s %12.4f\n\n", "total", total);
  if (!have_ref) printf("  (no %s: errors not computed)\n", refpath);
  printf("  %-26s %12s    %s\n", "check vs reference", "error", "expected");
  printf("  %-26s %12.2e    %s\n", "beta (max abs)", eb, "~1e-4 weighted, 0 unweighted");
  printf("  %-26s %12.2e    %s\n", "F_attr (rel)", ea, "~1e-5 weighted, 0 unweighted");
  printf("  %-26s %12.2e    %s\n", "F_rep (rel)", er, "<= ~1e-2");
  printf("  %-26s %12.2e    %s\n", "Z (rel)", ez, "<= ~1e-2");
  printf("  %-26s %12.0f\n", "cells visited per point", cpp);

  /* ---- αποθήκευση αποτελεσμάτων ---- */
  char dir[2048];
  mkdir("results", 0755);
  snprintf(dir, sizeof dir, "results/%s", version);
  mkdir(dir, 0755);
  snprintf(dir, sizeof dir, "results/%s/%s", version, gname);
  mkdir(dir, 0755);
  save(dir, "beta", beta, n);
  save(dir, "Fattr", Fattr, 2 * n);
  save(dir, "Frep", Frep, 2 * n);
  save(dir, "grad", grad, 2 * n);
  char path[4096];
  snprintf(path, sizeof path, "%s/info.txt", dir);
  FILE *f = fopen(path, "w");
  if (f) {
    fprintf(f, "graph %s\nn %lld\nnnz %lld\nZ %.17g\nm %d\ntheta %g\n", gname,
            (long long)n, (long long)W.nnz, Z, m, theta);
    fprintf(f, "# beta.bin: n doubles. Fattr.bin, Frep.bin, grad.bin: 2n doubles,\n"
               "# node i at positions 2i, 2i+1. Little-endian, no header.\n");
    fclose(f);
  }

  /* ---- μία γραμμή στο results/timings.csv ---- */
  const char *csv = "results/timings.csv";
  f = fopen(csv, "r");
  int fresh = (f == NULL);                             /* νέο αρχείο: γράψε και επικεφαλίδα */
  if (f) fclose(f);
  f = fopen(csv, "a");
  if (f) {
    if (fresh)
      fprintf(f, "graph,n,nnz,version,threads,theta,m,reps,t_P,t_attr,t_build,t_com,t_walk,"
                 "t_total,err_beta,err_attr,err_rep,err_Z,cells_per_point\n");
    fprintf(f, "%s,%lld,%lld,%s,%d,%g,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,%.3e,%.3e,%.1f\n",
            gname, (long long)n, (long long)W.nnz, version, threads, theta, m, reps,
            tm[PH_P], tm[PH_ATTR], tm[PH_BUILD], tm[PH_COM], tm[PH_WALK], total,
            eb, ea, er, ez, cpp);
    fclose(f);
  }

  free(beta); free(P); free(Fattr); free(Frep); free(grad);
  free_graph(&W); free(S.Y0); free(R.beta); free(R.Fattr); free(R.Frep);
  return 0;
}
