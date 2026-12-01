/* probpt.c -- Βήμα 1 (έκδοση Pthreads).
 *
 * Για κάθε κόμβο i με γείτονες j και βάρη w_ij:
 *   p_{j|i} = (w_ij / wmax_i)^β_i / Σ_k (w_ik / wmax_i)^β_i
 * Το β_i το βρίσκουμε με διχοτόμηση ώστε η εντροπία H_i της γραμμής
 * να ισούται με log(min(u, d_i)).
 * Τέλος: p_ij = (p_{j|i} + p_{i|j}) / (2n).
 */
#include "probpt.h"
#include "parpt.h"
#include <math.h>
#include <stdlib.h>

#define TOL      1e-5   /* |H - στόχος| < TOL : σταματάμε */
#define MAXSTEPS 200    /* μέγιστος αριθμός βημάτων διχοτόμησης */

/* Για δεδομένο β: γράφει τις πιθανότητες στο p[] και επιστρέφει την εντροπία.
 * l[j] = log(w_j / wmax) <= 0, άρα (w_j/wmax)^β = exp(β * l[j]) <= 1:
 * δεν γίνεται ποτέ υπερχείλιση, όσο μεγάλο κι αν είναι το β. */
static double entropy(const double *l, int64_t d, double beta, double *p) {
  double S = 0, SL = 0;
  for (int64_t j = 0; j < d; j++) {
    p[j] = exp(beta * l[j]);
    S  += p[j];
    SL += p[j] * l[j];
  }
  for (int64_t j = 0; j < d; j++) p[j] /= S;
  /* H = -Σ p log p, με log p_j = β l_j - log S  =>  H = log S - β (SL / S) */
  return log(S) - beta * SL / S;
}

/* Μία γραμμή: βάρη w[0..d-1] -> πιθανότητες p[0..d-1], επιστρέφει το β. */
static double row_P(const double *w, int64_t d, double u, double *l, double *p) {
  if (d == 0) return 0.0;                 /* απομονωμένος κόμβος: καμία ακμή, τίποτα να υπολογιστεί */
  double wmax = w[0];
  for (int64_t j = 1; j < d; j++) if (w[j] > wmax) wmax = w[j];
  int all_equal = 1;
  for (int64_t j = 0; j < d; j++) {
    l[j] = log(w[j] / wmax);
    if (w[j] != wmax) all_equal = 0;
  }
  /* Ομοιόμορφη γραμμή: όλα τα βάρη ίσα ή u >= d  =>  β = 0, p = 1/d */
  if (all_equal || u >= (double)d) {
    for (int64_t j = 0; j < d; j++) p[j] = 1.0 / d;
    return 0.0;
  }
  double target = log(u);           /* = log(min(u, d)), αφού εδώ u < d */
  /* Η H(β) ΜΕΙΩΝΕΤΑΙ καθώς αυξάνεται το β (H(0) = log d > στόχος).
   * 1) Βρίσκουμε ένα hi με H(hi) < στόχος, διπλασιάζοντας. */
  double lo = 0, hi = 1, H = entropy(l, d, hi, p);
  int steps = 0;
  while (H > target && steps++ < 64) { lo = hi; hi *= 2; H = entropy(l, d, hi, p); }
  /* 2) Διχοτόμηση στο [lo, hi]. */
  double beta = hi;
  for (steps = 0; steps < MAXSTEPS && fabs(H - target) >= TOL; steps++) {
    beta = 0.5 * (lo + hi);
    H = entropy(l, d, beta, p);
    if (H > target) lo = beta;      /* ακόμα πολύ "απλωμένη": μεγαλύτερο β */
    else            hi = beta;      /* πολύ "συγκεντρωμένη": μικρότερο β */
  }
  return beta;
}

/* Θέση του i μέσα στη λίστα γειτόνων του j (οι γείτονες είναι ταξινομημένοι). */
static int64_t find(const graph_t *W, int64_t j, int64_t i) {
  int64_t a = W->colptr[j], b = W->colptr[j + 1] - 1;
  while (a <= b) {
    int64_t m = (a + b) / 2;
    if (W->row[m] == i) return m;
    if (W->row[m] < i) a = m + 1; else b = m - 1;
  }
  return -1; /* δεν συμβαίνει, αφού ο W είναι συμμετρικός */
}

/* Ό,τι χρειάζονται οι δύο φάσεις, μαζεμένο σε ένα struct για το par_for. */
typedef struct {
  const graph_t *W;
  double u;
  double *beta, *P, *Pc;
  double *lbuf;            /* πρόχειροι πίνακες: dmax θέσεις για ΚΑΘΕ νήμα, ο ένας μετά τον άλλο */
  int64_t dmax;
} prob_args_t;

/* (α) Οι γραμμές lo .. hi-1. Το νήμα tid χρησιμοποιεί το ΔΙΚΟ του κομμάτι του lbuf. */
static void rows_range(int64_t lo, int64_t hi, int tid, void *arg) {
  prob_args_t *a = arg;
  double *l = a->lbuf + (int64_t)tid * a->dmax;     /* ο πρόχειρος πίνακας του νήματος tid */
  for (int64_t i = lo; i < hi; i++) {
    int64_t s = a->W->colptr[i], d = a->W->colptr[i + 1] - s;
    a->beta[i] = row_P(a->W->val + s, d, a->u, l, a->Pc + s);
  }
}

/* (β) Συμμετρικοποίηση για τις γραμμές lo .. hi-1. */
static void sym_range(int64_t lo, int64_t hi, int tid, void *arg) {
  (void)tid;
  prob_args_t *a = arg;
  const graph_t *W = a->W;
  for (int64_t i = lo; i < hi; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      int64_t kk = find(W, j, i);                 /* η αντίστροφη ακμή (j, i) */
      double pij = kk >= 0 ? a->Pc[kk] : 0.0;      /* λείπει (μη συμμετρικός γράφος): 0 */
      a->P[k] = (a->Pc[k] + pij) / (2.0 * W->n);
    }
}

void compute_P(const graph_t *W, double u, double *beta, double *P) {
  int64_t n = W->n, dmax = 0;
  for (int64_t i = 0; i < n; i++) {                 /* σειριακά: πολύ φτηνό */
    int64_t d = W->colptr[i + 1] - W->colptr[i];
    if (d > dmax) dmax = d;
  }
  double *Pc = malloc(W->nnz * sizeof *Pc);         /* οι p_{j|i} */
  /* Pthreads: ένας πρόχειρος πίνακας l για κάθε νήμα (αλλιώς τα νήματα θα
   * έγραφαν το ένα πάνω στα πρόχειρα του άλλου). */
  double *lbuf = malloc((int64_t)par_nthreads() * dmax * sizeof *lbuf);
  prob_args_t a = {W, u, beta, P, Pc, lbuf, dmax};

  /* (α) Δεσμευμένες πιθανότητες, γραμμή-γραμμή. */
  par_for(n, 256, rows_range, &a);
  /* Το par_for επιστρέφει μόνο όταν τελειώσουν ΟΛΕΣ οι γραμμές, οπότε εδώ
   * όλο το Pc είναι έτοιμο (barrier). */
  /* (β) Συμμετρικοποίηση: για την ακμή k = (i, j) χρειαζόμαστε και το p_{i|j},
   *     που βρίσκεται στη γραμμή j, στη θέση του i. */
  par_for(n, 1024, sym_range, &a);
  free(lbuf); free(Pc);
}
