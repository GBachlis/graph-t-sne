/* attrpt.c -- Βήμα 2 (έκδοση Pthreads): έλξη = γινόμενο αραιού επί πυκνού πίνακα. */
#include "attrpt.h"
#include "parpt.h"

/* Ό,τι χρειάζεται η δουλειά, μαζεμένο σε ένα struct για το par_for. */
typedef struct { const graph_t *W; const double *P, *Y; double *Fattr; } attr_args_t;

/* Η δουλειά ενός κομματιού: οι κόμβοι lo .. hi-1 (το ίδιο σώμα με το σειριακό). */
static void attr_range(int64_t lo, int64_t hi, int tid, void *arg) {
  (void)tid;                                        /* εδώ δεν χρειάζεται */
  attr_args_t *a = arg;
  const graph_t *W = a->W;
  const double *P = a->P, *Y = a->Y;
  for (int64_t i = lo; i < hi; i++) {               /* για κάθε κόμβο i του κομματιού */
    double xi = Y[2 * i], yi = Y[2 * i + 1];        /* η θέση του i */
    double fx = 0, fy = 0;                          /* η δύναμη στον i, ξεκινάει από 0 */
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {   /* για κάθε γείτονα */
      int64_t j = W->row[k];                        /* ποιος είναι ο γείτονας */
      double dx = xi - Y[2 * j];                    /* y_i − y_j, οριζόντια */
      double dy = yi - Y[2 * j + 1];                /* y_i − y_j, κάθετα */
      double a = P[k] / (1.0 + dx * dx + dy * dy); /* p_ij · (1 + d²)^(-1) */
      fx += a * dx;
      fy += a * dy;
    }
    a->Fattr[2 * i]     = fx;                       /* γράψε το αποτέλεσμα */
    a->Fattr[2 * i + 1] = fy;
  }
}

void compute_attr(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  /* Pthreads: κομμάτια των 1024 κόμβων, δυναμικά. Κάθε i γράφει μόνο τα δικά του
   * Fattr, οπότε δεν υπάρχει race. */
  attr_args_t a = {W, P, Y, Fattr};
  par_for(W->n, 1024, attr_range, &a);
}
