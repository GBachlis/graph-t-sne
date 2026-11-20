/* attr.c -- Βήμα 2 (σειριακή έκδοση): έλξη = γινόμενο αραιού επί πυκνού πίνακα. */
#include "attr.h"

void compute_attr(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  for (int64_t i = 0; i < W->n; i++) {              /* για κάθε κόμβο i */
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
    Fattr[2 * i]     = fx;                          /* γράψε το αποτέλεσμα */
    Fattr[2 * i + 1] = fy;
  }
}
