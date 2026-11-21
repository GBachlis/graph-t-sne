/* rep.c -- Βήμα 3 (σειριακή έκδοση): άπωση. */
#include "rep.h"

double compute_rep_exact(const double *Y, int64_t n, double *Frep) {
  double Z = 0;                                     /* το άθροισμα όλων των q */
  for (int64_t i = 0; i < n; i++) {                 /* για κάθε κόμβο i */
    double xi = Y[2 * i], yi = Y[2 * i + 1];        /* η θέση του i */
    double fx = 0, fy = 0, zi = 0;                  /* αθροιστές για τον i */
    for (int64_t j = 0; j < n; j++) {               /* για ΚΑΘΕ άλλον κόμβο j */
      if (j == i) continue;                         /* όχι τον εαυτό του */
      double dx = xi - Y[2 * j];                    /* y_i − y_j */
      double dy = yi - Y[2 * j + 1];
      double q = 1.0 / (1.0 + dx * dx + dy * dy);   /* (1 + d²)^(-1) */
      zi += q;                                      /* συμμετοχή στο Z */
      fx += q * q * dx;                             /* (1 + d²)^(-2) · (y_i − y_j) */
      fy += q * q * dy;
    }
    Frep[2 * i]     = fx;                           /* προσωρινά, χωρίς το 1/Z */
    Frep[2 * i + 1] = fy;
    Z += zi;
  }
  for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Z; /* τώρα που ξέρουμε το Z */
  return Z;
}
