/* attrpt.h -- Βήμα 2: η έλξη κατά μήκος των ακμών. */
#ifndef ATTR_H
#define ATTR_H
#include "data.h"

/* Για κάθε κόμβο i υπολογίζει την έλξη
 *   F_attr_i = Σ_{j γείτονας του i} p_ij · (1 + d_ij²)^(-1) · (y_i − y_j)
 * W     : ο γράφος (χρησιμοποιούνται μόνο τα colptr και row)
 * P     : τα p_ij, στις ίδιες θέσεις k με το W->val (μέγεθος nnz)
 * Y     : οι θέσεις των σημείων, ο κόμβος i στα Y[2i], Y[2i+1] (μέγεθος 2n)
 * Fattr : εδώ γράφεται το αποτέλεσμα, με την ίδια διάταξη (μέγεθος 2n) */
void compute_attr(const graph_t *W, const double *P, const double *Y, double *Fattr);

#endif
