/* reppt.h -- Βήμα 3: η άπωση ανάμεσα σε όλα τα ζευγάρια σημείων. */
#ifndef REP_H
#define REP_H
#include <stdint.h>
#include "treept.h"

/* Άμεσος (ακριβής) υπολογισμός, κόστος O(n²):
 *   Z       = Σ_{i≠j} q_ij,  με q_ij = 1 / (1 + d_ij²)
 *   F_rep_i = (1/Z) · Σ_{j≠i} q_ij² · (y_i − y_j)
 * Y    : οι θέσεις, ο κόμβος i στα Y[2i], Y[2i+1] (μέγεθος 2n)
 * Frep : εδώ γράφεται η άπωση, με την ίδια διάταξη (μέγεθος 2n)
 * Επιστρέφει το Z. */
double compute_rep_exact(const double *Y, int64_t n, double *Frep);

/* Barnes–Hut, κόστος περίπου O(n log n). Ίδιοι τύποι, αλλά ένα κελί
 * αρκετά μακριά (διαγώνιος / απόσταση < theta) μετράει σαν ένα σώμα.
 * T      : το quadtree των Y, με έτοιμα τα κέντρα μάζας (tree_build + tree_com)
 * visits : αν δεν είναι NULL, γράφεται εκεί πόσα κελιά επισκέφθηκαν συνολικά
 * Επιστρέφει το Z. */
double compute_rep(const tree_t *T, const double *Y, double theta, double *Frep, int64_t *visits);

#endif
