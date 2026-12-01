/* treemp.c -- Βήμα 3α, έκδοση OpenMP: προσαρμοστικό quadtree σε πίνακες.
 * Τα μεγάλα κελιά κοντά στη ρίζα σπάνε σειριακά, και τα υπόδεντρα κάτω από
 * αυτά χτίζονται παράλληλα. Με 1 νήμα, η κατασκευή είναι η σειριακή. */
#include "treemp.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Κελιά με περισσότερα σημεία από αυτό σπάνε σειριακά στην κορυφή. Τα μικρότερα
 * γίνονται ρίζες υπόδεντρων που χτίζονται από διαφορετικά νήματα. */
#define PAR_CUTOFF 4096

/* Η «σύνορο» της σειριακής κορυφής: ποια κελιά (και σε ποιο βάθος) θα χτιστούν παράλληλα. */
typedef struct { int64_t *cell; int *depth; int64_t count, cap; } frontier_t;

/* Σε ποιο τέταρτο του κελιού (cx, cy) πέφτει το σημείο i:
 * 0 = κάτω αριστερά, 1 = κάτω δεξιά, 2 = πάνω αριστερά, 3 = πάνω δεξιά. */
static int quadrant(const double *Y, int64_t i, double cx, double cy) {
  return (Y[2 * i] >= cx ? 1 : 0) + (Y[2 * i + 1] >= cy ? 2 : 0);
}

/* Φτιάχνει ένα νέο κελί στο τέλος του πίνακα και επιστρέφει τη θέση του. */
static int64_t new_node(tree_t *T, double cx, double cy, double h, int64_t start, int64_t end) {
  if (T->count == T->cap) {                       /* γέμισε ο πίνακας: διπλασίασέ τον */
    T->cap *= 2;
    T->nodes = realloc(T->nodes, T->cap * sizeof *T->nodes);
  }
  node_t *c = &T->nodes[T->count];
  c->cx = cx; c->cy = cy; c->h = h;
  c->start = start; c->end = end;
  for (int q = 0; q < 4; q++) c->child[q] = -1;   /* ακόμα χωρίς παιδιά */
  c->comx = c->comy = 0;
  c->same = 0;
  return T->count++;
}

/* Σπάει το κελί c σε 4 παιδιά, αν έχει πάνω από m σημεία, και συνεχίζει στα παιδιά.
 * F == NULL: κανονική (σειριακή) κατασκευή.
 * F != NULL: σταματάει στα κελιά με <= PAR_CUTOFF σημεία και τα γράφει στο F. */
static void build_rec(tree_t *T, const double *Y, int64_t c, int depth, frontier_t *F) {
  int64_t s = T->nodes[c].start, e = T->nodes[c].end;
  if (F && e - s <= PAR_CUTOFF) {                           /* θα χτιστεί αργότερα, παράλληλα */
    if (F->count == F->cap) {
      F->cap *= 2;
      F->cell  = realloc(F->cell,  F->cap * sizeof *F->cell);
      F->depth = realloc(F->depth, F->cap * sizeof *F->depth);
    }
    F->cell[F->count] = c; F->depth[F->count] = depth; F->count++;
    return;
  }
  if (e - s <= T->m || depth >= TREE_MAXDEPTH) return;      /* φύλλο: σταματάμε */

  /* (0) Αν όλα τα σημεία είναι ακριβώς ίδια, δεν θα χωριστούν ποτέ: φύλλο. */
  int64_t i0 = T->perm[s];
  int same = 1;
  for (int64_t k = s + 1; k < e && same; k++) {
    int64_t i = T->perm[k];
    if (Y[2 * i] != Y[2 * i0] || Y[2 * i + 1] != Y[2 * i0 + 1]) same = 0;
  }
  if (same) { T->nodes[c].same = 1; return; }

  double cx = T->nodes[c].cx, cy = T->nodes[c].cy, h = T->nodes[c].h;

  /* (1) Μέτρα πόσα σημεία πέφτουν σε κάθε τέταρτο. */
  int64_t cnt[4] = {0, 0, 0, 0};
  for (int64_t k = s; k < e; k++) cnt[quadrant(Y, T->perm[k], cx, cy)]++;

  /* (2) Πού ξεκινάει το κομμάτι κάθε τετάρτου μέσα στο [s, e). */
  int64_t off[4], pos[4];
  off[0] = s;
  for (int q = 1; q < 4; q++) off[q] = off[q - 1] + cnt[q - 1];
  for (int q = 0; q < 4; q++) pos[q] = off[q];

  /* (3) Ξαναγράψε τα σημεία ομαδοποιημένα ανά τέταρτο (counting sort). */
  for (int64_t k = s; k < e; k++) {
    int64_t i = T->perm[k];
    T->tmp[pos[quadrant(Y, i, cx, cy)]++] = i;
  }
  for (int64_t k = s; k < e; k++) T->perm[k] = T->tmp[k];

  /* (4) Ένα παιδί για κάθε τέταρτο που έχει σημεία, και αναδρομή μέσα του. */
  for (int q = 0; q < 4; q++) {
    if (cnt[q] == 0) continue;
    double ccx = cx + ((q & 1) ? h / 2 : -h / 2);   /* δεξιά ή αριστερά */
    double ccy = cy + ((q & 2) ? h / 2 : -h / 2);   /* πάνω ή κάτω */
    int64_t ch = new_node(T, ccx, ccy, h / 2, off[q], off[q] + cnt[q]);
    T->nodes[c].child[q] = ch;      /* ΟΧΙ μέσω παλιού δείκτη: η new_node ίσως μετακίνησε τον πίνακα */
    build_rec(T, Y, ch, depth + 1, F);
  }
}

#ifdef _OPENMP
/* Παράλληλη κατασκευή, σε τρεις φάσεις:
 * (1) σειριακά: σπάσε μόνο τα μεγάλα κελιά της κορυφής. Τα κελιά με <= PAR_CUTOFF
 *     σημεία γίνονται ρίζες υπόδεντρων (το «σύνορο» F).
 * (2) παράλληλα: κάθε υπόδεντρο χτίζεται από ένα νήμα σε ΔΙΚΟ του πίνακα κελιών.
 *     Χρησιμοποιούν τους κοινούς perm και tmp, αλλά σε ξένα μεταξύ τους κομμάτια.
 * (3) σειριακά: τα υπόδεντρα αντιγράφονται στο τέλος του κοινού πίνακα κελιών,
 *     με διορθωμένους αριθμούς παιδιών. */
static void build_parallel(tree_t *T, const double *Y) {
  frontier_t F = {malloc(64 * sizeof(int64_t)), malloc(64 * sizeof(int)), 0, 64};
  build_rec(T, Y, 0, 0, &F);                                 /* (1) */

  node_t **sub = malloc(F.count * sizeof *sub);
  int64_t *subcount = malloc(F.count * sizeof *subcount);
  #pragma omp parallel for schedule(dynamic, 1)
  for (int64_t f = 0; f < F.count; f++) {                    /* (2) */
    tree_t L = *T;                                           /* ίδια perm, tmp, n, m */
    L.cap = 64; L.count = 0;
    L.nodes = malloc(L.cap * sizeof *L.nodes);               /* ιδιωτικός πίνακας κελιών */
    L.nodes[L.count++] = T->nodes[F.cell[f]];                /* αντίγραφο της ρίζας του υπόδεντρου */
    build_rec(&L, Y, 0, F.depth[f], NULL);
    sub[f] = L.nodes; subcount[f] = L.count;
  }

  for (int64_t f = 0; f < F.count; f++) {                    /* (3) */
    int64_t cnt = subcount[f];
    if (cnt > 1) {
      int64_t off = T->count - 1;            /* το τοπικό κελί k (>= 1) γίνεται off + k */
      while (T->count + cnt - 1 > T->cap) T->cap *= 2;
      T->nodes = realloc(T->nodes, T->cap * sizeof *T->nodes);
      for (int64_t k = 1; k < cnt; k++) {
        node_t nd = sub[f][k];
        for (int q = 0; q < 4; q++) if (nd.child[q] >= 0) nd.child[q] += off;
        T->nodes[T->count++] = nd;
      }
      for (int q = 0; q < 4; q++)
        if (sub[f][0].child[q] >= 0) T->nodes[F.cell[f]].child[q] = sub[f][0].child[q] + off;
    }
    T->nodes[F.cell[f]].same = sub[f][0].same;    /* ίσως είναι φύλλο με ίδια σημεία */
    free(sub[f]);
  }
  free(sub); free(subcount); free(F.cell); free(F.depth);
}
#endif

void tree_build(tree_t *T, const double *Y, int64_t n, int m) {
  T->n = n; T->m = m;
  T->perm = malloc(n * sizeof *T->perm);
  T->tmp  = malloc(n * sizeof *T->tmp);
  for (int64_t i = 0; i < n; i++) T->perm[i] = i;           /* αρχικά: 0, 1, ..., n-1 */
  T->cap = 1024; T->count = 0;
  T->nodes = malloc(T->cap * sizeof *T->nodes);

  /* Το τετράγωνο της ρίζας: χωράει όλα τα σημεία. */
  double xmin = Y[0], xmax = Y[0], ymin = Y[1], ymax = Y[1];
  for (int64_t i = 1; i < n; i++) {
    xmin = fmin(xmin, Y[2 * i]);     xmax = fmax(xmax, Y[2 * i]);
    ymin = fmin(ymin, Y[2 * i + 1]); ymax = fmax(ymax, Y[2 * i + 1]);
  }
  double h = 0.5 * fmax(xmax - xmin, ymax - ymin);
  new_node(T, 0.5 * (xmin + xmax), 0.5 * (ymin + ymax), h, 0, n);   /* ρίζα = κελί 0 */
#ifdef _OPENMP
  if (omp_get_max_threads() > 1 && n > PAR_CUTOFF) { build_parallel(T, Y); return; }
#endif
  build_rec(T, Y, 0, 0, NULL);
}

/* Το κέντρο μάζας του κελιού c, όταν τα παιδιά του (αν έχει) είναι ήδη έτοιμα. */
static void com_combine(tree_t *T, const double *Y, int64_t c) {
  node_t *nd = &T->nodes[c];          /* εδώ ο πίνακας δεν μετακινείται πια: ο δείκτης είναι ασφαλής */
  double sx = 0, sy = 0;
  int leaf = 1;
  for (int q = 0; q < 4; q++) {
    int64_t ch = nd->child[q];
    if (ch < 0) continue;
    leaf = 0;
    double N = (double)(T->nodes[ch].end - T->nodes[ch].start);
    sx += N * T->nodes[ch].comx;                           /* σταθμισμένο με το πλήθος του */
    sy += N * T->nodes[ch].comy;
  }
  if (leaf)                                                /* φύλλο: άθροισε τα σημεία του */
    for (int64_t k = nd->start; k < nd->end; k++) {
      sx += Y[2 * T->perm[k]];
      sy += Y[2 * T->perm[k] + 1];
    }
  double N = (double)(nd->end - nd->start);
  nd->comx = sx / N;
  nd->comy = sy / N;
}

/* Κέντρα μάζας, από τα φύλλα προς τη ρίζα (σειριακά): πρώτα τα παιδιά, μετά το κελί. */
static void com_rec(tree_t *T, const double *Y, int64_t c) {
  for (int q = 0; q < 4; q++)
    if (T->nodes[c].child[q] >= 0) com_rec(T, Y, T->nodes[c].child[q]);
  com_combine(T, Y, c);
}

#ifdef _OPENMP
/* Το ίδιο με tasks: τα παιδιά ενός μεγάλου κελιού υπολογίζονται από διαφορετικά νήματα.
 * Τα μικρά κελιά (<= PAR_CUTOFF σημεία) γίνονται σειριακά, γιατί ένα task κοστίζει. */
static void com_par(tree_t *T, const double *Y, int64_t c) {
  if (T->nodes[c].end - T->nodes[c].start <= PAR_CUTOFF) { com_rec(T, Y, c); return; }
  for (int q = 0; q < 4; q++) {
    int64_t ch = T->nodes[c].child[q];
    if (ch >= 0) {
      #pragma omp task
      com_par(T, Y, ch);
    }
  }
  #pragma omp taskwait                                    /* περίμενε όλα τα παιδιά */
  com_combine(T, Y, c);
}
#endif

void tree_com(tree_t *T, const double *Y) {
#ifdef _OPENMP
  if (omp_get_max_threads() > 1) {
    #pragma omp parallel
    #pragma omp single                                     /* ένα νήμα ξεκινάει, τα άλλα παίρνουν tasks */
    com_par(T, Y, 0);
    return;
  }
#endif
  com_rec(T, Y, 0);
}

/* Ελέγχει το δέντρο και τυπώνει μια περίληψη. Επιστρέφει πόσα προβλήματα βρήκε. */
int64_t tree_check(const tree_t *T, const double *Y) {
  int64_t bad = 0, leaves = 0, in_leaves = 0;
  double tol = 1e-12 * T->nodes[0].h;                      /* ανοχή για στρογγυλοποιήσεις */
  for (int64_t c = 0; c < T->count; c++) {
    const node_t *nd = &T->nodes[c];
    int leaf = 1;
    for (int q = 0; q < 4; q++) if (nd->child[q] >= 0) leaf = 0;
    if (!leaf) continue;
    leaves++;
    in_leaves += nd->end - nd->start;
    for (int64_t k = nd->start; k < nd->end; k++) {        /* είναι κάθε σημείο μέσα στο τετράγωνό του; */
      int64_t i = T->perm[k];
      if (fabs(Y[2 * i] - nd->cx) > nd->h + tol || fabs(Y[2 * i + 1] - nd->cy) > nd->h + tol) bad++;
    }
  }
  if (in_leaves != T->n) bad++;                            /* τα φύλλα πρέπει να έχουν όλα τα σημεία */
  double mx = 0, my = 0;                                   /* κέντρο μάζας ρίζας = μέσος όρος όλων */
  for (int64_t i = 0; i < T->n; i++) { mx += Y[2 * i]; my += Y[2 * i + 1]; }
  mx /= T->n; my /= T->n;
  if (fabs(mx - T->nodes[0].comx) > 1e-9 * (1 + fabs(mx)) || fabs(my - T->nodes[0].comy) > 1e-9 * (1 + fabs(my))) bad++;
  printf("  %-26s %12lld\n", "cells", (long long)T->count);
  printf("  %-26s %12lld\n", "leaves", (long long)leaves);
  printf("  %-26s %12lld    (expected: n = %lld)\n", "points in leaves", (long long)in_leaves, (long long)T->n);
  printf("  %-26s %12lld    (expected: 0)\n", "problems found", (long long)bad);
  return bad;
}

void tree_free(tree_t *T) { free(T->nodes); free(T->perm); free(T->tmp); }
