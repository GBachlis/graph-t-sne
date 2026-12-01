/* tree.c -- Βήμα 3α (σειριακή έκδοση): προσαρμοστικό quadtree σε πίνακες. */
#include "tree.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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

/* Σπάει το κελί c σε 4 παιδιά, αν έχει πάνω από m σημεία, και συνεχίζει στα παιδιά. */
static void build_rec(tree_t *T, const double *Y, int64_t c, int depth) {
  int64_t s = T->nodes[c].start, e = T->nodes[c].end;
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
    build_rec(T, Y, ch, depth + 1);
  }
}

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
  build_rec(T, Y, 0, 0);
}

/* Κέντρα μάζας, από τα φύλλα προς τη ρίζα. */
static void com_rec(tree_t *T, const double *Y, int64_t c) {
  node_t *nd = &T->nodes[c];          /* εδώ ο πίνακας δεν μετακινείται πια: ο δείκτης είναι ασφαλής */
  double sx = 0, sy = 0;
  int leaf = 1;
  for (int q = 0; q < 4; q++) {
    int64_t ch = nd->child[q];
    if (ch < 0) continue;
    leaf = 0;
    com_rec(T, Y, ch);                                     /* πρώτα το παιδί */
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

void tree_com(tree_t *T, const double *Y) { com_rec(T, Y, 0); }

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
