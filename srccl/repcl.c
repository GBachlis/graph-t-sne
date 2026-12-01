/* repcl.c -- Βήμα 3 (έκδοση OpenCilk): άπωση. */
#include "repcl.h"
#include <cilk/cilk.h>

/* Reducer για άθροισμα doubles: κάθε worker έχει δικό του αντίγραφο (που ξεκινάει
 * από 0 με τη zero_d), και στο τέλος τα αντίγραφα ενώνονται με την add_d. */
static void zero_d(void *v) { *(double *)v = 0.0; }
static void add_d(void *l, void *r) { *(double *)l += *(double *)r; }
static void zero_i(void *v) { *(int64_t *)v = 0; }
static void add_i(void *l, void *r) { *(int64_t *)l += *(int64_t *)r; }

double compute_rep_exact(const double *Y, int64_t n, double *Frep) {
  /* OpenCilk: το Z είναι reducer: κάθε worker αθροίζει σε δικό του αντίγραφο */
  double cilk_reducer(zero_d, add_d) Z = 0;         /* το άθροισμα όλων των q */
  cilk_for (int64_t i = 0; i < n; i++) {            /* για κάθε κόμβο i */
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
  double Zt = Z;                                    /* η τελική τιμή του reducer */
  cilk_for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Zt; /* τώρα που ξέρουμε το Z */
  return Zt;
}

/* Barnes–Hut για ΕΝΑ σημείο i: γράφει τη δύναμη στα *fx_out, *fy_out,
 * τα κελιά που επισκέφθηκε στο *visited, και επιστρέφει το zi. */
static double bh_point(const tree_t *T, const double *Y, int64_t i, double theta2,
                       double *fx_out, double *fy_out, int64_t *visited) {
  double xi = Y[2 * i], yi = Y[2 * i + 1];
  double fx = 0, fy = 0, zi = 0;
  int64_t stack[4 * TREE_MAXDEPTH + 4];   /* κελιά που περιμένουν να εξεταστούν */
  int top = 0;                            /* πόσα κελιά έχει η στοίβα */
  int64_t vis = 0;
  stack[top++] = 0;                       /* ξεκινάμε από τη ρίζα */

  while (top > 0) {
    const node_t *nd = &T->nodes[stack[--top]];   /* βγάλε ένα κελί από τη στοίβα */
    vis++;
    if (nd->same) {                                /* φύλλο με N ίδια σημεία: ΑΚΡΙΒΩΣ ένα σώμα */
      double N = (double)(nd->end - nd->start);
      int64_t j0 = T->perm[nd->start];
      double ex = xi - Y[2 * j0], ey = yi - Y[2 * j0 + 1];
      if (ex == 0 && ey == 0) { zi += N - 1; continue; }  /* το i είναι ένα από αυτά: q = 1, δύναμη 0 */
      double q = 1.0 / (1.0 + ex * ex + ey * ey);
      zi += N * q;
      fx += N * q * q * ex;
      fy += N * q * q * ey;
      continue;
    }
    double dx = xi - nd->comx, dy = yi - nd->comy;
    double d2 = dx * dx + dy * dy;                 /* απόσταση² από το κέντρο μάζας */
    double r2 = 8.0 * nd->h * nd->h;               /* διαγώνιος² = (2h·√2)² = 8h² */

    if (r2 < theta2 * d2) {                        /* r/d < θ: αρκετά μακριά, ΕΝΑ σώμα */
      double N = (double)(nd->end - nd->start);
      double q = 1.0 / (1.0 + d2);
      zi += N * q;
      fx += N * q * q * dx;
      fy += N * q * q * dy;
      continue;
    }
    int leaf = 1;                                  /* αλλιώς: άνοιξε το κελί */
    for (int c = 0; c < 4; c++)
      if (nd->child[c] >= 0) { stack[top++] = nd->child[c]; leaf = 0; }
    if (leaf)                                      /* φύλλο: τα σημεία του ένα ένα */
      for (int64_t k = nd->start; k < nd->end; k++) {
        int64_t j = T->perm[k];
        if (j == i) continue;                      /* όχι τον εαυτό του */
        double ex = xi - Y[2 * j], ey = yi - Y[2 * j + 1];
        double q = 1.0 / (1.0 + ex * ex + ey * ey);
        zi += q;
        fx += q * q * ex;
        fy += q * q * ey;
      }
  }
  *fx_out = fx; *fy_out = fy; *visited = vis;
  return zi;
}

double compute_rep(const tree_t *T, const double *Y, double theta, double *Frep, int64_t *visits) {
  double theta2 = theta * theta;
  /* OpenCilk: κάθε σημείο ανεξάρτητα. Το Z και το total είναι κοινά: reducers. */
  double cilk_reducer(zero_d, add_d) Z = 0;
  int64_t cilk_reducer(zero_i, add_i) total = 0;
  cilk_for (int64_t i = 0; i < T->n; i++) {        /* για κάθε σημείο */
    double fx, fy;
    int64_t v;
    Z += bh_point(T, Y, i, theta2, &fx, &fy, &v);
    Frep[2 * i] = fx;                              /* προσωρινά, χωρίς το 1/Z */
    Frep[2 * i + 1] = fy;
    total += v;
  }
  double Zt = Z;                                   /* η τελική τιμή του reducer */
  cilk_for (int64_t k = 0; k < 2 * T->n; k++) Frep[k] /= Zt;
  if (visits) *visits = total;
  return Zt;
}
