/* reppt.c -- Βήμα 3 (έκδοση Pthreads): άπωση. */
#include "reppt.h"
#include "parpt.h"

/* ---- κοινό: διαίρεση όλου του Frep με το Z ---- */
typedef struct { double *F; double Z; } div_args_t;
static void div_range(int64_t lo, int64_t hi, int tid, void *arg) {
  (void)tid;
  div_args_t *a = arg;
  for (int64_t k = lo; k < hi; k++) a->F[k] /= a->Z;
}

/* ---- άμεση άπωση ---- */
typedef struct {
  const double *Y; int64_t n; double *Frep;
  double *zpart;           /* reduction «με το χέρι»: ένα μερικό Z για κάθε νήμα */
} exact_args_t;

static void exact_range(int64_t lo, int64_t hi, int tid, void *arg) {
  exact_args_t *a = arg;
  const double *Y = a->Y;
  int64_t n = a->n;
  double zsum = 0;                                  /* το Z αυτού του κομματιού */
  for (int64_t i = lo; i < hi; i++) {               /* για κάθε κόμβο i του κομματιού */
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
    a->Frep[2 * i]     = fx;                        /* προσωρινά, χωρίς το 1/Z */
    a->Frep[2 * i + 1] = fy;
    zsum += zi;
  }
  a->zpart[tid] += zsum;                            /* μόνο το νήμα tid γράφει εδώ: κανένα race */
}

double compute_rep_exact(const double *Y, int64_t n, double *Frep) {
  double zpart[PAR_MAXT] = {0};                     /* ένα μερικό Z για κάθε νήμα */
  exact_args_t a = {Y, n, Frep, zpart};
  par_for(n, 64, exact_range, &a);
  double Z = 0;                                     /* reduction: άθροισε τα μερικά */
  for (int t = 0; t < par_nthreads(); t++) Z += zpart[t];
  div_args_t d = {Frep, Z};
  par_for(2 * n, 65536, div_range, &d);             /* τώρα που ξέρουμε το Z */
  return Z;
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

/* ---- Barnes–Hut ---- */
typedef struct {
  const tree_t *T; const double *Y; double theta2; double *Frep;
  double *zpart;           /* ένα μερικό Z για κάθε νήμα */
  int64_t *vpart;          /* ένα μερικό πλήθος επισκέψεων για κάθε νήμα */
} bh_args_t;

static void bh_range(int64_t lo, int64_t hi, int tid, void *arg) {
  bh_args_t *a = arg;
  double zsum = 0;
  int64_t vsum = 0;
  for (int64_t i = lo; i < hi; i++) {              /* για κάθε σημείο του κομματιού */
    double fx, fy;
    int64_t v;
    zsum += bh_point(a->T, a->Y, i, a->theta2, &fx, &fy, &v);
    a->Frep[2 * i] = fx;                           /* προσωρινά, χωρίς το 1/Z */
    a->Frep[2 * i + 1] = fy;
    vsum += v;
  }
  a->zpart[tid] += zsum;                           /* μόνο το νήμα tid γράφει εδώ */
  a->vpart[tid] += vsum;
}

double compute_rep(const tree_t *T, const double *Y, double theta, double *Frep, int64_t *visits) {
  double zpart[PAR_MAXT] = {0};
  int64_t vpart[PAR_MAXT] = {0};
  bh_args_t a = {T, Y, theta * theta, Frep, zpart, vpart};
  par_for(T->n, 256, bh_range, &a);
  double Z = 0;                                    /* reduction: άθροισε τα μερικά */
  int64_t total = 0;
  for (int t = 0; t < par_nthreads(); t++) { Z += zpart[t]; total += vpart[t]; }
  div_args_t d = {Frep, Z};
  par_for(2 * T->n, 65536, div_range, &d);
  if (visits) *visits = total;
  return Z;
}
