/* treecl.h -- Βήμα 3α: quadtree πάνω στα σημεία Y και κέντρα μάζας. */
#ifndef TREE_H
#define TREE_H
#include <stdint.h>

/* Ένα κελί του δέντρου: ένα τετράγωνο κομμάτι του επιπέδου. */
typedef struct {
  double cx, cy;          /* το κέντρο του τετραγώνου */
  double h;               /* η μισή πλευρά του (διαγώνιος = 2h·√2) */
  int64_t start, end;     /* τα σημεία του: perm[start] .. perm[end-1] */
  int64_t child[4];       /* τα 4 παιδιά (θέσεις στον πίνακα nodes), -1 = δεν υπάρχει */
  double comx, comy;      /* κέντρο μάζας: ο μέσος όρος των σημείων του */
  int same;               /* 1 = φύλλο με > m σημεία, όλα στην ίδια ακριβώς θέση */
} node_t;

/* Όλο το δέντρο. */
typedef struct {
  node_t  *nodes;         /* όλα τα κελιά, η ρίζα είναι το nodes[0] */
  int64_t  count, cap;    /* πόσα κελιά υπάρχουν / πόσα χωράει ο πίνακας */
  int64_t *perm;          /* οι αριθμοί 0..n-1, ταξινομημένοι ώστε κάθε κελί
                             να έχει τα σημεία του σε συνεχόμενες θέσεις */
  int64_t *tmp;           /* βοηθητικός πίνακας για την ταξινόμηση */
  int64_t  n;             /* πόσα σημεία */
  int      m;             /* χωρητικότητα φύλλου: ένα κελί με <= m σημεία δεν σπάει */
} tree_t;

#define TREE_MAXDEPTH 50  /* όριο βάθους, για διπλά ή σχεδόν ίδια σημεία */

void    tree_build(tree_t *T, const double *Y, int64_t n, int m); /* κατασκευή */
void    tree_com(tree_t *T, const double *Y);                     /* κέντρα μάζας */
int64_t tree_check(const tree_t *T, const double *Y);             /* έλεγχος: 0 = όλα καλά */
void    tree_free(tree_t *T);

#endif
