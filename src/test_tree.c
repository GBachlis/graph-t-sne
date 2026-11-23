/* test_tree.c -- χτίζει το quadtree των Y0, το χρονομετρεί και το ελέγχει.
 * Χρήση: ./test_tree data/<graph> [m]   (προεπιλογή m = 8) */
#include "data.h"
#include "tree.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
  state_t S;
  if (argc < 2 || read_state(argv[1], &S)) return 1;
  int m = argc > 2 ? atoi(argv[2]) : 8;
  tree_t T;
  double t0 = now();
  tree_build(&T, S.Y0, S.n, m);
  double t1 = now();
  tree_com(&T, S.Y0);
  double t2 = now();
  const char *g = strrchr(argv[1], '/'); g = g ? g + 1 : argv[1];
  printf("\n=== test_tree: %s (m = %d) ===\n", g, m);
  printf("  %-26s %12.4f s\n", "time (tree build)", t1 - t0);
  printf("  %-26s %12.4f s\n", "time (centers of mass)", t2 - t1);
  int64_t bad = tree_check(&T, S.Y0);
  tree_free(&T);
  return bad != 0;
}
