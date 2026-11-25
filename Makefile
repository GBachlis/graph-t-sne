# Μεταγλώττιση:  make            (φτιάχνει όλα τα προγράμματα)
#
#   tsne_seq       σειριακό           από τον φάκελο src/
#   tsne_omp       OpenMP             από τον φάκελο srcmp/
#   exp_crossover  πείραμα: άμεση άπωση έναντι Barnes-Hut (σειριακό, από src/)
#
# Τρέξιμο:  ./tsne_seq data/k49_norm_10NN [m] [theta] [reps]
#           OMP_NUM_THREADS=2 ./tsne_omp data/k49_norm_10NN [m] [theta] [reps]
CC      = gcc
CFLAGS  = -O3 -Wall
LDLIBS  = -lmatio -lm

SEQ     = src/main.c src/prob.c src/attr.c src/tree.c src/rep.c starter/data.c
SEQ_H   = src/prob.h src/attr.h src/tree.h src/rep.h starter/data.h
OMP     = srcmp/mainmp.c srcmp/probmp.c srcmp/attrmp.c srcmp/treemp.c srcmp/repmp.c starter/data.c
OMP_H   = srcmp/probmp.h srcmp/attrmp.h srcmp/treemp.h srcmp/repmp.h starter/data.h

all: tsne_seq tsne_omp exp_crossover

tsne_seq: $(SEQ) $(SEQ_H)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ $(SEQ) $(LDLIBS)

tsne_omp: $(OMP) $(OMP_H)
	$(CC) $(CFLAGS) -fopenmp -Isrcmp -Istarter -o $@ $(OMP) $(LDLIBS)

exp_crossover: src/exp_crossover.c src/prob.c src/attr.c src/tree.c src/rep.c starter/data.c $(SEQ_H)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ src/exp_crossover.c src/tree.c src/rep.c starter/data.c $(LDLIBS)

clean:
	rm -f tsne_seq tsne_omp exp_crossover

.PHONY: all clean
