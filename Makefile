# Μεταγλώττιση:  make            (φτιάχνει όλα τα προγράμματα)
#
#   tsne_seq       σειριακό           από τον φάκελο src/
#   tsne_omp       OpenMP             από τον φάκελο srcmp/
#   tsne_cilk      OpenCilk           από τον φάκελο srccl/
#   tsne_pth       Pthreads           από τον φάκελο srcpt/
#   exp_crossover  πείραμα: άμεση άπωση έναντι Barnes-Hut (σειριακό, από src/)
#   exp_crossover_omp  το ίδιο πείραμα, παράλληλο με OpenMP (από srcmp/)
#
# Τρέξιμο:  ./tsne_seq data/k49_norm_10NN [m] [theta] [reps]
#           OMP_NUM_THREADS=2 ./tsne_omp data/k49_norm_10NN [m] [theta] [reps]
#           CILK_NWORKERS=2 ./tsne_cilk data/k49_norm_10NN [m] [theta] [reps]
#           PT_NUM_THREADS=2 ./tsne_pth data/k49_norm_10NN [m] [theta] [reps]
CC      = gcc
CILKCC  = /opt/opencilk-3.0.0/bin/clang     # ο compiler του OpenCilk (τον εγκατέστησε το env/setup.sh)
CFLAGS  = -O3 -Wall
LDLIBS  = -lmatio -lm

SEQ     = src/main.c src/prob.c src/attr.c src/tree.c src/rep.c starter/data.c
SEQ_H   = src/prob.h src/attr.h src/tree.h src/rep.h starter/data.h
OMP     = srcmp/mainmp.c srcmp/probmp.c srcmp/attrmp.c srcmp/treemp.c srcmp/repmp.c starter/data.c
OMP_H   = srcmp/probmp.h srcmp/attrmp.h srcmp/treemp.h srcmp/repmp.h starter/data.h
CILK    = srccl/maincl.c srccl/probcl.c srccl/attrcl.c srccl/treecl.c srccl/repcl.c starter/data.c
CILK_H  = srccl/probcl.h srccl/attrcl.h srccl/treecl.h srccl/repcl.h starter/data.h
PTH     = srcpt/mainpt.c srcpt/probpt.c srcpt/attrpt.c srcpt/treept.c srcpt/reppt.c srcpt/parpt.c starter/data.c
PTH_H   = srcpt/probpt.h srcpt/attrpt.h srcpt/treept.h srcpt/reppt.h srcpt/parpt.h starter/data.h

all: tsne_seq tsne_omp tsne_cilk tsne_pth exp_crossover exp_crossover_omp

tsne_seq: $(SEQ) $(SEQ_H)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ $(SEQ) $(LDLIBS)

tsne_omp: $(OMP) $(OMP_H)
	$(CC) $(CFLAGS) -fopenmp -Isrcmp -Istarter -o $@ $(OMP) $(LDLIBS)

tsne_cilk: $(CILK) $(CILK_H)
	$(CILKCC) $(CFLAGS) -fopencilk -Isrccl -Istarter -o $@ $(CILK) $(LDLIBS)

tsne_pth: $(PTH) $(PTH_H)
	$(CC) $(CFLAGS) -pthread -Isrcpt -Istarter -o $@ $(PTH) $(LDLIBS)

exp_crossover: src/exp_crossover.c src/tree.c src/rep.c starter/data.c $(SEQ_H)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ src/exp_crossover.c src/tree.c src/rep.c starter/data.c $(LDLIBS)

exp_crossover_omp: srcmp/exp_crossovermp.c srcmp/treemp.c srcmp/repmp.c starter/data.c $(OMP_H)
	$(CC) $(CFLAGS) -fopenmp -Isrcmp -Istarter -o $@ srcmp/exp_crossovermp.c srcmp/treemp.c srcmp/repmp.c starter/data.c $(LDLIBS)

clean:
	rm -f tsne_seq tsne_omp tsne_cilk tsne_pth exp_crossover exp_crossover_omp

.PHONY: all clean
