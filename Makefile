# Μεταγλώττιση:  make            (φτιάχνει το tsne_seq και το exp_crossover)
# Τρέξιμο:       ./tsne_seq data/k49_norm_10NN [m] [theta] [reps]
CC      = gcc
CFLAGS  = -O3 -Wall
LDLIBS  = -lmatio -lm
LIB     = src/prob.c src/attr.c src/tree.c src/rep.c starter/data.c
HDR     = src/prob.h src/attr.h src/tree.h src/rep.h starter/data.h

all: tsne_seq exp_crossover

tsne_seq: src/main.c $(LIB) $(HDR)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ src/main.c $(LIB) $(LDLIBS)

exp_crossover: src/exp_crossover.c $(LIB) $(HDR)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ src/exp_crossover.c $(LIB) $(LDLIBS)

clean:
	rm -f tsne_seq exp_crossover

.PHONY: all clean
