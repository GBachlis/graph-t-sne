# Μεταγλώττιση του σειριακού προγράμματος:  make
# Τρέξιμο:                                   ./tsne_seq data/k49_norm_10NN
CC      = gcc
CFLAGS  = -O3 -Wall
LDLIBS  = -lmatio -lm
SRC     = src/main.c src/prob.c src/attr.c src/tree.c src/rep.c starter/data.c
HDR     = src/prob.h src/attr.h src/tree.h src/rep.h starter/data.h

tsne_seq: $(SRC) $(HDR)
	$(CC) $(CFLAGS) -Isrc -Istarter -o $@ $(SRC) $(LDLIBS)

clean:
	rm -f tsne_seq

.PHONY: clean
