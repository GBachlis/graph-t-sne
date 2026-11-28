#!/usr/bin/env bash
# Οι τελικές μετρήσεις της εργασίας, σε τρία κομμάτια.
# Τρέξιμο από τον κεντρικό φάκελο του repo:
#
#   bash scripts/measure.sh part1   k49 + Amazon, όλες οι εκδόσεις, p = 1, 2, 4
#                                   + άμεση άπωση έναντι Barnes–Hut στο k49
#   (εδώ κάνουμε την ΠΡΟΒΛΕΨΗ για το DBLP, πριν το τρέξουμε)
#   bash scripts/measure.sh part2   DBLP, όλες οι εκδόσεις, p = 1, 2, 4
#   bash scripts/measure.sh part3   σειριακά: m και θ (ακρίβεια έναντι χρόνου)
#
# Τα νούμερα πάνε στα results/timings.csv, results/crossover.csv και
# results/crossover_par.csv. Ό,τι τυπώνεται στην οθόνη σώζεται και στο
# results/logs/<part>.txt.
set -e                                   # αν κάτι αποτύχει, σταμάτα

PART=$1
REPS=5                                   # επαναλήψεις κάθε φάσης· κρατάμε τη διάμεσο
M=16                                     # χωρητικότητα φύλλου
THETA=0.5
THREADS="1 2 4"                          # πόσα νήματα δοκιμάζουμε

# Μία εκτέλεση της έκδοσης $1 με $2 νήματα στον γράφο $3.
# Κάθε μοντέλο διαβάζει το πλήθος νημάτων από άλλη μεταβλητή περιβάλλοντος.
run() {
  local v=$1 p=$2 g=$3
  echo "  $v  p = $p  $g ..."
  case $v in
    seq)  ./tsne_seq data/$g $M $THETA $REPS ;;
    omp)  OMP_NUM_THREADS=$p ./tsne_omp data/$g $M $THETA $REPS ;;
    cilk) CILK_NWORKERS=$p   ./tsne_cilk data/$g $M $THETA $REPS ;;
    pth)  PT_NUM_THREADS=$p  ./tsne_pth data/$g $M $THETA $REPS ;;
  esac > /dev/null
}

# Όλες οι εκδόσεις, όλα τα p, για τους γράφους που δίνονται.
all_versions() {
  for g in "$@"; do
    run seq 1 $g
    for v in omp cilk pth; do
      for p in $THREADS; do run $v $p $g; done
    done
  done
}

# Πίνακας: χρόνος κάθε φάσης ανά έκδοση και p, για τον γράφο $1
# (μόνο οι κανονικές μετρήσεις: m = 16, θ = 0.5, reps = 5).
summary() {
  echo
  echo "  ---- $1 (median of $REPS reps, seconds) ----"
  printf "  %-5s %3s %9s %9s %9s %9s %9s %9s\n" version p P attr build com walk total
  awk -F, -v g=$1 -v m=$M -v r=$REPS 'NR > 1 && $1 == g && $7 == m && $6 == 0.5 && $8 == r {
    printf "  %-5s %3s %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f\n", $4, $5, $9, $10, $11, $12, $13, $14 }' results/timings.csv
}

case $PART in
part1)
  mkdir -p results/logs results/old_2core
  # τα πρόχειρα νούμερα από το 2πύρηνο τα κρατάμε στην άκρη, δεν τα σβήνουμε
  for f in timings.csv crossover.csv crossover_par.csv; do
    [ -f results/$f ] && mv results/$f results/old_2core/$f
  done
  {
    # Τα στοιχεία του μηχανήματος, για την αναφορά.
    echo "################ Machine ################"
    lscpu | grep -E "Model name|^CPU\(s\)|Thread|Core|Socket"
    free -h | head -2
    gcc --version | head -1
    /opt/opencilk-3.0.0/bin/clang --version | head -1
    echo "flags: -O3 -Wall (+ -fopenmp / -fopencilk / -pthread)"
  } | tee results/machine.txt
  make
  {
    echo
    echo "################ 1. k49 and Amazon: all versions, p = $THREADS ################"
    all_versions k49_norm_10NN com-Amazon
    summary k49_norm_10NN
    summary com-Amazon

    echo
    echo "################ 2. Direct O(n^2) vs Barnes-Hut on k49 ################"
    ./exp_crossover data/k49_norm_10NN $M $THETA                       # σειριακά
    for p in $THREADS; do
      OMP_NUM_THREADS=$p ./exp_crossover_omp data/k49_norm_10NN $M $THETA   # παράλληλα
    done
  } 2>&1 | tee results/logs/part1.txt
  ;;

part2)
  mkdir -p results/logs
  {
    echo
    echo "################ 3. DBLP: all versions, p = $THREADS ################"
    all_versions coPapersDBLP
    summary coPapersDBLP
  } 2>&1 | tee results/logs/part2.txt
  ;;

part3)
  mkdir -p results/logs
  {
    echo
    echo "################ 4. Leaf capacity m (sequential, theta = 0.5, 3 reps) ################"
    for g in k49_norm_10NN com-Amazon coPapersDBLP; do
      for m in 1 2 4 8 16 32 64; do
        echo "  $g  m = $m ..."
        ./tsne_seq data/$g $m 0.5 3 > /dev/null
      done
    done
    printf "  %-15s %4s %10s %10s %10s %10s\n" graph m "total(s)" "build(s)" "walk(s)" "F_rep err"
    awk -F, 'NR > 1 && $4 == "seq" && $6 == 0.5 && $8 == 3 && !seen[$1","$7]++ {
      printf "  %-15s %4s %10.4f %10.4f %10.4f %10.2e\n", $1, $7, $14, $11, $13, $17 }' results/timings.csv

    echo
    echo "################ 5. Theta (sequential, m = $M, 3 reps) ################"
    # θ = 0 = ακριβές άθροισμα μέσα από το δέντρο, O(n²): μόνο στο k49, αλλιώς παίρνει ώρες
    for th in 0 0.1 0.25 0.5 0.75 1.0; do
      echo "  k49_norm_10NN  theta = $th ..."
      ./tsne_seq data/k49_norm_10NN $M $th 3 > /dev/null
    done
    for th in 0.1 0.25 0.5 0.75 1.0; do
      echo "  com-Amazon  theta = $th ..."
      ./tsne_seq data/com-Amazon $M $th 3 > /dev/null
    done
    printf "  %-15s %6s %10s %10s %12s\n" graph theta "walk(s)" "F_rep err" "cells/point"
    awk -F, -v m=$M 'NR > 1 && $4 == "seq" && $7 == m && $8 == 3 && !seen[$1","$6]++ {
      printf "  %-15s %6s %10.4f %10.2e %12.0f\n", $1, $6, $13, $17, $19 }' results/timings.csv

    # Οι παραπάνω εκτελέσεις ξαναέγραψαν τα results/seq/<graph>/*.bin με άλλα m, θ.
    # Τρέχουμε ξανά με τις κανονικές τιμές, για να μείνουν στο repo τα σωστά.
    echo
    echo "################ 6. Final sequential results (m = $M, theta = $THETA) ################"
    for g in k49_norm_10NN com-Amazon coPapersDBLP; do ./tsne_seq data/$g $M $THETA 1 > /dev/null; done
    echo "  done"
  } 2>&1 | tee results/logs/part3.txt
  ;;

*)
  echo "usage: bash scripts/measure.sh part1 | part2 | part3"
  exit 1
  ;;
esac
