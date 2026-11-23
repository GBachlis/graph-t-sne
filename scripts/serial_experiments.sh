#!/usr/bin/env bash
# Πειράματα της σειριακής έκδοσης.
# Τρέξιμο από τον κεντρικό φάκελο του repo:   bash scripts/serial_experiments.sh
# Όλα τα αποτελέσματα πάνε στα results/timings.csv και results/crossover.csv.
set -e                       # αν κάτι αποτύχει, σταμάτα
make

echo
echo "################ 1. Leaf capacity m (theta = 0.5, 3 reps) ################"
for g in k49_norm_10NN com-Amazon coPapersDBLP; do
  for m in 1 2 4 8 16 32 64; do
    echo "  running $g, m = $m ..."
    ./tsne_seq data/$g $m 0.5 3 > /dev/null
  done
done

echo
echo "################ 2. Theta (m = 8, 3 reps) ################"
for g in k49_norm_10NN com-Amazon; do
  for th in 0.1 0.25 0.75 1.0; do
    echo "  running $g, theta = $th ..."
    ./tsne_seq data/$g 8 $th 3 > /dev/null
  done
done

echo
echo "################ 3. Direct sum vs Barnes-Hut ################"
./exp_crossover data/k49_norm_10NN 8 0.5

echo
echo "################ 4. Final results with the default values (m = 8, theta = 0.5) ################"
# Κάθε εκτέλεση του tsne_seq ξαναγράφει το results/<graph>/, οπότε στο τέλος
# τρέχουμε ξανά με τις κανονικές τιμές, για να μείνουν αυτά τα αποτελέσματα.
for g in k49_norm_10NN com-Amazon coPapersDBLP; do
  ./tsne_seq data/$g 8 0.5 3
done

echo
echo "################ Summary 1: total time vs m (theta = 0.5, 3 reps) ################"
printf "  %-15s %4s %10s %10s %10s %10s\n" graph m "total(s)" "build(s)" "walk(s)" "F_rep err"
awk -F, 'NR > 1 && $4 == "seq" && $6 == 0.5 && $8 == 3 && !seen[$1","$7]++ {
  printf "  %-15s %4s %10.4f %10.4f %10.4f %10.2e\n", $1, $7, $14, $11, $13, $17 }' results/timings.csv

echo
echo "################ Summary 2: theta (m = 8, 3 reps) ################"
printf "  %-15s %6s %10s %10s %12s\n" graph theta "walk(s)" "F_rep err" "cells/point"
awk -F, 'NR > 1 && $4 == "seq" && $7 == 8 && $8 == 3 && !seen[$1","$6]++ {
  printf "  %-15s %6s %10.4f %10.2e %12.0f\n", $1, $6, $13, $17, $19 }' results/timings.csv
