#!/usr/bin/env python3
"""Συγκρίνει τα αποτελέσματα δύο εκδόσεων (π.χ. seq και omp) για κάθε γράφο.
Χρήση (από τον κεντρικό φάκελο):  python3 scripts/compare_results.py seq omp
Διαβάζει τα results/<version>/<graph>/*.bin και info.txt. Μόνο βασική Python."""
import os, sys
from array import array

def load(path):
    a = array('d')
    with open(path, 'rb') as f:
        a.frombytes(f.read())
    return a

def rel_diff(x, y):
    """max|x - y| / max|y|"""
    num = max(abs(a - b) for a, b in zip(x, y))
    den = max(abs(b) for b in y) or 1.0
    return num / den

def read_Z(path):
    for line in open(path):
        if line.startswith('Z '):
            return float(line.split()[1])

a, b = (sys.argv[1], sys.argv[2]) if len(sys.argv) == 3 else ('seq', 'omp')
print(f"\n=== compare results: {a} vs {b} ===")
print(f"  {'graph':<15} {'beta':>10} {'F_attr':>10} {'F_rep':>10} {'grad':>10} {'Z':>10}")
for g in sorted(os.listdir(os.path.join('results', a))):
    da, db = os.path.join('results', a, g), os.path.join('results', b, g)
    if not os.path.isdir(db):
        print(f"  {g:<15} (no results for {b})")
        continue
    row = [rel_diff(load(f"{db}/{x}.bin"), load(f"{da}/{x}.bin")) for x in ('beta', 'Fattr', 'Frep', 'grad')]
    za, zb = read_Z(f"{da}/info.txt"), read_Z(f"{db}/info.txt")
    row.append(abs(za - zb) / abs(za))
    print(f"  {g:<15} " + " ".join(f"{v:10.1e}" for v in row))
print("  (relative differences; ~1e-15 means identical up to round-off)")
