#!/usr/bin/env python3
"""Τα γραφήματα και οι πίνακες της αναφοράς, από τα csv των μετρήσεων.

Τρέξιμο από τον κεντρικό φάκελο του repo:   python3 scripts/plots.py

Διαβάζει:  results/timings.csv, results/crossover.csv, results/crossover_par.csv
Γράφει:    figures/*.png               (τα γραφήματα)
           results/summary_tables.txt  (οι πίνακες με τα νούμερα των γραφημάτων)
"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")                      # χωρίς παράθυρο: γράφει μόνο αρχεία
import matplotlib.pyplot as plt
import matplotlib.ticker

RES, OUT = "results", "figures"
M, THETA, REPS = 16, 0.5, 5                # οι παράμετροι των κανονικών μετρήσεων

# Χρώματα (σταθερή σειρά, ελεγμένη για αχρωματοψία) και σχήματα σημείων, ώστε
# οι σειρές να ξεχωρίζουν και χωρίς χρώμα (π.χ. σε ασπρόμαυρη εκτύπωση).
COL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
MARK = ["o", "s", "^", "D", "v"]
GRAY, INK, INK2 = "#9c9c9c", "#191919", "#666666"

GRAPHS = [("k49_norm_10NN", "k49"), ("com-Amazon", "Amazon"), ("coPapersDBLP", "DBLP")]
MODELS = [("omp", "OpenMP"), ("cilk", "OpenCilk"), ("pth", "Pthreads")]
PHASES = [("t_P", "P"), ("t_attr", "attraction"), ("t_build", "tree build"),
          ("t_com", "centers of mass"), ("t_walk", "B-H walk")]
THREADS = [1, 2, 4]

# Η πρόβλεψη για το DBLP, όπως γράφτηκε στο results/prediction.txt ΠΡΙΝ τη μέτρηση.
PREDICTION = {1: [1.41, 0.138, 0.034, 0.0021, 3.70],
              2: [0.71, 0.076, 0.029, 0.0016, 1.77],
              4: [0.50, 0.068, 0.029, 0.0013, 1.36]}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "axes.edgecolor": GRAY, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
    "lines.linewidth": 2, "lines.markersize": 6, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight",
})


# ---------------------------------------------------------------- διάβασμα
def read_csv(name):
    path = os.path.join(RES, name)
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


timings = read_csv("timings.csv")


def num(r, k):
    return float(r[k])


def main_runs():
    """Οι κανονικές μετρήσεις (m = 16, θ = 0.5, 5 επαναλήψεις).
    Αν μια μέτρηση έγινε δύο φορές, κρατάμε την τελευταία."""
    d = {}
    for r in timings:
        if int(r["m"]) == M and num(r, "theta") == THETA and int(r["reps"]) == REPS:
            d[(r["graph"], r["version"], int(r["threads"]))] = r
    return d


RUN = main_runs()


def t(g, v, p, k):
    """Χρόνος της φάσης k, γράφος g, έκδοση v, p νήματα (None αν λείπει)."""
    r = RUN.get((g, v, p))
    return num(r, k) if r else None


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print("  wrote", os.path.join(OUT, name))


def title(fig, text):
    """Τίτλος όλου του γραφήματος, πάνω από τους τίτλους των επιμέρους."""
    fig.suptitle(text, x=0.01, y=1.04, ha="left")


def legend_below(fig, ax, ncol, dy=-0.14):
    """Υπόμνημα κάτω από όλο το γράφημα, για να μην καλύπτει δεδομένα."""
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, dy))


def label_end(ax, x, y, text, color=INK2, dy=0):
    """Ετικέτα στο τέλος μιας γραμμής (για να μη χρειάζεται μόνο το χρώμα)."""
    ax.annotate(text, (x, y), xytext=(5, dy), textcoords="offset points",
                va="center", fontsize=7.5, color=color)


# ---------------------------------------------------------------- 1. χρόνος ανά φάση ως προς p
def fig_time_vs_p():
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    for ax, (g, gl) in zip(axs, GRAPHS):
        for i, (k, kl) in enumerate(PHASES):
            ys = [t(g, "omp", p, k) for p in THREADS]
            if None in ys:
                continue
            ax.plot(THREADS, ys, color=COL[i], marker=MARK[i], label=kl)
        ax.set_title(f"{gl}  (n = {int(RUN[(g, 'seq', 1)]['n']):,})")
        ax.set_xscale("log", base=2)
        ax.set_xticks(THREADS, [str(p) for p in THREADS])
        ax.set_xlim(0.85, 4.7)
        ax.set_yscale("log")
        ax.set_xlabel("threads p")
    axs[0].set_ylabel("time (s), log scale")
    legend_below(fig, axs[0], 5)
    title(fig, "Time per phase vs threads (OpenMP, median of 5 runs)")
    save(fig, "time_vs_p.png")


# ---------------------------------------------------------------- 2. επιτάχυνση του συνόλου ως προς p
def fig_speedup_vs_p():
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.0), sharey=True)
    for ax, (g, gl) in zip(axs, GRAPHS):
        ax.plot(THREADS, THREADS, color=GRAY, linestyle="--", linewidth=1)
        label_end(ax, 4, 4, "ideal", GRAY)
        ax.axvspan(2, 4.4, color="#f3f3f3", zorder=0, linewidth=0)
        ax.text(2.9, 0.65, "hyperthreads", ha="center", fontsize=7.5, color=INK2)
        ts = t(g, "seq", 1, "t_total")
        for i, (v, vl) in enumerate(MODELS):
            ys = [ts / t(g, v, p, "t_total") for p in THREADS]
            ax.plot(THREADS, ys, color=COL[i], marker=MARK[i], label=vl)
        ax.set_title(gl)
        ax.set_xscale("log", base=2)
        ax.set_xticks(THREADS, [str(p) for p in THREADS])
        ax.set_xlim(0.85, 5.5)
        ax.set_ylim(0.5, 4.3)
        ax.set_xlabel("threads p")
    axs[0].set_ylabel("speedup of the total\n(sequential time / parallel time)")
    axs[0].legend(loc="upper left")
    title(fig, "Total speedup vs threads (2 physical cores, 4 hardware threads)")
    save(fig, "speedup_vs_p.png")


# ---------------------------------------------------------------- 3. επιτάχυνση ανά φάση, p = 4
def fig_speedup_by_phase(p=4):
    # χωρίς τα κέντρα μάζας: < 0.1% του χρόνου, κοντά στην ακρίβεια του χρονομέτρου
    ph = [x for x in PHASES if x[0] != "t_com"]
    names = [kl for _, kl in ph] + ["total"]
    keys = [k for k, _ in ph] + ["t_total"]
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    w = 0.26
    for ax, (g, gl) in zip(axs, GRAPHS):
        for i, (v, vl) in enumerate(MODELS):
            sp = [t(g, "seq", 1, k) / t(g, v, p, k) for k in keys]
            xs = [j + (i - 1) * (w + 0.02) for j in range(len(keys))]
            ax.bar(xs, sp, width=w, color=COL[i], label=vl, zorder=2)
        ax.axhline(1, color=GRAY, linewidth=1)
        ax.axhline(2, color=GRAY, linewidth=1, linestyle="--")
        ax.set_xticks(range(len(keys)), names, rotation=30, ha="right")
        ax.set_title(gl)
        ax.grid(axis="x", visible=False)
    axs[0].set_ylabel(f"speedup with p = {p}")
    legend_below(fig, axs[0], 3, -0.2)
    title(fig, f"Speedup of each phase with p = {p} threads (dashed line: 2 = physical cores)")
    save(fig, "speedup_by_phase.png")


# ---------------------------------------------------------------- 4. χρόνος ως προς το μέγεθος του γράφου
def fig_time_vs_size():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.3))
    groups = [(axs[0], "nnz", "number of edges (nnz)", PHASES[:2], 0),
              (axs[1], "n", "number of nodes n", PHASES[2:], 2)]
    for ax, col, xl, phases, c0 in groups:
        xs = [int(RUN[(g, "seq", 1)][col]) for g, _ in GRAPHS]
        order = sorted(range(3), key=lambda j: xs[j])
        for i, (k, kl) in enumerate(phases):
            ys = [t(g, "seq", 1, k) for g, _ in GRAPHS]
            ax.plot([xs[j] for j in order], [ys[j] for j in order],
                    color=COL[c0 + i], marker=MARK[c0 + i], label=kl)
        for j, (g, gl) in enumerate(GRAPHS):
            ax.annotate(gl, (xs[j], t(g, "seq", 1, phases[0][0])), xytext=(0, 7),
                        textcoords="offset points", ha="center", fontsize=7.5, color=INK2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel(xl + ", log scale")
        ax.legend(loc="lower right")
    axs[0].set_ylabel("sequential time (s), log scale")
    axs[0].set_title("Phases that follow the edges")
    axs[1].set_title("Phases that follow the points")
    title(fig, "Sequential time per phase across the three graphs")
    save(fig, "time_vs_size.png")


# ---------------------------------------------------------------- 5. άμεση άπωση έναντι Barnes–Hut
def crossover_n(ns, ratio):
    """Το n όπου το direct / B-H περνάει το 1 (γραμμική παρεμβολή σε log-log)."""
    for a in range(len(ns) - 1):
        if ratio[a] < 1 <= ratio[a + 1]:
            la, lb = math.log(ns[a]), math.log(ns[a + 1])
            ra, rb = math.log(ratio[a]), math.log(ratio[a + 1])
            return math.exp(la + (0 - ra) * (lb - la) / (rb - ra))
    return None


def fig_direct_vs_bh():
    ser = [r for r in read_csv("crossover.csv") if r["graph"] == "k49_norm_10NN"]
    par = [r for r in read_csv("crossover_par.csv") if r["graph"] == "k49_norm_10NN"]
    series = [("sequential", ser)] + [
        (f"OpenMP p = {p}", [r for r in par if int(r["threads"]) == p]) for p in THREADS]
    series = [(name, rows) for name, rows in series if rows]
    if not series:
        return []
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.3))
    out = []
    for name, rows in series:
        if name not in ("sequential", "OpenMP p = 4"):
            continue                                     # στο γράφημα: μόνο τα δύο άκρα
        ns = [int(r["n"]) for r in rows]
        dash = "-" if name == "sequential" else "--"
        axs[0].plot(ns, [float(r["t_exact"]) for r in rows], color=COL[0], marker=MARK[0],
                    linestyle=dash, label=f"direct, {name}")
        axs[0].plot(ns, [float(r["t_bh"]) for r in rows], color=COL[1], marker=MARK[1],
                    linestyle=dash, label=f"Barnes-Hut, {name}")
    for i, (name, rows) in enumerate(series):
        ns = [int(r["n"]) for r in rows]
        ratio = [float(r["t_exact"]) / float(r["t_bh"]) for r in rows]
        if name in ("sequential", "OpenMP p = 4"):
            ci = 0 if name == "sequential" else 2
            axs[1].plot(ns, ratio, color=COL[ci], marker=MARK[ci], label=name)
            label_end(axs[1], ns[-1], ratio[-1], f"{ratio[-1]:.0f}x")
        out.append((name, crossover_n(ns, ratio), ratio[-1], ns[-1]))
    axs[0].set_xscale("log"); axs[0].set_yscale("log")
    axs[0].set_xlabel("first n points of k49, log scale")
    axs[0].set_ylabel("repulsion time (s), log scale")
    axs[0].set_title("Time")
    axs[0].legend(loc="upper left")
    axs[1].axhline(1, color=GRAY, linewidth=1)
    axs[1].text(130, 1.08, "above 1: Barnes-Hut is faster", fontsize=7.5, color=INK2)
    axs[1].set_xscale("log"); axs[1].set_yscale("log")
    axs[1].set_xlabel("first n points of k49, log scale")
    axs[1].set_ylabel("direct time / Barnes-Hut time")
    axs[1].set_title("How many times faster Barnes-Hut is")
    axs[1].legend(loc="upper left")
    title(fig, "Direct O(n²) repulsion vs Barnes-Hut (tree + centers + walk), k49")
    save(fig, "direct_vs_bh.png")
    return out


# ---------------------------------------------------------------- 6. θ: ακρίβεια έναντι χρόνου
def fig_theta():
    rows = [r for r in timings if r["version"] == "seq" and int(r["m"]) == M and int(r["reps"]) == 3]
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.2))
    for i, (g, gl) in enumerate(GRAPHS):
        d = {}
        for r in rows:
            if r["graph"] == g:
                d[num(r, "theta")] = r                 # η τελευταία για κάθε θ
        if len(d) < 3:
            continue
        th = sorted(d)
        axs[0].plot(th, [num(d[x], "err_rep") for x in th], color=COL[i], marker=MARK[i], label=gl)
        axs[1].plot(th, [num(d[x], "t_walk") for x in th], color=COL[i], marker=MARK[i], label=gl)
        axs[2].plot(th, [num(d[x], "cells_per_point") for x in th], color=COL[i], marker=MARK[i], label=gl)
    axs[0].axhline(1e-2, color=GRAY, linestyle="--", linewidth=1)
    axs[0].text(0.02, 1.15e-2, "allowed error ~1e-2", fontsize=7.5, color=INK2)
    axs[0].axhline(1.18e-4, color=GRAY, linestyle=":", linewidth=1)
    axs[0].text(0.58, 1.4e-4, "θ = 0 (exact) vs reference", fontsize=7.5, color=INK2)
    titles = ["F_rep relative error vs reference", "B-H walk time (s)", "cells visited per point"]
    for ax, tl in zip(axs, titles):
        ax.set_yscale("log")
        ax.set_xlabel("θ")
        ax.set_title(tl)
        ax.axvline(THETA, color=GRAY, linewidth=1)
    axs[1].legend(loc="upper right")
    title(fig, "Accuracy vs time: the opening angle θ (sequential, m = 16)")
    save(fig, "theta.png")


# ---------------------------------------------------------------- 7. χωρητικότητα φύλλου m
def fig_leaf_m():
    rows = [r for r in timings if r["version"] == "seq" and num(r, "theta") == THETA and int(r["reps"]) == 3]
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    for i, (g, gl) in enumerate(GRAPHS):
        d = {}
        for r in rows:
            if r["graph"] == g:
                d[int(r["m"])] = num(r, "t_total")
        if M not in d or len(d) < 3:
            continue
        ms = sorted(d)
        ys = [d[m] / d[M] for m in ms]
        ax.plot(ms, ys, color=COL[i], marker=MARK[i], label=gl)
        label_end(ax, ms[-1], ys[-1], gl)
    ax.axhline(1, color=GRAY, linewidth=1)
    ax.set_xscale("log", base=2)
    ms = [1, 2, 4, 8, 16, 32, 64]
    ax.set_xticks(ms, [str(m) for m in ms])
    ax.set_xlim(0.8, 110)
    ax.set_xlabel("leaf capacity m")
    ax.set_ylabel("total time / total time at m = 16")
    ax.set_title("Leaf capacity m (sequential, θ = 0.5)", loc="left")
    ax.legend(loc="upper center")
    save(fig, "leaf_m.png")


# ---------------------------------------------------------------- 8. πρόβλεψη έναντι μέτρησης (DBLP)
def fig_prediction():
    g = "coPapersDBLP"
    if (g, "omp", 4) not in RUN:
        return
    keys = [k for k, _ in PHASES]
    names = [kl for _, kl in PHASES]
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True)
    w = 0.38
    for ax, p in zip(axs, [1, 4]):
        meas = [t(g, "seq" if p == 1 else "omp", p, k) for k in keys]
        xs = range(len(keys))
        ax.bar([x - w / 2 - 0.01 for x in xs], PREDICTION[p], width=w, color="white",
               edgecolor=COL[0], hatch="////", linewidth=1.2, label="predicted", zorder=2)
        ax.bar([x + w / 2 + 0.01 for x in xs], meas, width=w, color=COL[0], label="measured", zorder=2)
        ax.set_xticks(list(xs), names, rotation=30, ha="right")
        ax.set_yscale("log")
        ax.grid(axis="x", visible=False)
        tp, tm = sum(PREDICTION[p]), sum(meas)
        ax.set_title(f"p = {p}{' (sequential)' if p == 1 else ' (OpenMP)'}:  total predicted {tp:.2f} s, measured {tm:.2f} s",
                     fontsize=8.5)
    axs[0].set_ylabel("time (s), log scale")
    legend_below(fig, axs[0], 2, -0.2)
    title(fig, "coPapersDBLP: prediction from k49 and Amazon vs measurement")
    save(fig, "prediction_dblp.png")


# ---------------------------------------------------------------- πίνακες σε κείμενο
def tables(cross):
    L = []
    L.append("Machine: see results/machine.txt\n")
    L.append(f"Main runs: m = {M}, theta = {THETA}, median of {REPS} repetitions, times in seconds.\n")
    for g, gl in GRAPHS:
        r0 = RUN.get((g, "seq", 1))
        if not r0:
            continue
        L.append(f"== {g}   n = {int(r0['n']):,}   edges = {int(r0['nnz']):,}")
        L.append(f"  {'version':9s} {'p':>2s} " + " ".join(f"{h:>10s}" for h in ["P", "attraction", "build", "centers", "walk"])
                 + f" {'total':>10s} {'speedup':>8s}")
        ts = num(r0, "t_total")
        for v, vl in [("seq", "seq")] + MODELS:
            for p in ([1] if v == "seq" else THREADS):
                r = RUN.get((g, v, p))
                if not r:
                    continue
                L.append(f"  {vl:9s} {p:2d} " + " ".join(f"{num(r, k):10.4f}" for k, _ in PHASES)
                         + f" {num(r, 't_total'):10.4f} {ts / num(r, 't_total'):8.2f}")
        L.append("")
    L.append("== Speedup of each phase (sequential time / parallel time)")
    for g, gl in GRAPHS:
        for v, vl in MODELS:
            for p in [2, 4]:
                if (g, v, p) not in RUN:
                    continue
                sp = [t(g, "seq", 1, k) / t(g, v, p, k) for k, _ in PHASES + [("t_total", "")]]
                L.append(f"  {gl:7s} {vl:9s} p={p}  " + "  ".join(f"{h} {s:4.2f}" for h, s in
                                                             zip(["P", "attr", "build", "com", "walk", "total"], sp)))
    L.append("")
    L.append("== Sequential cost per unit (what the prediction used)")
    for g, gl in GRAPHS:
        r = RUN.get((g, "seq", 1))
        if not r:
            continue
        n, e = int(r["n"]), int(r["nnz"])
        cpp = num(r, "cells_per_point")
        L.append(f"  {gl:7s}  P {num(r, 't_P') / e * 1e9:6.1f} ns/edge   attraction {num(r, 't_attr') / e * 1e9:5.2f} ns/edge"
                 f"   build {num(r, 't_build') / n * 1e9:5.1f} ns/point   walk {num(r, 't_walk') / n / cpp * 1e9:5.1f} ns/cell"
                 f"   cells/point {cpp:.0f}")
    L.append("")
    if cross:
        L.append("== Direct O(n^2) vs Barnes-Hut on k49")
        for name, nx, last, nlast in cross:
            nx_s = f"{nx:,.0f}" if nx else "-"
            L.append(f"  {name:15s} direct is faster below n ~ {nx_s:>6s};   at n = {nlast:,}: Barnes-Hut {last:.1f}x faster")
    path = os.path.join(RES, "summary_tables.txt")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")
    print("  wrote", path)


if __name__ == "__main__":
    if not RUN:
        raise SystemExit("no main runs found in results/timings.csv (m = 16, theta = 0.5, reps = 5)")
    fig_time_vs_p()
    fig_speedup_vs_p()
    fig_speedup_by_phase()
    fig_time_vs_size()
    cross = fig_direct_vs_bh()
    fig_theta()
    fig_leaf_m()
    fig_prediction()
    tables(cross)
