#!/usr/bin/env python3
"""estimator_window.py [BINARY] [--jobs 7]: why lost samples can look better than late ones (exploratory).

In six cells of study 1, all at s = 0.03 and at five or ten samples per second, the twin does better in IN,
where samples are lost, than in LATE, where the same samples arrive late. Both conditions have the same
queues. The twin fits its mean and rate to the last 60 pairs of samples, a shorter time in LATE than in IN.
These 1,200 runs repeat the six cells with 60, 300 and 600 pairs, and FREE with 300. They were made after the results were known, following a review of the paper.

Without BINARY the script prints the comparison from results/exploratory_estimator_window.csv.
With BINARY it repeats the runs, one to two minutes, and checks every column against that file."""
import argparse, csv, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import analyze as A

FILE = os.path.join(A.HERE, "results", "exploratory_estimator_window.csv")
SEEDS = range(10001, 10031)
CELLS = [(n, 10) for n in A.NETS] + [("nsfnet_B", 5), ("abilene", 5)]
JOBS = [(n, t, c, w, s) for n, t in CELLS for c in ("IN", "LATE") for w in (60, 300, 600) for s in SEEDS]
JOBS += [(n, 10, "FREE", 300, s) for n in A.NETS for s in SEEDS]


def runs(binary, jobs):
    with tempfile.TemporaryDirectory() as t:
        def one(j):
            n, tau, c, w, s = j; f = f"{t}/{n}_{tau}_{c}_{w}_{s}.csv"
            subprocess.run([os.path.abspath(binary), "--model=2", f"--scenario={A.HERE}/scenarios/{n}.scn", "--scale=0.03", f"--condition={c}", f"--seed={s}",
                            "--prodPkt=1500", f"--out2={f}", "--simTime=60", "--warmup=20", f"--tau={tau}", f"--param=mom_window={w}"], check=True, stdout=subprocess.DEVNULL)
            return next(csv.DictReader(open(f)))
        with ThreadPoolExecutor(jobs) as ex:
            return list(ex.map(one, JOBS))


def report():
    d = pd.read_csv(FILE); d["pairs"] = d.params.str.split("=").str[1].astype(int)
    r = pd.read_csv(os.path.join(A.HERE, "results", "study1.csv")); r = r[r.scale == .03]; d["tau"] = d.tau.astype(float)
    m = d[d.pairs == 60].merge(r, on=["scenario", "tau", "cond", "seed"], suffixes=("", "_1"))
    print(f"{len(d)} runs; with 60 pairs {int(((m.F == m.F_1) & (m.J == m.J_1)).sum())} of {len(m)} equal study 1 in F and J")
    P = d.pivot_table(index=["scenario", "tau", "seed"], columns=["cond", "pairs"], values="F")
    for w in (60, 300, 600):
        for n, tau in CELLS:
            q = P.loc[(n, float(tau))]; x = q["LATE", w] - q["IN", w]; lo, hi = A.boot(x)
            print(f"{w:3d} pairs {n:9s} {tau:2d}/s F in LATE minus F in IN {x.mean():+.4f} [{lo:+.4f}, {hi:+.4f}], LATE better in {(x > 0).sum()} of {len(x)} seeds, p = {A.wil(x):.2g}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("binary", nargs="?"); p.add_argument("--jobs", type=int, default=7); a = p.parse_args()
    if a.binary:
        R = runs(a.binary, a.jobs)
        if os.path.exists(FILE):
            old = list(csv.DictReader(open(FILE))); print(f"{sum(x == y for x, y in zip(R, old))} of {len(old)} runs identical in every column")
        else:
            with open(FILE, "w", newline="") as f:
                w = csv.DictWriter(f, R[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(R)
    report()
