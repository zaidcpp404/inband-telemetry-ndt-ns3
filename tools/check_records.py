#!/usr/bin/env python3
"""check_records.py BINARY ARCHIVE [N]: rerun a random sample of the ns-3 runs of release 2.4.0
(ARCHIVE = a checkout of load-staleness-inband-twin) with every new option off, on the scenario
files of this study, and compare every column of every row as text."""
import csv, os, random, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN, ARC, N = os.path.abspath(sys.argv[1]), sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 12
R = f"{ARC}/replication/PaperA_robustness"
SCN = {"NSFNET_A": "nsfnet_A", "Abilene": "abilene", "GEANT2": "geant2"}
FILES = [("NSFNET_A", f"{ARC}/ns3_kit/results/r1_full/runs_1500/runs.csv", 4), ("NSFNET_A", f"{ARC}/ns3_kit/results/r1_full/runs_256/runs.csv", 1)]
FILES += [(n, f"{R}/{n}/studyC_1500.csv", 3) for n in ("Abilene", "GEANT2")] + [(n, f"{R}/{n}/studyC_256.csv", 1) for n in ("Abilene", "GEANT2")]
FILES += [(n, f"{R}/{n}/studyD_1500.csv", 2) for n in SCN] + [("NSFNET_A", f"{R}/NSFNET_A/studyF_1500.csv", 5)]
T = tempfile.mkdtemp()

def go(a, cond, tau, out, *x):
    n, r = a
    subprocess.run([BIN, f"--scenario={HERE}/scenarios/{SCN[n]}.scn", f"--scale={r['scale']}", f"--tau={tau}", f"--condition={cond}",
                    f"--seed={r['seed']}", f"--prodPkt={r['prod_pkt']}", f"--out={out}", *x], check=True, stdout=subprocess.DEVNULL)

def one(k_a):
    k, a = k_a
    n, r = a
    x, out = [], f"{T}/{k}.csv"
    if r["condition"].endswith("_FZ"):
        go(a, "FREE", 2, "/dev/null", "--simTime=10.1", f"--splitOut={T}/{k}.sp")
        x.append(f"--splitIn={T}/{k}.sp")
    if "policy" in r:
        x += {"infofree": ["--infofree=1"], "anchored": ["--anchorT=0.5"], "published": []}[r["policy"]]
        x += [f"--queue={r['queue']}", f"--replace={r['replace']}"]
    go(a, r["condition"], r["tau"], out, *x)
    q = next(csv.DictReader(open(out)))
    bad = {c: (r[c], q[c]) for c in r if r[c] != q[c]}
    if bad:
        print("DIFFERENT", n, r["scale"], r["tau"], r["condition"], r["seed"], r["prod_pkt"], x, dict(list(bad.items())[:3]))
    return not bad

rng, jobs = random.Random(23), []
for n, f, m in FILES:
    rows = list(csv.DictReader(open(f)))
    jobs += [(n, r) for r in rng.sample(rows, min(N * m, len(rows)))]
with ThreadPoolExecutor(7) as ex:
    ok = list(ex.map(one, enumerate(jobs)))
print(f"{sum(ok)} of {len(ok)} recorded runs reproduced in every column")
