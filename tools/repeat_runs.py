#!/usr/bin/env python3
"""repeat_runs.py BINARY [N]: repeat N (default 14) randomly chosen runs of the studies, spread evenly
over the seven, and compare every column with results/study<K>.csv as text. Exits 1 on a difference."""
import csv, random, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import run_studies as R

n = int(sys.argv[2]) if len(sys.argv) > 2 else 14
r, S, rng = R.Runner(sys.argv[1], tempfile.mkdtemp()), R.studies(), random.Random()
todo = []
for k in S:
    rows = list(csv.DictReader(open(f"{R.HERE}/results/study{k}.csv")))
    assert len(rows) == len(S[k]), f"study {k}: {len(rows)} rows, {len(S[k])} runs"
    todo += [(k, S[k][i], rows[i]) for i in rng.sample(range(len(rows)), -(-n // len(S)))]


def one(x):
    k, j, old = x
    r.one(j)
    new = next(csv.DictReader(open(r.file(j))))
    return k, j, [c for c in old if old[c] != new[c]]


with ThreadPoolExecutor(6) as ex:
    out = list(ex.map(one, todo))
bad = [x for x in out if x[2]]
print(f"{len(out) - len(bad)} of {len(out)} runs identical")
for k, j, c in bad:
    print("differs: study", k, tuple(j), c)
sys.exit(bool(bad))
