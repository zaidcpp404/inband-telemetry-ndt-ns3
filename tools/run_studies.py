#!/usr/bin/env python3
"""run_studies.py BINARY STUDY [--jobs 7] [--count] [--try]: the runs of docs/COMPARISONS.md.

STUDY is 1 to 7 or all. Every run is one row; finished runs are kept in results/cache, so an
interrupted study goes on where it stopped. results/study<N>.csv is written when a study is
complete. --count prints the number of runs and the expected time and starts nothing.
--try runs one job of every kind at s = 0.03 into a temporary folder.
"""
import argparse, collections, csv, hashlib, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NETS = ["nsfnet_A", "nsfnet_B", "abilene", "geant2"]
SCALES, TAUS = ["1", "0.3", "0.1", "0.03"], ["0.5", "1", "2", "5", "10"]
S30 = [str(10001 + k) for k in range(30)]   # used in no earlier run
S10 = S30[:10]
SEC = {"1500": dict(zip(SCALES, (3.4, 1.1, 0.5, 0.25))), "256": dict(zip(SCALES, (19, 5.9, 2.1, 0.7)))}
Job = collections.namedtuple("Job", "net scale tau cond seed pkt extra")


def grid(nets, conds, seeds, pkt="1500", scales=SCALES, taus=TAUS, extra=()):
    return [Job(n, s, t, c, d, pkt, tuple(extra)) for n in nets for s in scales for t in taus for c in conds for d in seeds]


def studies():
    A, B3 = ["nsfnet_A"], ["IN", "LOAD", "FREE"]
    S = {}
    S[1] = grid(NETS, ["IN", "LOAD", "FREE", "LATE", "PROBE", "IN_FZ", "FREE_FZ"], S30)
    S[2] = grid(NETS, B3 + ["IN_FZ", "FREE_FZ"], S10, "256")
    # FREE does not depend on the queue: no telemetry is in it
    S[3] = [j for q in (("--queue=prio",), ("--queue=prio_shared",), ("--queue=tel",), ("--queue=cbs",), ("--queue=fifo", "--replace=1"))
            for j in grid(A, ["IN", "LOAD"], S30, extra=q)]
    S[3] += [j for q in ("prio", "tel") for j in grid(NETS[1:], ["IN", "LOAD"], S10, extra=(f"--queue={q}",))]
    V = [f"--taus={h},{i},{c}" for h in (2, 5, 10) for i in (1, 2, 5) for c in (0.5, 1, 2)]
    S[4] = [j for v in V for q in ("fifo", "prio") for j in grid(A, ["IN"], S30, taus=["0"], extra=(v, f"--queue={q}"))]
    S[4] += [j for v in V for j in grid(NETS[1:], ["IN"], S10, taus=["0"], extra=(v, "--queue=fifo"))]
    S[5] = [j for x in ("--estimator=hold", "--estimator=mean", "--anchorT=0.5") for j in grid(NETS, ["IN"], S30, extra=(x,))]
    S[5] += [j for x in ("--infofree=1", "--oracle=1") for j in grid(NETS, ["IN"], S30, taus=["0"], extra=(x,))]
    X = [(A, (x,)) for x in ("--param=eta=0.05", "--param=eta=0.3", "--param=eta=0.7", "--param=buffer_tel_pkts=2",
                             "--param=buffer_tel_pkts=32", "--payloadDiv=8", "--phase=sync", "--linkobs=send", "--simTime=120")]
    X += [(["nsfnet_A_colocated"], ()), (["nsfnet_A_central"], ())]
    S[6] = [j for n, x in X for j in grid(n, B3, S10, extra=x)]
    S[7] = [j for x in (0.3, 0.6, 1.2) for j in grid(A, B3, S30, taus=["0"], extra=(f"--trigger=err:{x}",))]
    S[7] += [j for x in (1.3, 1.6, 2.0) for j in grid(A, B3, S10, scales=["1"], extra=(f"--load={x}",))]
    return S


class Runner:
    def __init__(self, binary, folder):
        self.bin, self.dir = os.path.abspath(binary), folder
        os.makedirs(folder, exist_ok=True)

    def call(self, j, cond, out, *x):
        a = [self.bin, "--model=2", f"--scenario={HERE}/scenarios/{j.net}.scn", f"--scale={j.scale}", f"--condition={cond}",
             f"--seed={j.seed}", f"--prodPkt={j.pkt}", f"--out2={out}", *x]
        subprocess.run(a, check=True, stdout=subprocess.DEVNULL)

    def file(self, j):
        return os.path.join(self.dir, hashlib.sha1(repr(tuple(j)).encode()).hexdigest() + ".csv")

    def split(self, j):
        """Frozen routing: the split that FREE at 2 samples/s has reached at the end of the warm-up."""
        f = os.path.join(self.dir, f"split_{j.net}_{j.scale}_{j.seed}_{j.pkt}.txt")
        if not os.path.exists(f):
            self.call(j, "FREE", os.devnull, "--tau=2", "--simTime=20.1", "--warmup=20", f"--splitOut={f}.tmp")
            os.replace(f + ".tmp", f)
        return f

    def one(self, j):
        f = self.file(j)
        if os.path.exists(f):
            return
        x = ["--simTime=60"] if not any(e.startswith("--simTime") for e in j.extra) else []
        x += ["--warmup=20", f"--tau={j.tau}", *j.extra]
        if j.cond.endswith("_FZ"):
            x.append(f"--splitIn={self.split(j)}")
        if os.path.exists(f + ".tmp"):
            os.remove(f + ".tmp")
        self.call(j, j.cond, f + ".tmp", *x)
        os.replace(f + ".tmp", f)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("binary"); p.add_argument("study"); p.add_argument("--jobs", type=int, default=7)
    p.add_argument("--count", action="store_true"); p.add_argument("--try", dest="trial", action="store_true")
    a = p.parse_args()
    S = studies()
    todo = list(S) if a.study == "all" else [int(a.study)]
    if a.count:
        N = H = 0
        for k in todo:
            c = sum(SEC[j.pkt][j.scale] * (2 if "--simTime=120" in j.extra else 1) for j in S[k]) / 3600
            assert len(set(S[k])) == len(S[k])
            N += len(S[k]); H += c
            print(f"study {k}: {len(S[k]):6,} runs, {c:5.1f} processor hours, {c / 6:4.1f} to {c / 4:4.1f} h")
        print(f"total:   {N:6,} runs, {H:5.1f} processor hours, {H / 6:4.1f} to {H / 4:4.1f} h")
        return
    r = Runner(a.binary, tempfile.mkdtemp() if a.trial else os.path.join(HERE, "results", "cache"))
    for k in todo:
        J = S[k]
        if a.trial:
            J = list({(j.net, j.cond, j.pkt, j.extra): j for j in J if j.scale == "0.03" or "--load" in str(j.extra)}.values())
        for f in sorted({(j.net, j.scale, j.seed, j.pkt): j for j in J if j.cond.endswith("_FZ")}.values()):
            r.split(f)
        done = 0
        with ThreadPoolExecutor(a.jobs) as ex:
            for _ in ex.map(r.one, J):
                done += 1
                if done % 500 == 0:
                    print(f"study {k}: {done} of {len(J)}", flush=True)
        rows = [next(csv.DictReader(open(r.file(j)))) for j in J]
        assert len({tuple(x) for x in map(lambda q: q.keys(), rows)}) == 1
        if a.trial:
            print(f"study {k}: {len(rows)} kinds of run work")
            continue
        with open(os.path.join(HERE, "results", f"study{k}.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        print(f"study {k}: complete, {len(rows)} runs", flush=True)


if __name__ == "__main__":
    main()
