#!/usr/bin/env python3
"""test_model.py BINARY: checks of every option of ndt.cc on short runs. Exits 1 if one fails."""
import csv, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN, T = os.path.abspath(sys.argv[1]), tempfile.mkdtemp()
RUNS, POOL, FAIL = {}, ThreadPoolExecutor(7), []

def run(key):
    net, s, tau, cond, seed, x = key
    f = f"{T}/{abs(hash(key))}.csv"
    m1 = "--model=1" in x
    a = [BIN, f"--scenario={HERE}/scenarios/{net}.scn", f"--scale={s}", f"--tau={tau}", f"--condition={cond}", f"--seed={seed}", *x]
    a += [f"--out={f}"] if m1 else ["--model=2", f"--out2={f}"]
    out = subprocess.run(a, check=True, capture_output=True, text=True).stdout
    r = next(csv.DictReader(open(f)))
    r["stdout"] = out
    return r

def R(*x, net="nsfnet_A", s=0.1, tau=2, cond="IN", seed=7):
    k = (net, s, tau, cond, seed, x)
    if k not in RUNS:
        RUNS[k] = POOL.submit(run, k)
    return RUNS[k]

CONFIG = {"taus", "tau", "cond", "queue", "params", "estimator", "stdout", "policy", "trigger", "payload_div", "load", "phase", "linkobs"}
def same(a, b, cols=None):
    a, b = a.result(), b.result()
    return all(a[c] == b[c] for c in (cols or [c for c in a if c not in CONFIG]))
f = lambda r, c: float(r.result()[c])
TESTS = []
def test(name, fn): TESTS.append((name, fn))

# --- the new model against the old one
for c in ("IN", "FREE"):
    a = R("--phase=sync", "--linkobs=send", cond=c); b = R("--model=1", cond=c)
    test(f"model 2 with the old sampling and link rule equals model 1 ({c})",
         lambda a=a, b=b: abs(f(a, "J_v1") - f(b, "J")) < 1e-9 and abs(f(a, "F_100ms") - f(b, "F")) < 1e-9)
# --- conditions
base = {c: R(cond=c) for c in ("IN", "LOAD", "FREE", "LATE", "PROBE")}
test("LOAD and FREE have identical monitoring", lambda: same(base["LOAD"], base["FREE"], ["F", "skill", "age", "F_H", "agevio_H"]))
test("PROBE puts no load on the access links", lambda: abs(f(base["PROBE"], "J_acc") - f(base["FREE"], "J_acc")) < 1e-3)
test("telemetry delay: PROBE < IN", lambda: f(base["PROBE"], "tel_delay") < f(base["IN"], "tel_delay"))
test("age: FREE < LATE < IN", lambda: f(base["FREE"], "age") < f(base["LATE"], "age") < f(base["IN"], "age"))
big = "--param=buffer_tel_pkts=4000"
a, b = R(big), R(big, cond="LATE")
test("without drops, LATE equals IN", lambda a=a, b=b: f(a, "tel_drop") == 0 and same(a, b))
sp = f"{T}/split"
subprocess.run([BIN, "--model=2", f"--scenario={HERE}/scenarios/nsfnet_A.scn", "--scale=0.1", "--tau=2", "--condition=FREE", "--simTime=10.1",
                f"--out2={T}/x.csv", f"--splitOut={sp}"], check=True)
a, b, c = R(f"--splitIn={sp}", cond="IN_FZ"), R(f"--splitIn={sp}", cond="FREE_FZ"), R(f"--splitIn={sp}", "--estimator=hold", cond="IN_FZ")
test("frozen routing ignores the twin's estimates", lambda a=a, c=c: same(a, c))
test("frozen routing: telemetry still costs", lambda a=a, b=b: f(a, "J") > f(b, "J"))
# --- sampling
a = R("--taus=2,2,2"); test("equal tier rates equal one rate (random phase)", lambda a=a: same(a, base["IN"], [c for c in base["IN"].result() if c not in CONFIG]))
b, c = R("--taus=2,2,2", "--phase=sync"), R("--phase=sync"); test("equal tier rates equal one rate (synchronous)", lambda b=b, c=c: same(b, c))
d = R("--taus=5,2,1", s=1); test("tier rates send the right bytes", lambda: abs(f(d, "tel_Bps") / (5*4096*30 + 2*3072*40 + 2048*30) - 1) < 0.01)
e = [R(f"--trigger=err:{x}", tau=0) for x in (0.3, 0.6, 1.2)]
test("a higher error threshold samples less", lambda: f(e[0], "tel_rate") > f(e[1], "tel_rate") > f(e[2], "tel_rate") > 0)
g = R("--trigger=aoi:1.0", tau=0, cond="FREE"); test("age trigger holds the age near its limit", lambda: 0.4 < f(g, "age") < 0.7 and f(g, "agevio_C") == 0)
h = R("--payloadDiv=8"); test("smaller samples send an eighth of the bytes", lambda: abs(f(h, "tel_Bps") * 8 / f(base["IN"], "tel_Bps") - 1) < 1e-6)
# --- link measurement
i = [R("--selftest=1", s=s, net=n) for s in (1, 0.03) for n in ("nsfnet_A", "geant2")]
test("measured hop delays lie within the FIFO bounds", lambda: all(int(x.result()["stdout"].split()[3].strip(",")) > 10000 and x.result()["stdout"].split()[-1] == "0" for x in i))
# --- queues
q = {n: R(f"--queue={n}", s=0.03) for n in ("droptail", "fifo", "prio", "tel", "cbs", "tel_shared", "cbs_shared", "prio_shared")}
test("ClassQueue as FIFO equals drop-tail", lambda: same(q["droptail"], q["fifo"]))
test("telemetry delay: telemetry first < shaper < production first", lambda: f(q["tel"], "tel_delay") < f(q["cbs"], "tel_delay") < f(q["prio"], "tel_delay"))
test("routing cost: production first < shaper < telemetry first", lambda: f(q["prio"], "J") < f(q["cbs"], "J") < f(q["tel"], "J"))
j = R("--queue=cbs", "--cbsShare=1", s=0.03); test("a shaper with the whole link equals telemetry first", lambda: same(j, q["tel"], ["tel_delay", "age", "F", "tel_drop"]) or abs(f(j, "tel_delay") / f(q["tel"], "tel_delay") - 1) < 0.02)
k = R("--queue=cbs", "--cbsShare=0", s=0.03); test("a shaper with no share is close to production first", lambda: abs(f(k, "D") / f(q["prio"], "D") - 1) < 0.05 and abs(f(k, "tel_delay") / f(q["prio"], "tel_delay") - 1) < 0.1)
# --- estimators, oracle, placement, traffic
o, n0 = R("--oracle=1", s=1), R("--infofree=1", s=1); l = R(s=1)
test("oracle < telemetry < no telemetry (main network, s = 1)", lambda: f(o, "J") < f(l, "J") < f(n0, "J"))
m = [R(f"--estimator={x}", s=0.03) for x in ("prior", "hold", "mean")]
test("the estimators differ", lambda: len({x.result()["J"] for x in m}) == 3)
u, v = R(net="nsfnet_A_colocated"), R(net="nsfnet_A_central")
test("telemetry delay: colocated < adjacent < central twin", lambda: f(u, "tel_delay") < f(base["IN"], "tel_delay") < f(v, "tel_delay"))
w = R("--load=2", s=1); test("more traffic at fixed capacity costs more", lambda: f(w, "J") > f(l, "J"))
z = R(); test("a run repeats exactly", lambda: subprocess.run([BIN, "--model=2", f"--scenario={HERE}/scenarios/nsfnet_A.scn", "--scale=0.1", "--tau=2", "--condition=IN", "--seed=7", f"--out2={T}/rep.csv"]).returncode == 0 and next(csv.DictReader(open(f"{T}/rep.csv")))["J"] == z.result()["J"])
for name, fn in TESTS:
    try: ok = bool(fn())
    except Exception as ex: ok, name = False, f"{name}: {ex!r}"
    print("PASS" if ok else "FAIL", name); FAIL += [] if ok else [name]
print(f"{len(TESTS) - len(FAIL)} of {len(TESTS)} tests pass"); sys.exit(bool(FAIL))
