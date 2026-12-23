#!/usr/bin/env python3
"""analyze.py [STUDY ...] [--results DIR]: the comparisons of docs/COMPARISONS.md.

Reads results/study<N>.csv, prints the summary and writes one row per cell and effect to
results/cells_study<N>.csv. Harm is positive throughout: for F and skill it is the drop."""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NETS = ["nsfnet_A", "nsfnet_B", "abilene", "geant2"]
DOWN = ("F", "skill")                       # measures where lower is worse
EFFECTS = {"load": ("LOAD", "FREE"), "stale": ("IN", "LOAD"), "late": ("LATE", "LOAD"), "loss": ("IN", "LATE"),
           "total": ("IN", "FREE"), "base": ("PROBE", "FREE"), "own": ("IN", "PROBE")}


def over(scale, tau, load=1.0, div=1.0):
    """Offered load of a healthcare access link."""
    return 0.425 * load + tau * 4096 / div / (500e3 * scale / 0.85)


def boot(d, n=5000):
    d = np.asarray(d, float)
    m = d[np.random.default_rng(0).integers(0, len(d), (n, len(d)))].mean(1)
    return np.percentile(m, [2.5, 97.5])


def wil(d):
    d = np.asarray(d, float)
    return 1.0 if np.allclose(d, 0) else float(stats.wilcoxon(d).pvalue)


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); a = np.empty(len(p)); m = 0
    for k, i in enumerate(o):
        m = max(m, (len(p) - k) * p[i]); a[i] = min(m, 1)
    return a


def wide(d, y, keys):
    return d.pivot_table(index=keys + ["seed"], columns="cond", values=y, dropna=False)


def cells(diff, keys, sign=1):
    """One row per cell from a Series of paired differences indexed by keys + seed."""
    R = []
    for k, x in diff.groupby(level=keys):
        v = sign * x.values
        assert not np.isnan(v).any(), (k, "missing runs")
        lo, hi = boot(v)
        R.append(dict(zip(keys, k if isinstance(k, tuple) else (k,)), mean=v.mean(), lo=lo, hi=hi, n=len(v), pos=int((v > 0).sum()), p=wil(v)))
    R = pd.DataFrame(R); R["p_holm"] = holm(R.p); R["sig"] = np.where(R.p_holm < 0.05, np.sign(R["mean"]), 0).astype(int)
    return R


def effects(d, y, which, keys=("scale", "tau")):
    keys, w, out = list(keys), wide(d, y, list(keys)), []
    for e in which:
        if e == "closure":
            x = (w["IN"] - w["FREE"]) - (w["IN_FZ"] - w["FREE_FZ"])
        elif e == "closure_load":
            x = (w["LOAD"] - w["FREE"]) - (w["IN_FZ"] - w["FREE_FZ"])
        else:
            a, b = EFFECTS[e]; x = w[a] - w[b]
        c = cells(x, keys, -1 if y in DOWN else 1); c["effect"], c["y"] = e, y
        out.append(c)
    r = pd.concat(out); r["below"] = [over(a, b) < 1 for a, b in zip(r.scale, r.tau)]
    return r


def line(c):
    b = c[c.below]
    return f"raises {(c.sig > 0).sum():2d}/{len(c)} (below capacity {(b.sig > 0).sum():2d}/{len(b)}), lowers {(c.sig < 0).sum()}; mean below capacity {b['mean'].mean():+.4f}, largest {c['mean'].max():+.4f}"


def mean_below(d, y, a, b):
    """Per seed: the mean over the cells below capacity of condition a minus b."""
    x = d[[over(s, t) < 1 for s, t in zip(d.scale, d.tau)]].groupby(["cond", "seed"])[y].mean().unstack(0)
    return (x[a] - x[b]) * (-1 if y in DOWN else 1)


def partial(x, y, ctrl):
    r = lambda v: stats.rankdata(v)
    Z = np.column_stack([np.ones(len(x))] + [r(c) for c in ctrl])
    e = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    k = np.corrcoef(e(r(x)), e(r(y)))[0, 1]; df = len(x) - 2 - len(ctrl)
    return k, 2 * stats.t.sf(abs(k) * np.sqrt(df / max(1 - k * k, 1e-12)), df)


def decomposition(d, out, which, tag=""):
    keep = []
    for n in [n for n in d.scenario.unique()]:
        q = d[d.scenario == n]
        print(f"\n--- {n} {tag}")
        for y in ("J", "J_D", "JMC", "F", "skill"):
            E = effects(q, y, [e for e in which if y not in DOWN or e not in ("load", "closure_load")])
            E["scenario"] = n; keep.append(E)
            for e in E.effect.unique():
                print(f"{y:5s} {e:12s} {line(E[E.effect == e])}")
        L, S = mean_below(q, "J", "LOAD", "FREE"), mean_below(q, "J", "IN", "LOAD")
        lo, hi = boot(L - S)
        nl = [k for k in keep if (k.scenario == n).all() and (k.y == "J").all()][-1]
        half = ((nl.effect == "load") & nl.below & (nl.sig > 0)).sum()
        print(f"H1: load {L.mean():.3f}, staleness {S.mean():.3f}, difference [{lo:.3f}, {hi:.3f}], load significant in {half}/17 -> {'holds' if lo > 0 and half > 8 else 'FAILS'}")
        for part in ("acc", "bb"):
            print(f"    load harm below capacity, {part}: {mean_below(q, 'J_' + part, 'LOAD', 'FREE').mean():.3f}")
        w = q[q.cond == "IN"].groupby(["scale", "tau"])[["kappa", "lost", "age"]].mean()
        f = [k for k in keep if (k.scenario == n).all() and (k.y == "F").all()][-1]
        st = f[f.effect == "stale"].set_index(["scale", "tau"])["mean"].reindex(w.index)
        ls, lt = np.log(w.index.get_level_values(0)), np.log(w.index.get_level_values(1))
        print(f"H2: F falls in {(f[f.effect == 'stale'].sig > 0).sum()}/20")
        print(f"H3: kappa and F loss: Spearman {stats.spearmanr(w.kappa, st)[0]:.2f}, partial given scale and rate {partial(w.kappa, st, [ls, lt])[0]:.2f} (p = {partial(w.kappa, st, [ls, lt])[1]:.3g}); "
              f"share of samples lost: {stats.spearmanr(w.lost, st)[0]:.2f}, partial {partial(w.lost, st, [ls, lt])[0]:.2f} (p = {partial(w.lost, st, [ls, lt])[1]:.3g})")
        low = w.kappa < 0.1
        print(f"    kappa {w.kappa.min():.3f} to {w.kappa.max():.2f}; samples lost {w.lost.min():.3f} to {w.lost.max():.3f}; largest F loss where kappa < 0.1: {st[low].max():.4f}")
        if "late" in which:
            a = f[f.effect == "late"].set_index(["scale", "tau"])["mean"]; b = f[f.effect == "loss"].set_index(["scale", "tau"])["mean"]
            print(f"H3b: loss part exceeds late part in {(b > a)[low].sum()}/{low.sum()} cells with kappa < 0.1, and in {(b > a).sum()}/20 overall")
            o = f[f.effect == "own"].set_index(["scale", "tau"])["mean"]
            print(f"    share of the F loss that telemetry's own bytes cause, mean over cells: {(o / st).median():.2f} (median)")
        if "closure" in which:
            c = nl[nl.effect == "closure"]
            print(f"H4: closure J positive {(c.sig > 0).sum()}, negative {(c.sig < 0).sum()} of 20")
    pd.concat(keep).to_csv(out, index=False)


def against(d, ref, y, keys, sign=1):
    a, b = d.set_index(keys + ["seed"])[y], ref.set_index(keys + ["seed"])[y]
    return cells((a - b.reindex(a.index)), keys, sign)


def study3(d, base, out):
    keep = []
    for (n, q, r), g in d.groupby(["scenario", "queue", "replace"]):
        ref = base[(base.scenario == n) & base.seed.isin(g.seed.unique())]
        print(f"\n--- {n}: {q}{' + latest sample' if r else ''}, in band, against FIFO")
        for y in ("J", "J_D", "JMC", "F", "agevio_H", "age"):
            c = against(g[g.cond == "IN"], ref[ref.cond == "IN"], y, ["scale", "tau"], -1 if y in DOWN else 1)
            c["below"] = [over(a, b) < 1 for a, b in zip(c.scale, c.tau)]
            c["scenario"], c["queue"], c["replace"], c["y"] = n, q, r, y; keep.append(c)
            b = c[c.below]
            print(f"{y:9s} worse in {(b.sig > 0).sum():2d}, better in {(b.sig < 0).sum():2d} of {len(b)} below capacity; mean change {b['mean'].mean():+.4f}")
        m = pd.concat([g, ref[ref.cond == "FREE"]])
        for y in ("J", "F"):
            print(f"{y:9s} mean below capacity: " + (f"load {mean_below(m, y, 'LOAD', 'FREE').mean():+.4f}, " if y == "J" else "") + f"staleness {mean_below(m, y, 'IN', 'LOAD').mean():+.4f}, in-band {g[(g.cond == 'IN') & np.array([over(a, b) < 1 for a, b in zip(g.scale, g.tau)])][y].mean():.4f}")
    pd.concat(keep).to_csv(out, index=False)


def study4(d, base, s3, out):
    free = base[(base.cond == "FREE") & (base.tau == 2)].groupby(["scenario", "scale", "seed"])[["U_H", "U_I", "U_C"]].mean()
    uni = pd.concat([base[base.cond == "IN"].assign(queue="fifo"), s3[(s3.cond == "IN") & (s3.queue == "prio") & (s3["replace"] == 0)]])
    uni = uni.assign(taus=uni.tau.map(lambda t: ";".join([f"{t:g}"] * 3)), kind="uniform")
    a = pd.concat([uni, d.assign(kind="per tier")])
    for k in "HIC":
        a["add_" + k] = 100 * (a["U_" + k].values - free["U_" + k].reindex(pd.MultiIndex.from_frame(a[["scenario", "scale", "seed"]])).values)
    a = a[a.scenario.eq("nsfnet_A") | a.seed.isin(sorted(a.seed.unique())[:10])]
    g = a.groupby(["scenario", "queue", "scale", "kind", "taus"])[["add_H", "add_I", "add_C", "agevio_H", "agevio_I", "agevio_C", "tel_Bps"]].mean().reset_index()
    miss = pd.concat([g[["add_H", "add_I", "add_C"]] - 1, 100 * g[["agevio_H", "agevio_I", "agevio_C"]] - 1], axis=1)
    g["miss"], g["worst"] = miss.max(axis=1), miss.idxmax(axis=1)
    g.to_csv(out, index=False)
    for (n, q, s), x in g.groupby(["scenario", "queue", "scale"], sort=False):
        t = []
        for k in ("uniform", "per tier"):
            y = x[x.kind == k]; ok = y[y.miss <= 0]
            if y.empty:            # rate vectors ran under production priority on NSFNET A only
                t.append(f"{k} not run"); continue
            if len(ok):
                b = ok.loc[ok.tel_Bps.idxmin()]; t.append(f"{k} ({b.taus}) {b.tel_Bps / 1e3:.0f} kB/s")
            else:
                b = y.loc[y.miss.idxmin()]; t.append(f"{k} none, closest ({b.taus}) misses {b.worst} by {b.miss:.1f} points")
        print(f"{n:9s} {q:5s} s = {s:<5g} " + " | ".join(t))


def study5(d, base, out):
    D = base[base.cond.isin(["IN", "FREE"])].assign(who=lambda x: np.where(x.cond == "IN", "default", "default, out of band"))
    x = d.assign(who=np.where(d.policy == "default", d.estimator, d.policy))
    a = pd.concat([D, x]); m = a.groupby(["scenario", "scale", "who", "tau"]).J.mean()
    R = []
    for (n, s), g in a.groupby(["scenario", "scale"]):
        inf = g[g.who == "infofree"].set_index("seed").J
        row = dict(scenario=n, scale=s, infofree=inf.mean(), oracle=g[g.who == "oracle"].J.mean())
        for w in ("default", "default, out of band", "hold", "mean", "anchored"):
            t = m[n, s, w].idxmin(); v = g[(g.who == w) & (g.tau == t)].set_index("seed").J.reindex(inf.index) - inf
            row[w], row[w + " rate"], row[w + " p"], row[w + " costlier"] = m[n, s, w].min(), t, wil(v), int((v > 0).sum())
        R.append(row)
    R = pd.DataFrame(R)
    for w in ("default", "default, out of band", "hold", "mean", "anchored"):
        R[w + " sig"] = np.where(R.groupby("scenario")[w + " p"].transform(holm) < 0.05, np.sign(R[w] - R.infofree), 0).astype(int)
    R.to_csv(out, index=False)
    print("Best rate against the information-free twin (+ = costs more, - = costs less, 0 = not significant; Holm over the 4 scales)")
    for _, r in R.iterrows():
        print(f"{r.scenario:9s} s = {r.scale:<5g} no telemetry {r.infofree:6.3f}  oracle {r.oracle:6.3f} | " + " | ".join(
            f"{w} {r[w]:.3f} {'+' if r[w + ' sig'] > 0 else '-' if r[w + ' sig'] < 0 else '0'}" for w in ("default", "default, out of band", "hold", "mean", "anchored")))


def study6(d, base, out):
    ref = base[(base.scenario == "nsfnet_A") & base.seed.isin(d.seed.unique()) & base.cond.isin(["IN", "LOAD", "FREE"])]
    d = d.assign(var=d.scenario.str.replace("nsfnet_A_?", "", regex=True) + d.params.fillna("") + np.where(d.payload_div > 1, " samples/8", "")
                 + np.where(d.phase == "sync", " sync", "") + np.where(d.linkobs == "send", " old link rule", "") + np.where(d.sim_time == 120, " 120 s", ""))
    keep = []
    for v, g in [("reference", ref)] + list(d.groupby("var")):
        J, F = effects(g, "J", ["load", "stale"]), effects(g, "F", ["stale"])
        L, S = mean_below(g, "J", "LOAD", "FREE"), mean_below(g, "J", "IN", "LOAD"); lo, hi = boot(L - S)
        a, s, f = J[J.effect == "load"], J[J.effect == "stale"], F
        keep.append(pd.concat([J, F]).assign(var=v))
        print(f"{v:24s} load raises J {(a.sig > 0).sum():2d}/20, lowers {(a.sig < 0).sum()}; staleness raises J {(s.sig > 0).sum():2d}, lowers {(s.sig < 0).sum()}; F falls {(f.sig > 0).sum():2d}/20 (mean {f['mean'].mean():.4f}); "
              f"below capacity load {L.mean():.3f}, staleness {S.mean():.3f}, difference [{lo:.3f}, {hi:.3f}]; in-band J {g[(g.cond == 'IN')].J.mean():.3f}")
    pd.concat(keep).to_csv(out, index=False)


def study7(d, base, out):
    ref = base[(base.scenario == "nsfnet_A") & (base.cond == "IN")]
    t, keep = d[d.trigger.notna() & (d.trigger != "")], []
    for (tr, s), g in t[t.cond == "IN"].groupby(["trigger", "scale"]):
        b = g.tel_Bps.mean(); r = ref[ref.scale == s]
        near = min(sorted(r.tau.unique()), key=lambda x: abs(np.log(r[r.tau == x].tel_Bps.mean() / b)))
        r = r[r.tau == near].set_index("seed"); g = g.set_index("seed")
        dj, df = g.J - r.J.reindex(g.index), r.F.reindex(g.index) - g.F
        keep.append(dict(trigger=tr, scale=s, kBps=b / 1e3, rate=g.tel_rate.mean(), periodic=near, periodic_kBps=r.tel_Bps.mean() / 1e3, J=g.J.mean(), J_periodic=r.J.mean(), pJ=wil(dj), F=g.F.mean(), F_periodic=r.F.mean(), pF=wil(df)))
    K = pd.DataFrame(keep); K["pJ_holm"], K["pF_holm"] = holm(K.pJ), holm(K.pF); K.to_csv(out, index=False)
    print(K.round(4).to_string(index=False))
    l = d[d.load > 1]
    for v, g in l.groupby("load"):
        J, F = effects(g, "J", ["load", "stale"]), effects(g, "F", ["stale"])
        a, s = J[J.effect == "load"], J[J.effect == "stale"]
        print(f"traffic x {v:g} at s = 1: load raises J in {(a.sig > 0).sum()}/5 (mean {a['mean'].mean():+.3f}), staleness raises J in {(s.sig > 0).sum()}/5 (mean {s['mean'].mean():+.3f}), F falls in {(F.sig > 0).sum()}/5 (mean {F['mean'].mean():.4f}); FREE J {g[g.cond == 'FREE'].J.mean():.3f}")


def main():
    p = argparse.ArgumentParser(); p.add_argument("study", nargs="*", type=int); p.add_argument("--results", default=os.path.join(HERE, "results"))
    a = p.parse_args(); S = {}
    for k in range(1, 8):
        f = f"{a.results}/study{k}.csv"
        if os.path.exists(f):
            d = pd.read_csv(f); d["J_D"] = d.D + d.D99
            d["lost"] = d.tel_drop / d.tel_gen.clip(lower=1)
            assert not d.duplicated([c for c in d.columns[:20]]).any(), f"duplicate runs in study {k}"
            S[k] = d
    full = ["load", "stale", "late", "loss", "total", "base", "own", "closure", "closure_load"]
    for k in a.study or S:
        print(f"\n================ Study {k}: {len(S[k])} runs"); o = f"{a.results}/cells_study{k}.csv"
        if k == 1: decomposition(S[1], o, full)
        if k == 2: decomposition(S[2], o, ["load", "stale", "total", "closure", "closure_load"], "256-byte packets")
        if k == 3: study3(S[3], S[1], o)
        if k == 4: study4(S[4], S[1], S[3], o)
        if k == 5: study5(S[5], S[1], o)
        if k == 6: study6(S[6], S[1], o)
        if k == 7: study7(S[7], S[1], o)


if __name__ == "__main__":
    main()
