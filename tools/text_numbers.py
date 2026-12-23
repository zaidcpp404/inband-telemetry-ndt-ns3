#!/usr/bin/env python3
"""text_numbers.py: the numbers quoted in the text of the paper that are in no table or summary.

Reads results/ and prints them by section. The parts marked exploratory were added after the results
had been seen. With --write-deadlines it also rewrites results/exploratory_study6_deadlines.txt."""
import sys, warnings
import numpy as np, pandas as pd
import analyze as A, make_figures as M
warnings.filterwarnings("ignore")
S, C = M.load(); KEY = ["scenario", "scale", "tau"]
SIZE = {1: "1,500 B", 2: "256 B"}
head = lambda t: print(f"\n== {t}")
by = lambda q, sign=1: ((q.sig * sign) > 0).groupby(q.scenario).sum().to_dict()


def deadlines():
    """J_D and J_MC under the single changes of study 6 (exploratory)."""
    d = S[6]; ref = S[1][(S[1].scenario == "nsfnet_A") & S[1].seed.isin(d.seed.unique()) & S[1].cond.isin(["IN", "LOAD", "FREE"])]
    d = d.assign(var=d.scenario.str.replace("nsfnet_A_?", "", regex=True) + d.params.fillna("") + np.where(d.payload_div > 1, " samples/8", "")
                 + np.where(d.phase == "sync", " sync", "") + np.where(d.linkobs == "send", " old link rule", "") + np.where(d.sim_time == 120, " 120 s", ""))
    out = ["Exploratory (added after the results of study 6 were seen): delay and deadline measures under the single changes, NSFNET A, 10 seeds"]
    for v, g in [("reference", ref)] + list(d.groupby("var")):
        t = []
        for y, n in (("J_D", "J_D"), ("JMC", "JMC")):
            E = A.effects(g, y, ["load", "stale"]); a, s = E[E.effect == "load"], E[E.effect == "stale"]
            L, T = A.mean_below(g, y, "LOAD", "FREE"), A.mean_below(g, y, "IN", "LOAD"); lo, hi = A.boot(L - T)
            t.append(f"{n}: load up {(a.sig > 0).sum()} down {(a.sig < 0).sum()}, stale up {(s.sig > 0).sum()} down {(s.sig < 0).sum()}, means {L.mean():+.4f} / {T.mean():+.4f}, diff [{lo:.4f}, {hi:.4f}]")
        out.append(f"{v:18s} " + " | ".join(t))
    return "\n".join(out) + "\n"


def main():
    head("Model: offered load of a healthcare access link, and telemetry as a share of the production bytes")
    for s in (1, .3, .1, .03):
        print(f"s = {s:<4g}", " ".join(f"{t:g}/s: {A.over(s, t):.2f}, {100 * 307200 * t / 25e6 / s:.1f}%;" for t in (.5, 1, 2, 5, 10)))
    head("Measures: share of packet loss in J without telemetry load, below capacity")
    for k in SIZE:
        b = S[k][S[k].below & (S[k].cond == "FREE")].groupby("scenario")[["L", "J"]].mean(); print(SIZE[k], (20 * b.L / b.J).round(3).to_dict())
    head("Production traffic: share of the added cost caused by load")
    for k in SIZE:
        for n in A.NETS:
            d = S[k][S[k].scenario == n]; t = []
            for y, lo in (("J_D", 0), ("JMC", .1 if k == 1 else 0)):
                q = d[d.scale >= lo]; l, s = A.mean_below(q, y, "LOAD", "FREE").mean(), A.mean_below(q, y, "IN", "LOAD").mean(); t.append(f"{y} {l / (l + s):.3f}")
            print(SIZE[k], n, *t)
    head("Production traffic: healthcare packets lost or late, NSFNET A, 2 samples/s, %")
    q = S[1][(S[1].scenario == "nsfnet_A") & (S[1].tau == 2)]; print((100 * q.groupby(["scale", "cond"]).U_H.mean().unstack()[["FREE", "LOAD", "IN"]]).round(1).to_string())
    head("Routing cost: load with frozen routing (exploratory), cells of 20 in which it raises / lowers J")
    for k in SIZE:
        for n in A.NETS:
            w = A.wide(S[k][S[k].scenario == n], "J", ["scale", "tau"]); e = A.cells(w["IN_FZ"] - w["FREE_FZ"], ["scale", "tau"]); print(SIZE[k], n, (e.sig > 0).sum(), "/", (e.sig < 0).sum())
    head("Routing cost: packet loss below capacity, 256 B, %")
    print((100 * S[2][S[2].below].groupby(["scenario", "cond"]).L.mean().unstack()).round(2).to_string())
    head("Routing cost: cells below capacity in which J rises")
    for k in SIZE:
        q = C[k][(C[k].y == "J") & C[k].below]; print(SIZE[k], {e: by(q[q.effect == e]) for e in ("stale", "late", "loss") if (q.effect == e).any()})
    head("Monitoring: fidelity by rate")
    for c in ("FREE", "IN"):
        print(c, "1,500 B"); print(S[1][S[1].cond == c].groupby(KEY).F.mean().unstack().round(4).to_string())
    for k in SIZE:
        b = S[k][S[k].cond == "IN"].groupby(KEY).F.mean().unstack(); print(SIZE[k], "best rate in band"); print(b.idxmax(axis=1).unstack().to_string())
    head("Monitoring: mean age in band at s = 0.03, s")
    print(S[1][(S[1].scale == .03) & (S[1].cond == "IN")].groupby(["scenario", "tau"]).age.mean().unstack().round(2).to_string())
    head("Monitoring: cells with kappa < 0.1, largest loss of F and range of samples lost")
    for k in SIZE:
        w = S[k][S[k].cond == "IN"].groupby(KEY)[["kappa", "lost"]].mean().reset_index(); f = C[k][(C[k].y == "F") & (C[k].effect == "stale")]
        m = w.merge(f, on=KEY); print(SIZE[k], "largest in any cell", round(m["mean"].max(), 4), "| kappa < 0.1:", round(m[m.kappa < .1]["mean"].max(), 4), m[m.kappa < .1].groupby("scenario").lost.agg(["min", "max"]).round(3).to_dict("index"))
    head("Monitoring: age formula against the runs (exploratory), 1,500 B")
    w = S[1][S[1].cond == "IN"].groupby(KEY)[["age", "kappa", "lost", "tel_delay"]].mean().reset_index()
    e = (w.tel_delay + (.5 + w.lost / (1 - w.lost)) / w.tau) / w.age - 1
    for t, q in (("kappa < 0.1", e[w.kappa < .1]), ("all cells", e)): print(f"{t}: error {q.min():+.3f} to {q.max():+.3f}, median size {q.abs().median():.4f}")
    head("Value of telemetry: settings (network, scale)")
    c = C[5]; lose, win = c[c["default sig"] > 0], c[c["default sig"] < 0]
    print("loses:", lose[["scenario", "scale"]].values.tolist()); print("wins:", len(win), "| at least halves the cost:", int((win.default < win.infofree / 2).sum()))
    print("share of the gap that anchoring closes:", (1 - (lose.anchored - lose.infofree) / (lose.default - lose.infofree)).round(3).tolist(), "| largest rise of J elsewhere:", round((win.anchored - win.default).max(), 4))
    head("Rates and guarantees: settings in which some rate meets them, of all settings")
    print(C[4].groupby(["scenario", "queue", "scale", "kind"]).miss.min().le(0).groupby("kind").agg(["sum", "size"]).to_string())
    head("Sampling on error: bytes against the nearest periodic rate")
    t = C[7]; print(t.assign(more=(t.kBps / t.periodic_kBps - 1).round(3), wins=(t.F > t.F_periodic) & (t.pF_holm < .05) & ~((t.pJ_holm < .05) & (t.J > t.J_periodic)))[["trigger", "scale", "more", "wins"]].to_string(index=False))
    head("Slow links: added delay cost J_D by scale, s, and their share of the average (1.1.0)")
    for k in SIZE:
        for n in A.NETS:
            q = C[k][(C[k].scenario == n) & (C[k].y == "J_D") & (C[k].effect == "load") & C[k].below]; m = q.groupby("scale")["mean"].mean()
            t = []
            for y in ("J_D", "JMC"):
                d = S[k][(S[k].scenario == n) & (S[k].scale >= .1)]; l, s = A.mean_below(d, y, "LOAD", "FREE").mean(), A.mean_below(d, y, "IN", "LOAD").mean(); t.append(f"{y} {l / (l + s):.3f}")
            print(SIZE[k], n, f"s = 1 {m[1.0]:.4f}, s = 0.03 {m[.03]:.3f} ({q[q.scale == .03]['mean'].sum() / q['mean'].sum():.0%} of the average); share of load without s = 0.03:", *t)
    head("Fewer seeds: H1 with the first ten seeds, 1,500 B, cells of 17 in which load raises J (exploratory, 1.1.0)")
    for n in A.NETS:
        d = S[1][(S[1].scenario == n) & (S[1].seed <= 10010)]; e = A.effects(d, "J", ["load"]); lo, hi = A.boot(A.mean_below(d, "J", "LOAD", "FREE") - A.mean_below(d, "J", "IN", "LOAD"))
        print(n, ((e.sig > 0) & e.below).sum(), f"difference to staleness [{lo:.3f}, {hi:.3f}]")
    head("Lost samples better than late ones: cells with a significantly higher F in IN than in LATE (1.1.0)")
    q = C[1][(C[1].y == "F") & (C[1].effect == "loss") & (C[1].sig < 0)]; print(q[["scenario", "scale", "tau", "mean", "below"]].to_string(index=False))
    head("Abilene: J with the true delays against no telemetry; links on the two paths (1.1.0)")
    a5 = S[5][S[5].scenario == "abilene"]; print(a5[a5.policy.isin(["oracle", "infofree"])].groupby(["policy", "scale"]).J.mean().unstack().round(3).to_string())
    h = {}
    for l in open(f"{A.HERE}/scenarios/abilene.scn"):
        if l.startswith("PATH"): t = l.split(); h[t[1], t[2]] = len(t) - 4
    d = [h[i, "1"] - h[i, "0"] for i, k in h if k == "0"]; print("second path longer for", sum(x > 0 for x in d), "of", len(d), "devices")
    head("Slowest access link (1.1.0)"); print(f"{500e3 * .03 / .85 * 8 / 1e3:.0f} kbit/s; one healthcare sample takes {4096 / (500e3 * .03 / .85):.2f} s")
    head("Sensitivity"); x = deadlines(); print(x)
    f = f"{A.HERE}/results/exploratory_study6_deadlines.txt"
    if "--write-deadlines" in sys.argv: open(f, "w").write(x)
    else: print("same as the archived file:", open(f).read().split() == x.split())


if __name__ == "__main__":
    main()
