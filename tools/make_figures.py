#!/usr/bin/env python3
"""make_figures.py: every data figure and table of the paper, straight from results/.

Writes paper/figures/*.pdf, paper/tables/*.tex and paper/tables/numbers.json."""
import json, os, sys, warnings
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A
warnings.filterwarnings("ignore")
H = A.HERE; R, FIG, TAB = f"{H}/results", f"{H}/paper/figures", f"{H}/paper/tables"
NETS = A.NETS; NAME = {"nsfnet_A": "NSFNET A", "nsfnet_B": "NSFNET B", "abilene": "Abilene", "geant2": "GÉANT2"}
TEX = dict(NAME, geant2=r"G\'EANT2")
BLUE, ORANGE, AQUA, VIOLET, INK, GREY = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#191919", "#666666"
W = 5.2                                      # text width of the journal class, inches
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5,
    "axes.titlesize": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "legend.fontsize": 7.2,
    "axes.edgecolor": "#9c9c9c", "axes.linewidth": .6, "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
    "axes.labelcolor": INK, "xtick.color": GREY, "ytick.color": GREY, "xtick.major.width": .5, "ytick.major.width": .5, "xtick.minor.width": .4, "ytick.minor.width": .4,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "grid.color": "#e6e6e6", "grid.linewidth": .5, "axes.axisbelow": True,
    "pdf.fonttype": 42, "legend.frameon": False, "figure.dpi": 200, "mathtext.default": "regular"})


def load():
    S, C = {}, {}
    for k in range(1, 8):
        d = pd.read_csv(f"{R}/study{k}.csv", low_memory=False)
        d["J_D"] = d.D + d.D99; d["lost"] = d.tel_drop / d.tel_gen.clip(lower=1)
        d["below"] = [A.over(a, b) < 1 for a, b in zip(d.scale, d.tau)] if d.tau.notna().all() else False
        S[k] = d; C[k] = pd.read_csv(f"{R}/cells_study{k}.csv")
    return S, C


def save(f, n):
    f.savefig(f"{FIG}/{n}.pdf", bbox_inches="tight", pad_inches=.02)
    plt.close(f)


def scatter(ax, x, c, col, mk, lab):
    s = c.sig.values != 0
    ax.scatter(x[~s], c["mean"].values[~s], s=15, marker=mk, facecolors="white", edgecolors=col, linewidths=.8, zorder=3)
    ax.scatter(x[s], c["mean"].values[s], s=17, marker=mk, facecolors=col, edgecolors="white", linewidths=.4, zorder=4)


def handles(items):
    return [mpl.lines.Line2D([], [], ls="", marker=m, mfc=f, mec=e, ms=4.6, mew=.8, label=l) for l, m, f, e in items]


def fig_delay(C):
    f, ax = plt.subplots(2, 4, figsize=(W, 2.95), sharex=True, sharey="row")
    c = C[1]
    for j, n in enumerate(NETS):
        for i, y in enumerate(("J_D", "JMC")):
            a = ax[i, j]; a.axvspan(1, 4, color="#f3f3f3", lw=0, zorder=0); a.axhline(0, color="#9c9c9c", lw=.6, zorder=1); a.grid(axis="y")
            for e, col, mk in (("load", BLUE, "o"), ("stale", ORANGE, "s")):
                q = c[(c.scenario == n) & (c.y == y) & (c.effect == e) & ((c.scale >= .1) | (y == "J_D"))]
                scatter(a, np.array([A.over(s, t) for s, t in zip(q.scale, q.tau)]), q, col, mk, e)
            a.set_xscale("log"); a.set_xlim(.38, 3.2); a.set_xticks([.5, 1, 2]); a.set_xticklabels(["0.5", "1", "2"]); a.xaxis.set_minor_locator(mpl.ticker.NullLocator())
            a.set_yscale("symlog", linthresh=.01, linscale=.7); a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
            a.set_yticks([0, .01, .1, 1] if y == "J_D" else [0, .01, .1]); a.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax[0, j].set_title(NAME[n])
    ax[0, 0].set_ylim(-.008, 6); ax[1, 0].set_ylim(-.008, .7)
    ax[0, 0].set_ylabel("Added $J_D$ (s)"); ax[1, 0].set_ylabel("Added $J_{MC}$")
    f.supxlabel("Offered load of a healthcare access link, telemetry included", fontsize=7.5, y=.075)
    f.legend(handles=handles([("Load", "o", BLUE, BLUE), ("Staleness", "s", ORANGE, ORANGE), ("Filled: significant", "o", GREY, GREY), ("Hollow: not significant", "o", "white", GREY)]), loc="upper center", ncol=4, bbox_to_anchor=(.53, 1.035), handletextpad=.2, columnspacing=1.4)
    f.tight_layout(rect=(0, .01, 1, .965), h_pad=.6, w_pad=.4); save(f, "fig_delay")


def below_ci(d, y, a, b):
    x = A.mean_below(d, y, a, b); return x.mean(), *A.boot(x)


def fig_routing(S):
    f, ax = plt.subplots(1, 2, figsize=(W, 2.0), sharey=True, sharex=True)
    for a, k, t in ((ax[0], 1, "1,500-byte packets"), (ax[1], 2, "256-byte packets")):
        a.axvline(0, color="#9c9c9c", lw=.6, zorder=1); a.grid(axis="x")
        for i, n in enumerate(NETS):
            d = S[k][S[k].scenario == n]
            for p, col, mk, dy, fc in ((("LOAD", "FREE"), BLUE, "o", -.25, BLUE), (("IN_FZ", "FREE_FZ"), BLUE, "D", 0, "white"), (("IN", "LOAD"), ORANGE, "s", .25, ORANGE)):
                m, lo, hi = below_ci(d, "J", *p)
                a.plot([lo, hi], [i + dy] * 2, color=col, lw=1.3, zorder=2, solid_capstyle="round"); a.plot(m, i + dy, mk, mfc=fc, mec=col, ms=4.6, mew=.9, zorder=3)
        a.set_title(t); a.set_yticks(range(4)); a.set_yticklabels([NAME[n] for n in NETS], color=INK); a.set_ylim(3.55, -.55); a.tick_params(axis="y", length=0)
        for h in (.5, 1.5, 2.5): a.axhline(h, color="#ededed", lw=.5, zorder=0)
    f.supxlabel("Added routing cost $J$, mean of the 17 cells below capacity", fontsize=7.5, y=.10)
    f.legend(handles=handles([("Load, closed loop", "o", BLUE, BLUE), ("Load, routing frozen", "D", "white", BLUE), ("Staleness, closed loop", "s", ORANGE, ORANGE)]), loc="upper center", ncol=3, bbox_to_anchor=(.54, 1.06), handletextpad=.2, columnspacing=1.6)
    f.tight_layout(rect=(0, .01, 1, .96), w_pad=1.2); save(f, "fig_routing")


def fig_monitor(S, C):
    f, ax = plt.subplots(1, 4, figsize=(W, 1.75), sharex=True, sharey=True)
    for a, n in zip(ax, NETS):
        k = S[1][(S[1].scenario == n) & (S[1].cond == "IN")].groupby(["scale", "tau"]).kappa.mean()
        a.axvline(.1, color="#9c9c9c", lw=.6, ls=(0, (3, 2)), zorder=1); a.grid(axis="y"); a.axhline(0, color="#9c9c9c", lw=.6, zorder=1)
        for e, col, mk in (("late", AQUA, "o"), ("loss", VIOLET, "^")):
            q = C[1][(C[1].scenario == n) & (C[1].y == "F") & (C[1].effect == e)].set_index(["scale", "tau"]).reindex(k.index).reset_index()
            scatter(a, k.values, q, col, mk, e)
        a.set_xscale("log"); a.set_yscale("symlog", linthresh=.001, linscale=.5); a.set_xlim(.004, 40); a.set_ylim(-.012, .15); a.set_title(NAME[n])
        a.set_xticks([.01, .1, 1, 10]); a.set_xticklabels(["0.01", "0.1", "1", "10"]); a.xaxis.set_minor_locator(mpl.ticker.NullLocator()); a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        a.set_yticks([-.01, -.001, 0, .001, .01, .1]); a.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−")))
    ax[0].set_ylabel("Fall in fidelity $F$"); f.supxlabel("κ = sampling rate × mean telemetry delay", fontsize=7.5, y=.10)
    f.legend(handles=handles([("Late samples", "o", AQUA, AQUA), ("Lost samples", "^", VIOLET, VIOLET), ("Filled: significant", "o", GREY, GREY), ("Hollow: not significant", "o", "white", GREY)]), loc="upper center", ncol=4, bbox_to_anchor=(.54, 1.08), handletextpad=.2, columnspacing=1.4)
    f.tight_layout(rect=(0, .01, 1, .96), w_pad=.4); save(f, "fig_monitor")


def fig_value(C):
    c = C[5]; f, ax = plt.subplots(1, 4, figsize=(W, 1.85), sharey=True)
    for a, n in zip(ax, NETS):
        q = c[c.scenario == n].sort_values("scale", ascending=False); x = np.arange(4); a.grid(axis="y")
        for y, col, mk, ls in (("infofree", GREY, "D", (0, (3, 2))), ("default", BLUE, "o", "-"), ("anchored", ORANGE, "s", "-"), ("oracle", AQUA, "^", "-")):
            a.plot(x, q[y], color=col, marker=mk, ls=ls, lw=1.3, ms=4.4, mec="white", mew=.5, clip_on=False, zorder=3)
        a.set_title(NAME[n]); a.set_xticks(x); a.set_xticklabels([f"{s:g}" for s in q.scale]); a.set_xlim(-.2, 3.2); a.set_ylim(0, 5)
    ax[0].set_ylabel("Routing cost $J$, best rate"); f.supxlabel("Capacity scale $s$", fontsize=7.5, y=.10)
    f.legend(handles=[mpl.lines.Line2D([], [], color=c, marker=m, ls=l, lw=1.3, ms=4.4, mec="white", mew=.5, label=t) for t, c, m, l in (("No telemetry", GREY, "D", (0, (3, 2))), ("In-band telemetry", BLUE, "o", "-"), ("In-band, anchored", ORANGE, "s", "-"), ("True state", AQUA, "^", "-"))], loc="upper center", ncol=4, bbox_to_anchor=(.54, 1.08), columnspacing=1.4, handletextpad=.4)
    f.tight_layout(rect=(0, .01, 1, .96), w_pad=.4); save(f, "fig_value")


def num(v, d=3):
    s = f"{v:.{d}f}"; s = s if float(s) != 0 else s.replace("-", ""); return s.replace("-", "$-$")


def write(n, rows):
    open(f"{TAB}/{n}.tex", "w").write("% written by tools/make_figures.py from results/\n" + "\n".join(rows) + "\n")


def tables(S, C):
    N = {}
    ct = lambda q: ((q.sig > 0).sum(), (q.sig < 0).sum())
    rows_d, rows_j, rows_f = [], [], []
    for k, size in ((1, "1,500"), (2, "256")):
        for t in (rows_d, rows_j, rows_f):
            if k == 2: t.append(r"\midrule")
        for i, n in enumerate(NETS):
            d = S[k][S[k].scenario == n]; c = C[k][C[k].scenario == n]; g = lambda y, e: c[(c.y == y) & (c.effect == e)]
            head = f"{size if i == 0 else ''} & {TEX[n]}"
            free = d[d.below & (d.cond == "FREE")].J_D.mean(); lj, sj = below_ci(d, "J_D", "LOAD", "FREE")[0], below_ci(d, "J_D", "IN", "LOAD")[0]
            lo = .1 if k == 1 else 0; dd = d[d.scale >= lo]; q = lambda e: g("JMC", e)[g("JMC", e).scale >= lo]
            um, ul, us = dd[dd.below & (dd.cond == "FREE")].JMC.mean(), below_ci(dd, "JMC", "LOAD", "FREE")[0], below_ci(dd, "JMC", "IN", "LOAD")[0]
            a, b, e, h = ct(g("J_D", "load")), ct(g("J_D", "stale")), ct(q("load")), ct(q("stale"))
            up = lambda z: f"{z[0]}" if z[1] == 0 else f"{z[0]}\\,/\\,{z[1]}"
            rows_d.append(f"{head} & {num(free)} & {num(lj)} & {num(sj, 4)} & {up(a)} & {up(b)} & {num(um)} & {num(ul)} & {num(us, 4)} & {up(e)} & {up(h)} \\\\")
            N[f"{k}.{n}"] = dict(jd_free=free, jd_load=lj, jd_stale=sj, jd_rel=lj / free, mc_free=um, mc_load=ul, mc_stale=us, n_mc=len(q("load")))
            jl, js = below_ci(d, "J", "LOAD", "FREE"), below_ci(d, "J", "IN", "LOAD"); fz = below_ci(d, "J", "IN_FZ", "FREE_FZ")
            diff = A.mean_below(d, "J", "LOAD", "FREE") - A.mean_below(d, "J", "IN", "LOAD"); dl, dh = A.boot(diff)
            q = g("J", "load"); cl = ct(g("J", "closure")); stl = g("J", "stale")
            rows_j.append(f"{head} & {num(jl[0])} & {num(js[0])} & [{num(dl)}, {num(dh)}] & {(q[q.below].sig > 0).sum()} & {(q[q.below].sig < 0).sum()} & {(stl[stl.below].sig > 0).sum()} & {num(fz[0])} & {cl[0]} & {cl[1]} \\\\")
            fl = g("F", "stale"); w = d[d.cond == "IN"].groupby(["scale", "tau"])[["kappa"]].mean(); st = fl.set_index(["scale", "tau"])["mean"].reindex(w.index)
            ls, lt = np.log(w.index.get_level_values(0)), np.log(w.index.get_level_values(1)); rho = A.stats.spearmanr(w.kappa, st)[0]; pr = A.partial(w.kappa, st, [ls, lt])[0]
            sk0, sk1 = d[d.below & (d.cond == "FREE")].skill.mean(), d[d.below & (d.cond == "IN")].skill.mean()
            if k == 1:
                la, lo_ = below_ci(d, "F", "LATE", "LOAD")[0], below_ci(d, "F", "IN", "LATE")[0]; own = g("F", "own").set_index(["scale", "tau"])["mean"].reindex(w.index); os_ = (own / st).median()
                low = (w.kappa < .1).values; b_ = g("F", "loss").set_index(["scale", "tau"])["mean"].reindex(w.index).values > g("F", "late").set_index(["scale", "tau"])["mean"].reindex(w.index).values
                extra = f"{num(la, 4)} & {num(lo_, 4)} & {100 * os_:.0f}\\% & {b_[low].sum()} of {low.sum()}"
            else: extra = "-- & -- & -- & --"
            rows_f.append(f"{head} & {num(below_ci(d, 'F', 'IN', 'LOAD')[0], 4)} & {extra} & {num(sk0, 2)} & {num(sk1, 2)} & {num(rho, 2)} & {num(pr, 2)} \\\\")
            N[f"{k}.{n}"].update(sk_loss=(sk0 - sk1) / sk0, f_max=fl["mean"].max(), f_lowk=st[(w.kappa < .1).values].max())
    write("tab_delay", rows_d); write("tab_routing", rows_j); write("tab_monitor", rows_f)
    q = C[3][C[3].below]; rows = []
    lab = {("prio", 0): "Production first", ("tel", 0): "Telemetry first", ("prio_shared", 0): "Production first, shared buffer", ("cbs", 0): "Credit-based shaper", ("fifo", 1): "FIFO, latest sample only"}
    for key in lab:
        x = q[(q.queue == key[0]) & (q["replace"] == key[1])]; first = True
        for n in NETS:
            z = x[x.scenario == n]
            if z.empty: continue
            r = [f"{lab[key] if first else ''} & {TEX[n]}"]; first = False
            for y, dg in (("J", 3), ("J_D", 3), ("F", 4)):
                v = z[z.y == y]; m = v["mean"].mean() * (-1 if y == "F" else 1); r.append(f"{num(m, dg)} & {(v.sig < 0).sum()} & {(v.sig > 0).sum()}")
            rows.append(" & ".join(r) + r" \\")
        if key != ("fifo", 1): rows.append(r"\midrule" if key in (("prio", 0), ("tel", 0)) else r"")
    write("tab_queues", [r for r in rows if r])
    # ---- supplement
    for k, tag in ((1, "1500"), (2, "256")):
        for n in NETS:
            c = C[k][C[k].scenario == n]; rows = []
            star = lambda r, dg: num(r["mean"], dg) + (r"\textsuperscript{*}" if r.sig != 0 else "")
            for s in (1, .3, .1, .03):
                for j, t in enumerate((.5, 1, 2, 5, 10)):
                    v = lambda y, e, dg: star(c[(c.scale == s) & (c.tau == t) & (c.y == y) & (c.effect == e)].iloc[0], dg)
                    cols = [v("J_D", "load", 4), v("J_D", "stale", 4), v("JMC", "load", 4), v("JMC", "stale", 4), v("J", "load", 3), v("J", "stale", 3)] + ([v("F", "late", 4), v("F", "loss", 4)] if k == 1 else [v("F", "stale", 4)])
                    rows.append(f"{s if j == 0 else ''} & {t:g} & {A.over(s, t):.2f} & " + " & ".join(cols) + r" \\")
                if s != .03: rows.append(r"\addlinespace")
            write(f"cells_{tag}_{n}", rows)
    c = C[5]; rows = []
    for n in NETS:
        for j, (_, r) in enumerate(c[c.scenario == n].sort_values("scale", ascending=False).iterrows()):
            m = lambda w: num(r[w]) + ("" if r[w + " sig"] != 0 else r"\textsuperscript{n}") + f" ({r[w + ' rate']:g})"
            rows.append(f"{TEX[n] if j == 0 else ''} & {r['scale']:g} & {num(r.infofree)} & {num(r.oracle)} & " + " & ".join(m(w) for w in ("default", "default, out of band", "hold", "mean", "anchored")) + r" \\")
        if n != "geant2": rows.append(r"\addlinespace")
    write("sup_value", rows)
    c, d = C[6], S[6]; rows = []
    lab = [("reference", "Reference"), ("eta=0.05", r"Controller step $\eta=0.05$"), ("eta=0.3", r"Controller step $\eta=0.3$"), ("eta=0.7", r"Controller step $\eta=0.7$"), ("buffer_tel_pkts=2", "Buffer floor 2 samples"), ("buffer_tel_pkts=32", "Buffer floor 32 samples"),
           ("samples/8", "Samples one eighth as large"), ("sync", "All devices sample together"), ("old link rule", "All links read at the source"), ("120 s", "Runs of 120 s"), ("colocated", "Twin at the edge router"), ("central", "One central twin")]
    c["var"] = c["var"].str.strip(); ex = {}
    for l in open(f"{R}/exploratory_study6_deadlines.txt"):
        if "J_D:" in l:
            v = l[:19].strip(); u = [int(w.split()[0]) for w in l.split("up ")[1:]]; ex[v] = u
    for v, t in lab:
        q = c[c["var"] == v]; a, b, g = (q[(q.y == y) & (q.effect == e)] for y, e in (("J", "load"), ("J", "stale"), ("F", "stale")))
        mm = lambda z: z[z.below]["mean"].mean()
        u = ex[v]
        rows.append(f"{t} & {num(mm(a))} & {num(mm(b))} & {(a.sig > 0).sum()} & {(a.sig < 0).sum()} & {(b.sig > 0).sum()} & {(b.sig < 0).sum()} & {u[0]} & {u[1]} & {u[2]} & {u[3]} & {num(mm(g), 4)} & {(g.sig > 0).sum()} \\\\")
        if v == "reference": rows.append(r"\midrule")
    write("sup_changes", rows)
    c = C[4]; rows = []
    for n in NETS:
        for q_, ql in (("fifo", "FIFO"), ("prio", "Production first")):
            for s in (1, .3, .1, .03):
                r = [TEX[n] if (q_ == "fifo" and s == 1) else "", ql if s == 1 else "", f"{s:g}"]
                for kd in ("uniform", "per tier"):
                    x = c[(c.scenario == n) & (c.queue == q_) & (c.scale == s) & (c.kind == kd)]
                    if x.empty: r += [r"\multicolumn{3}{c}{not run}"]; continue
                    ok = x[x.miss <= 0]; b = ok.loc[ok.tel_Bps.idxmin()] if len(ok) else x.loc[x.miss.idxmin()]
                    w = {"agevio_H": "age, H", "agevio_I": "age, I", "agevio_C": "age, C", "add_H": "deadline, H", "add_I": "deadline, I", "add_C": "deadline, C"}[b.worst]
                    r += [f"({b.taus.replace(';', ', ')})", "met" if len(ok) else num(b.miss, 1), "" if len(ok) else w]
                rows.append(" & ".join(r) + r" \\")
        if n != "geant2": rows.append(r"\addlinespace")
    write("sup_rates", rows)
    rows = []
    for (tr), g in C[7].groupby("trigger"):
        for j, (_, r) in enumerate(g.sort_values("scale", ascending=False).iterrows()):
            s = lambda p: "" if p < .05 else r"\textsuperscript{n}"
            rows.append(f"{float(tr.split(':')[1]) if j == 0 else ''} & {r.scale if False else r['scale']:g} & {r.rate:.2f} & {r.kBps:.0f} & {r.periodic:g} & {r.periodic_kBps:.0f} & {num(r.J)}{s(r.pJ_holm)} & {num(r.J_periodic)} & {num(r.F, 4)}{s(r.pF_holm)} & {num(r.F_periodic, 4)} \\\\")
        rows.append(r"\addlinespace")
    write("sup_trigger", rows[:-1])
    d = S[1]; rows = []
    for s in (1, .3, .1, .03):
        for j, t in enumerate((.5, 1, 2, 5, 10)):
            z = d[(d.cond == "IN") & (d["scale"] == s) & (d.tau == t)].groupby("scenario")[["kappa", "lost", "tel_delay"]].mean()
            rows.append(f"{s if j == 0 else ''} & {t:g} & " + " & ".join(f"{1e3 * z.tel_delay[n]:.0f} & {100 * z.lost[n]:.1f} & {z.kappa[n]:.3g}" for n in NETS) + r" \\")
        if s != .03: rows.append(r"\addlinespace")
    write("sup_telemetry", rows)
    json.dump(N, open(f"{TAB}/numbers.json", "w"), indent=1, default=float)
    print(json.dumps({k: {a: round(float(b), 4) for a, b in v.items()} for k, v in N.items()}, indent=0))


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True); os.makedirs(TAB, exist_ok=True); S, C = load()
    tables(S, C); fig_delay(C); fig_routing(S); fig_monitor(S, C); fig_value(C)
