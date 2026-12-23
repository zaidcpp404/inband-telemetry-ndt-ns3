#!/usr/bin/env python3
"""make_scenario.py: write the ns-3 scenario files from the network data alone.

This script replaces export_from_fbts.py: it needs only numpy, not the fluid engine.
The rules:
  devices       100, attached round-robin to five edge routers; tiers in blocks
                (30 healthcare, 40 industry, 30 smart city)
  destinations  drawn once per network from the other four edge routers with
                probabilities 0.40, 0.25, 0.16, 0.11, 0.08 (renormalized over four),
                seeded by crc32("<network>|100"), so they never change with the run seed
  paths         0: fewest hops; 1: fewest hops without the first link of path 0
  backbone      one capacity for all links: the 70th percentile of the mean production
                load over loaded links with every device on path 0, divided by 0.85
  access        peak production rate (2 x 250 kB/s) divided by 0.85
  twin router   "adjacent" (default): the first neighbour of the edge router;
                "colocated": the edge router itself;
                "central": one router for all devices, the one with the fewest total
                hops from the edge routers (lowest id on a tie)

Usage: python3 make_scenario.py <NSFNET_A|NSFNET_B|Abilene|GEANT2> <out.scn> [adjacent|colocated|central]
"""
import heapq
import sys
import zlib

import numpy as np

# NSFNET, 14 routers and 21 links
NSFNET = [(0, 1), (0, 2), (0, 7), (1, 2), (1, 3), (2, 5), (3, 4), (3, 10), (4, 5), (4, 6),
          (5, 9), (5, 13), (6, 7), (7, 8), (8, 9), (8, 11), (10, 11), (10, 12), (11, 12),
          (12, 13), (9, 12)]
# Abilene, 11 routers and 14 links, Internet Topology Zoo (Abilene.gml): 0 New York,
# 1 Chicago, 2 Washington DC, 3 Seattle, 4 Sunnyvale, 5 Los Angeles, 6 Denver,
# 7 Kansas City, 8 Houston, 9 Atlanta, 10 Indianapolis
ABILENE = [(0, 1), (0, 2), (1, 10), (2, 9), (3, 4), (3, 6), (4, 5), (4, 6), (5, 8), (6, 7),
           (7, 8), (7, 10), (8, 9), (9, 10)]
# GEANT2, 24 routers and 37 links, RouteNet dataset geant2bw
GEANT2 = [(0, 1), (0, 2), (1, 3), (1, 6), (1, 9), (2, 3), (2, 4), (3, 5), (3, 6), (4, 7),
          (5, 8), (6, 8), (6, 9), (7, 8), (7, 11), (8, 11), (8, 12), (8, 17), (8, 18), (8, 20),
          (9, 10), (9, 12), (9, 13), (10, 13), (11, 14), (11, 20), (12, 13), (12, 19), (12, 21),
          (14, 15), (15, 16), (16, 17), (17, 18), (18, 21), (19, 23), (21, 22), (22, 23)]
NETS = {  # name in the file, key of the destination draw, links, edge routers
    "NSFNET_A": ("nsfnet_A", "nsfnet", NSFNET, (5, 12, 2, 0, 3)),
    "NSFNET_B": ("nsfnet_B", "nsfnet", NSFNET, (5, 12, 0, 1, 2)),
    "Abilene": ("abilene", "abilene", ABILENE, None),
    "GEANT2": ("geant2", "geant2", GEANT2, (8, 9, 12, 1, 3)),
}
ABILENE_EDGES = (4, 6, 7, 8, 9)
N, RATE, TARGET, PROP = 100, 250e3, 0.85, 0.002
TIERS = [("H", 30, "4096 0.5 0.1 0.95 1.2 0.45 3"), ("I", 40, "3072 1.0 0.05 0.93 0.8 0.4 2"),
         ("C", 30, "2048 2.0 0.2 0.9 0.4 0.3 1")]
POP = np.array([0.40, 0.25, 0.16, 0.11, 0.08])
PARAMS = """onoff_xm_s 0.12
pareto_shape 1.5
ou_dt 0.01
mu_anchor 3.0
mu_sd 1.0
x0_sd 0.5
coldstart_sd 0.3
coldstart_theta_factor 0.5
mom_window 60
mom_refit_every 8
link_prior_decay 0.005
link_obs_tc_s 0.5
ctrl_smooth 0.35
eta 0.1
tiebreak_mod 97
backoff_frac 0.8
buffer_ms 50.0
buffer_tel_pkts 8
alpha 1.0
beta 20.0
gamma 2e-09
p_idle_Bps 2500.0
tel_prop_s 0.002"""


def shortest(adj, s, t, banned=None):
    """Fewest hops; on a tie, the path found first by Dijkstra with a (distance, id) heap."""
    dist, prev, pq = {s: 0}, {}, [(0, s)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u]:
            continue
        for v in adj[u]:
            if (u, v) != banned and d + 1 < dist.get(v, 1 << 30):
                dist[v] = d + 1
                prev[v] = u
                heapq.heappush(pq, (d + 1, v))
    path = [t]
    while path[-1] != s:
        path.append(prev[path[-1]])
    return path[::-1]


def build(net, twin="adjacent"):
    name, key, links, edges = NETS[net]
    edges = edges or ABILENE_EDGES
    n_routers = 1 + max(max(l) for l in links)
    adj = [[] for _ in range(n_routers)]
    for u, v in links:
        adj[u].append(v)
        adj[v].append(u)
    rng = np.random.default_rng(zlib.crc32(f"{key}|{N}".encode()))
    dev, load = [], {}
    tier = [t for t, n, _ in TIERS for _ in range(n)]
    for i in range(N):
        e = edges[i % 5]
        others = [r for r in edges if r != e]
        dst = others[rng.choice(4, p=POP[:4] / POP[:4].sum())]
        p0 = shortest(adj, e, dst)
        p1 = shortest(adj, e, dst, banned=(p0[0], p0[1]))
        dev.append((i, tier[i], e, dst, p0, p1))
        for l in zip(p0, p0[1:]):
            load[l] = load.get(l, 0.0) + RATE
    cap = float(np.percentile(np.array(list(load.values())), 70)) / TARGET * 8
    acc = 2 * RATE / TARGET * 8
    if twin == "adjacent":
        tel = {e: [e, adj[e][0]] for e in edges}
    elif twin == "colocated":
        tel = {e: [e] for e in edges}
    else:
        hops = [sum(len(shortest(adj, e, r)) - 1 if r != e else 0 for e in edges)
                for r in range(n_routers)]
        c = int(np.argmin(hops))
        tel = {e: shortest(adj, e, c) if c != e else [e] for e in edges}
        name += "_central"
    if twin == "colocated":
        name += "_colocated"
    L = [f"# {name}.scn: written by tools/make_scenario.py", "VERSION 1", f"NAME {name}",
         f"ROUTERS {n_routers}"]
    L += [f"LINK {u} {v} {cap:.6f} {PROP}" for u, v in links]
    L += [f"TWIN {e} {tel[e][-1]}" for e in edges]
    if twin != "adjacent":
        L += [f"TELPATH {e} " + " ".join(map(str, tel[e])) for e in edges]
    L += [f"TIER {t} {s}" for t, _, s in TIERS]
    for i, t, e, d, p0, p1 in dev:
        L.append(f"DEVICE {i} {t} {e} {d} {acc:.6f} 0 {RATE:.1f} 0.5 3 3 3 3")
        L += [f"PATH {i} {j} " + " ".join(map(str, p)) for j, p in enumerate((p0, p1))]
    L += ["PARAM " + p for p in PARAMS.splitlines()]
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    text = build(sys.argv[1], *sys.argv[3:4])
    open(sys.argv[2], "w").write(text)
    print("wrote", sys.argv[2])
