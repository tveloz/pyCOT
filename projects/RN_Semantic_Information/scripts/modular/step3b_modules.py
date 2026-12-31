"""Step 3b: the third-module affordance. Networks: mod_abc (chain A-B-C) and mod_abc_tri
(triangle: also A-C). Three-phase supply (offsets 0, 2pi/3, 4pi/3). All modules share the
decay delta = m * delta*, delta* the smallest decay at which a module alone dies under
this supply (bisection); all coupler pairs share (kap, s, tr).
Organizations (pyCOT lattice): parts A, B, C; coupled pairs AB, BC (and AC in the
triangle); the whole ABC; in the chain also the disconnected union {A, C} ("AC_join").
Stages (resumable; outputs/modular/):
  calib  step3b_calib.jsonl
  scan   step3b_scan.jsonl   periodic supply: E and V(delta) of every organization
  kw     step3b_kw.jsonl     two settings per network x four environment classes"""
from __future__ import annotations

import itertools
import sys

import numpy as np

import modsim as M
import affordance as A
from jobs import run_jobs, load

OUT = "../../outputs/modular/"
NETS = {"chain": "../../data/modular/mod_abc.txt", "tri": "../../data/modular/mod_abc_tri.txt"}
INFL = ["Ra", "Rb", "Rc"]
OFF = [0.0, 2 * np.pi / 3, 4 * np.pi / 3]
DELTAS = list(np.linspace(0, 2 * np.pi, 8, endpoint=False))
ENVS = [(0.0, 10.0), (0.05, 10.0), (0.05, 100.0), (0.1, 100.0)]
PAIRS = {"chain": ["AB", "BC"], "tri": ["AB", "BC", "AC"]}
CPL = {"AB": ("ab", "ba"), "BC": ("bc", "cb"), "AC": ("ca", "ac")}


def orgs_of(net):
    o = {"A": (["A"], ["A"]), "B": (["B"], ["B"]), "C": (["C"], ["C"])}
    for p in PAIRS[net]:
        o[p] = (list(p), list(p))
    if net == "chain":
        o["AC_join"] = (["A", "C"], ["A", "C"])
    o["ABC"] = (["A", "B", "C"], ["A", "B", "C"])
    return o


def net_of(name, delta, kap, s, tr):
    r = dict(ia=1.0, ib=1.0, ic=1.0, oa=1.0, ob=1.0, oc=1.0, ga=1.0, gb=1.0, gc=1.0, da=delta, db=delta, dc=delta)
    for p in PAIRS[name]:
        for c in CPL[p]:
            r["s" + c] = s; r["k" + c] = kap; r["t" + c] = tr
    return M.Net(NETS[name], r, dict(ia=0, ib=1, ic=2))


def dies(delta, n_cond=20):
    net = net_of("chain", delta, 1.0, 0.1, 1.0)
    env = A.sample_env2(np.random.default_rng(0), 1, [1, 1, 1], 0.95, OFF, 0.0, 10.0, (n_cond + 1) * A.P, phi=[0.0])
    X = A.initial(net, 1, ["A"], INFL)
    _, Mn, _ = M.integrate(net, X, env, 0.0, n_cond * A.P, method="bdf")
    return bool(Mn[0, net.ix["A"]] <= M.EPS)


def calib_job():
    lo, hi = 0.01, 3.0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if dies(mid) else (mid, hi)
    return dict(threshold=hi)


def calib():
    run_jobs(calib_job, [("delta*", {})], OUT + "step3b_calib.jsonl", workers=1)
    return load(OUT + "step3b_calib.jsonl")[0]["result"]["threshold"]


def scan_job(net, m, kap, s, tr, dstar):
    o = A.match_orgs(net_of(net, m * dstar, kap, s, tr), orgs_of(net), INFL, [1, 1, 1], 0.95, OFF, DELTAS)
    o["delta"] = m * dstar
    return o


def scan(dstar):
    jobs = [(f"{n}|{m}|{k}|{s}|{t}", dict(net=n, m=m, kap=k, s=s, tr=t, dstar=dstar))
            for n, m, k, s, t in itertools.product(NETS, [1.05, 1.15], [0.3, 0.5, 1.0, 2.0], [0.03, 0.1, 0.3], [1.0, 2.0])]
    run_jobs(scan_job, jobs, OUT + "step3b_scan.jsonl")


def select(n=2):
    rows = [x for x in load(OUT + "step3b_scan.jsonl") if "result" in x]
    out = {}
    for name in NETS:
        cand = []
        for x in rows:
            o = x["result"]
            if x["net"] != name or o["ABC"]["E"] < 1.0 or any(o[p]["E"] > 0 for p in ("A", "B", "C")):
                continue
            V = o["ABC"]["V"]
            if V[0] < 1.0:                  # the whole must persist under its own supply
                continue
            cand.append((V[0] - float(np.mean(V)), x))   # matching contrast V(0) - mean V
        out[name] = [x for _, x in sorted(cand, key=lambda z: -z[0])[:n]]
        # consolidation comparison: the setting where the pairs carry matching (kap .5, s .03, tr 1)
        extra = [x for x in rows if x["net"] == name and (x["m"], x["kap"], x["s"], x["tr"]) == (1.05, 0.5, 0.03, 1.0)]
        out[name] += [x for x in extra if x not in out[name]]
    return out


def kw_job(net, m, kap, s, tr, dstar, sigma, theta, N):
    nt = net_of(net, m * dstar, kap, s, tr)
    seed = A.seed_of(sigma, theta)
    env = A.sample_env2(np.random.default_rng(seed), N, [1, 1, 1], 0.95, OFF, sigma, theta, 26 * A.P)
    K = [q for q in nt.species if q.startswith("K")]
    return A.measure_orgs(nt, env, orgs_of(net), INFL, seed=seed,
                          state_swaps={"modules": ["A", "B", "C"], "couplers": K})


def kw(dstar):
    jobs = []
    for name, xs in select().items():
        for x in xs:
            for sg, th in ENVS:
                key = f"{name}|{x['m']}|{x['kap']}|{x['s']}|{x['tr']}|{sg}|{th}"
                jobs.append((key, dict(net=name, m=x["m"], kap=x["kap"], s=x["s"], tr=x["tr"], dstar=dstar,
                                       sigma=sg, theta=th, N=300 if sg == 0 else 600)))
    run_jobs(kw_job, jobs, OUT + "step3b_kw.jsonl")


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    dstar = calib()
    print("delta* =", dstar, flush=True)
    if stage in ("scan", "all"):
        scan(dstar)
    if stage in ("kw", "all"):
        print("selected:", {k: [(x["m"], x["kap"], x["s"], x["tr"]) for x in v] for k, v in select().items()}, flush=True)
        kw(dstar)
