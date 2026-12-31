"""Step 2: different time scales of the two modules (mod_v1).

Module b is given growth constant gb = r (module a: g = 1). Its decay db is retuned
so that part b alone dies with the same relative margin as part a:
  db(r) = db*(r) * delta_a / da*,
where x* is the smallest decay at which the part alone dies under the periodic supply
(bisection; one phase suffices because all phases are equivalent when sigma = 0).
Stages (resumable; outputs in outputs/modular/):
  calib  step2_calib.jsonl     thresholds da*, db*(r)
  scan   step2_scan.jsonl      matching function V(delta) per (r, delta_a, kap, s, tr)
  kw     step2_kw.jsonl        Step 1 measure (affordance share, swaps) for the two best
                               settings per r under five environment classes"""
from __future__ import annotations

import itertools
import json
import sys

import numpy as np

import modsim as M
import explore as E
import step1_affordance as S1
from jobs import run_jobs, load, done_keys

PATH = "../../data/modular/mod_v1.txt"
OUT = "../../outputs/modular/"
RS = [0.25, 0.5, 1.0, 2.0, 4.0]
DELTAS = list(np.linspace(0, 2 * np.pi, 8, endpoint=False))


def part_dies(which, r, dec, n_cond=20):
    extra = dict(gb=r, db=dec) if which == "b" else {}
    net = E.make_net(PATH, dec if which == "a" else 0.46, 0.1, 1.0, 1.0, extra=extra)
    rng = np.random.default_rng(0)
    env = M.sample_env(rng, 1, [1.0, 1.0], [0.95, 0.95], E.P, (n_cond + 1) * E.P, 0.0, 10.0)
    X = np.zeros((1, len(net.species))); X[:, net.ix["Ra"]] = X[:, net.ix["Rb"]] = 1.0
    X[:, net.ix["A" if which == "a" else "B"]] = 2.0
    _, Mn, _ = M.integrate(net, X, env, 0.0, n_cond * E.P, method="bdf")   # stiff at small decay
    return bool(Mn[0, net.ix["A" if which == "a" else "B"]] <= M.EPS)


def threshold(which, r):
    lo, hi = 0.1 * min(1.0, r), 3.0 * max(1.0, r)   # alive at lo, dead at hi
    assert not part_dies(which, r, lo) and part_dies(which, r, hi)
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if part_dies(which, r, mid):
            hi = mid
        else:
            lo = mid
    return hi


def calib_job(which, r):
    return dict(threshold=threshold(which, r))


def calib():
    jobs = [("a|1.0", dict(which="a", r=1.0))] + [(f"b|{r}", dict(which="b", r=r)) for r in RS]
    run_jobs(calib_job, jobs, OUT + "step2_calib.jsonl")
    c = {row["key"]: row["result"]["threshold"] for row in load(OUT + "step2_calib.jsonl")}
    return c


def make(r, da, k, s, t, cal):
    db = cal[f"b|{r}"] * da / cal["a|1.0"]
    return E.make_net(PATH, da, s, k, t, extra=dict(gb=r, db=db)), db


def scan_job(r, da, kap, s, tr, cal):
    net, db = make(r, da, kap, s, tr, cal)
    o = E.match_function(net, DELTAS, n_phase=16)
    if "V" in o:
        o["contrast"] = 1 - float(np.mean(list(o["V"].values())))
    o["db"] = db
    return o


def scan(cal):
    grid = itertools.product(RS, [0.44, 0.48], [0.3, 0.5, 1.0, 2.0, 4.0], [0.03, 0.1, 0.3], [0.5, 1.0, 2.0])
    jobs = [(f"{r}|{da}|{k}|{s}|{t}", dict(r=r, da=da, kap=k, s=s, tr=t, cal=cal)) for r, da, k, s, t in grid]
    run_jobs(scan_job, jobs, OUT + "step2_scan.jsonl")


def kw_job(r, da, kap, s, tr, cal, sigma, theta, N):
    net, db = make(r, da, kap, s, tr, cal)
    o = S1.measure(net, sigma, theta, N)
    o["db"] = db
    return o


def kw(cal):
    rows = [x for x in load(OUT + "step2_scan.jsonl") if "result" in x]
    best = {}
    for x in rows:
        o = x["result"]
        if o.get("established") == 1.0 and o.get("part_a") == 0 and o.get("part_b") == 0 and "V" in o:
            V = list(o["V"].values())
            if V[0] < 1.0:                  # the whole must persist under its own supply
                continue
            best.setdefault(x["r"], []).append((V[0] - float(np.mean(V)), x))   # matching contrast
    jobs = []
    for r in RS:
        for c, x in sorted(best.get(r, []), key=lambda z: -z[0])[:2]:
            for sg, th in [(0.0, 10.0), (0.05, 10.0), (0.05, 100.0), (0.1, 10.0), (0.1, 100.0)]:
                key = f"{r}|{x['da']}|{x['kap']}|{x['s']}|{x['tr']}|{sg}|{th}"
                jobs.append((key, dict(r=r, da=x["da"], kap=x["kap"], s=x["s"], tr=x["tr"], cal=cal,
                                       sigma=sg, theta=th, N=300 if sg == 0 else 600)))
    run_jobs(kw_job, jobs, OUT + "step2_kw.jsonl")


def main():
    cal = calib()
    print("thresholds:", cal, flush=True)
    scan(cal)
    kw(cal)


if __name__ == "__main__":
    sys.exit(main())
