"""Step 3a: the cue affordance (mod_cue2: mod_v1 + two cue inflows acting only
catalytically: Qa + A + B -> Qa + A + B + Ka, Qa + Kb -> Qa, and the mirror reactions for
Qb). Qa's supply peaks lam periods before the onset of a's scarcity (offset
pi/2 - 2 pi lam relative to a); Qb is in antiphase with Qa, so the mean biases of the two
cues cancel (a one-sided cue, mod_cue, drains B on average and kills the whole: see
outputs/modular/checks/step3a_v1_onesided_cue). The cues lie in the inflow closure, so
the lattice and the core of the whole are those of mod_v1.
Stages (resumable; outputs/modular/):
  scan  step3a_scan.jsonl  periodic supply: E and V(delta) of O_a, O_b, W with the cue
                           (lam, q, q2) and without it (q = q2 = 0), per (delta, coupler)
  kw    step3a_kw.jsonl    three selected settings x five environment classes x four
                           variants: cue (sigma_Q 0 and 0.5), uninformative cue (random
                           phase of Q), no cue; same supplies across variants."""
from __future__ import annotations

import itertools
import sys

import numpy as np

import modsim as M
import affordance as A
from jobs import run_jobs, load

PATH = "../../data/modular/mod_cue2.txt"
OUT = "../../outputs/modular/"
COUPLERS = {"slow": (0.2, 0.1, 1.0), "c3": (1.0, 0.03, 1.0), "c6": (0.5, 0.1, 2.0)}   # (kap, s, tr)
ORGS = {"Oa": (["A"], ["A"]), "Ob": (["B"], ["B"]), "W": (["A", "B"], ["A", "B"])}
INFL = ["Ra", "Rb", "Qa", "Qb"]
DELTAS = list(np.linspace(0, 2 * np.pi, 8, endpoint=False))
ENVS = [(0.0, 10.0), (0.05, 10.0), (0.05, 100.0), (0.1, 10.0), (0.1, 100.0)]


def net_of(delta, coupler, q, q2):
    k, s, t = COUPLERS[coupler]
    r = dict(ia=1.0, ib=1.0, iqa=1.0, iqb=1.0, oa=1.0, ob=1.0, oqa=1.0, oqb=1.0, ga=1.0, gb=1.0,
             da=delta, db=delta, sa=s, sb=s, ka=k, kb=k, ta=t, tb=t, qaa=q, qba=q, qab=q2, qbb=q2)
    return M.Net(PATH, r, dict(ia=0, ib=1, iqa=2, iqb=3))


def offsets(lam):
    return [0.0, np.pi, np.pi / 2 - 2 * np.pi * lam, 3 * np.pi / 2 - 2 * np.pi * lam]


def scan_job(delta, coupler, lam, q, q2):
    net = net_of(delta, coupler, q, q2)
    return A.match_orgs(net, ORGS, INFL, [1, 1, 1, 1], 0.95, offsets(lam), DELTAS)


def scan():
    jobs = []
    for d, c in itertools.product([0.48, 0.52, 0.56, 0.6], COUPLERS):
        jobs.append((f"{d}|{c}|none", dict(delta=d, coupler=c, lam=0.0, q=0.0, q2=0.0)))
        for lam, q, q2 in itertools.product([-0.25, -0.125, 0.0, 0.125, 0.25, 0.375, 0.5],
                                            [0.01, 0.03, 0.1, 0.3], [0.0, 0.3]):
            jobs.append((f"{d}|{c}|{lam}|{q}|{q2}", dict(delta=d, coupler=c, lam=lam, q=q, q2=q2)))
    run_jobs(scan_job, jobs, OUT + "step3a_scan.jsonl")


def select(n=3):
    rows = [x for x in load(OUT + "step3a_scan.jsonl") if "result" in x]
    base = {(x["delta"], x["coupler"]): x["result"]["W"]["E"] for x in rows if x["q"] == 0 and x["q2"] == 0}
    cand = []
    for x in rows:
        o = x["result"]
        if x["q"] == 0 and x["q2"] == 0:
            continue
        if o["W"]["E"] < 1.0 or o["Oa"]["E"] > 0 or o["Ob"]["E"] > 0:
            continue
        V = o["W"].get("V", [0.0])
        if V[0] < 1.0:                      # the whole must persist under its own supply
            continue
        gain = o["W"]["E"] - base[(x["delta"], x["coupler"])]
        cand.append((gain, V[0] - float(np.mean(V)), x))   # matching contrast V(0) - mean V
    cand.sort(key=lambda z: (-z[0], -z[1]))
    chosen, seen = [], set()
    for g, c, x in cand:
        k = (x["delta"], x["coupler"])
        if k in seen:
            continue
        seen.add(k)
        chosen.append(x)
        if len(chosen) == n:
            break
    return chosen


def kw_job(delta, coupler, lam, q, q2, variant, sigma, theta, N):
    qq, qq2, sq, rnd = (q, q2, 0.0, ()) if variant == "cue" else \
        (q, q2, 0.5, ()) if variant == "cue_noisy" else \
        (q, q2, 0.0, (2, 3)) if variant == "uninformative" else (0.0, 0.0, 0.0, ())
    net = net_of(delta, coupler, qq, qq2)
    seed = A.seed_of(sigma, theta)
    rng = np.random.default_rng(seed)
    env = A.sample_env2(rng, N, [1, 1, 1, 1], 0.95, offsets(lam), [sigma, sigma, sq, sq], theta,
                        26 * A.P, random_shift=rnd)
    return A.measure_orgs(net, env, ORGS, INFL, seed=seed, supply_swaps={"cue": [2, 3], "R": [0, 1]},
                          state_swaps={"AB": ["A", "B"], "K": ["Ka", "Kb"]})


def kw():
    jobs = []
    for x in select():
        for sg, th in ENVS:
            for v in ("cue", "cue_noisy", "uninformative", "none"):
                key = f"{x['delta']}|{x['coupler']}|{x['lam']}|{x['q']}|{x['q2']}|{v}|{sg}|{th}"
                jobs.append((key, dict(delta=x["delta"], coupler=x["coupler"], lam=x["lam"], q=x["q"], q2=x["q2"],
                                       variant=v, sigma=sg, theta=th, N=300 if sg == 0 else 600)))
    run_jobs(kw_job, jobs, OUT + "step3a_kw.jsonl")


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("scan", "all"):
        scan()
    if stage in ("kw", "all"):
        print("selected:", [(x["delta"], x["coupler"], x["lam"], x["q"], x["q2"]) for x in select()], flush=True)
        kw()
