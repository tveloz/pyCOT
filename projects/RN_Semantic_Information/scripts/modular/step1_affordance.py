"""Step 1: semantic share of the affordance parts -> whole (mod_v1).

For one network and one environment class (sigma, theta), all organizations are run
from the same initial state and under the same supplies (common random numbers):
part O_a (A only), part O_b (B only) and the whole W (A and B).
  P_X      fraction of runs in which X is present at t1 = (n_cond + h) P under the
           run's own supply (presence: core species above EPS in the mean over the
           last period);
  P_X^scr  fraction of runs in which X is present at t0 and still present at t1 when
           the run continues from t0 under the supply of a partner (a random perfect
           matching among the runs with X present at t0);
  L_X = P_X - P_X^scr   the persistence lost by scrambling (= E_X dV_X);
  G_a = P_W - P_Oa      the viability gain of the affordance from part a (same for b);
  share_a = (L_W - L_Oa) / G_a   the semantic share of the gain (if G_a > 0).
For W, two state swaps localize the loss: modules (A, B) and couplers (Ka, Kb).
Output: outputs/modular/step1.jsonl (one line per job)."""
from __future__ import annotations

import sys
import zlib

import numpy as np

import modsim as M
import explore as E
from jobs import run_jobs

P = E.P
PATH = "../../data/modular/mod_v1.txt"
OUT = "../../outputs/modular/step1.jsonl"
POINTS = {                       # (delta, s, kap, tr): settings of Table 3 (slow coupling, I-VI)
    "slow1": (0.46, 0.1, 0.1, 1.0), "slow2": (0.46, 0.1, 0.2, 1.0),
    "c1": (0.46, 0.1, 1.0, 1.0), "c2": (0.50, 0.1, 0.5, 1.0), "c3": (0.44, 0.03, 1.0, 1.0),
    "c4": (0.44, 0.3, 4.0, 2.0), "c5": (0.48, 0.1, 1.0, 2.0), "c6": (0.52, 0.1, 0.5, 2.0)}
ENVS = [(0.0, 10.0)] + [(s, th) for s in (0.02, 0.05, 0.1) for th in (1.0, 10.0, 100.0)]


def present(net, Mn, core):
    return np.all(np.stack([Mn[:, net.ix[c]] > M.EPS for c in core]), axis=0)


def affordance(point, sigma, theta, N, n_cond=20, h=5, amp=0.95):
    d, s, k, t = POINTS[point]
    return measure(E.make_net(PATH, d, s, k, t), sigma, theta, N, n_cond, h, amp)


def measure(net, sigma, theta, N, n_cond=20, h=5, amp=0.95):
    ix = net.ix
    seed = zlib.crc32(f"{sigma}|{theta}".encode())          # same supplies for every point
    rng = np.random.default_rng(seed)
    t0, t1 = n_cond * P, (n_cond + h) * P
    env = M.sample_env(rng, N, [1.0, 1.0], [amp, amp], P, t1 + P, sigma, theta)
    X0 = np.zeros((N, len(net.species)))
    X0[:, ix["Ra"]] = X0[:, ix["Rb"]] = 1.0
    starts = {"Oa": ["A"], "Ob": ["B"], "W": ["A", "B"]}
    cores = {"Oa": ["A"], "Ob": ["B"], "W": ["A", "B"]}
    out = {}
    prng = np.random.default_rng(seed + 1)
    for org, sp in starts.items():
        X = X0.copy()
        for q in sp:
            X[:, ix[q]] = 2.0
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        alive0 = present(net, Mt0, cores[org])
        g = np.flatnonzero(alive0)
        r = dict(E=float(alive0.mean()), n_group=int(g.size))
        if g.size < 2:
            r.update(P=0.0, P_scr=0.0, L=0.0, L_se=0.0)
            out[org] = r
            continue
        sub = E._sub(env, g)
        Xg = Xt0[g]
        n = g.size
        partner = M.pair_partner(prng, n)
        runs = [("actual", Xg, np.arange(n)), ("env", Xg, partner)]
        if org == "W":
            for name, cols in (("AB", ["A", "B"]), ("K", ["Ka", "Kb"])):
                c = [ix[q] for q in cols]
                Xs = Xg.copy(); Xs[:, c] = Xg[partner][:, c]
                runs.append((name, Xs, np.arange(n)))
        Xall = np.vstack([x for _, x, _ in runs])
        idx = np.concatenate([i for _, _, i in runs])
        _, Mh, _ = M.integrate(net, Xall, sub, t0, t1, idx=idx)
        alive = present(net, Mh, cores[org]).reshape(len(runs), n).astype(float)
        f = {name: alive[i] for i, (name, _, _) in enumerate(runs)}
        r["P"] = float(f["actual"].sum() / N)
        r["P_scr"] = float(f["env"].sum() / N)
        r["L"] = r["P"] - r["P_scr"]
        r["L_se"] = float(np.std(f["actual"] - f["env"]) * np.sqrt(n) / N)
        r["V"] = float(f["actual"].mean())
        if org == "W":
            r["L_swap"] = {name: float((f["actual"] - f[name]).sum() / N) for name in ("AB", "K")}
            r["pairs"] = E.pair_table(f["actual"], f["env"], partner)
        out[org] = r
    W, a, b = out["W"], out["Oa"], out["Ob"]
    for p_, part in (("a", a), ("b", b)):
        G = W.get("P", 0.0) - part.get("P", 0.0)
        out[f"G_{p_}"] = G
        out[f"share_{p_}"] = (W.get("L", 0.0) - part.get("L", 0.0)) / G if G > 0.02 else None
    return out


def main():
    jobs = []
    for sg, th in ENVS:
        N = 300 if sg == 0 else 600
        for pt in POINTS:
            jobs.append((f"{pt}|{sg}|{th}", dict(point=pt, sigma=sg, theta=th, N=N)))
    run_jobs(affordance, jobs, OUT)


if __name__ == "__main__":
    sys.exit(main())
