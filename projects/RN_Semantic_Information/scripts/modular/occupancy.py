"""Occupancy check: do the trajectories spend their time in organizations?

At every recorded time point (every 0.1 time units) the abstraction of a run is the set
of species above EPS. The set is tested for closure (no reaction supported by it
produces a species outside it) and for self-maintenance (an LP: a flux v >= 1 on every
reaction supported by the set with S_X v >= 0 on its species). The time share spent in
organizations is reported for the whole run [0, t1] and for the measurement window
[t0, t1], t0 = 20 P, t1 = 25 P, with the instantaneous abstraction and with the
abstraction of the mean over each period (the one the fates use), at EPS = 1e-2 and
1e-3. Every organization of the lattice is used as a starting state, under the same
supplies; the fate of a run is the abstraction of its mean over the last period.

Settings: the ones measured in Steps 1, 2, 3a (cue variant) and 3b, under sigma = 0
and sigma = 0.05, theta = 100. Output: outputs/modular/occupancy.jsonl."""
from __future__ import annotations

import sys
from collections import Counter
from functools import lru_cache

import numpy as np
from scipy.optimize import linprog

import modsim as M
import explore as E
import affordance as A
import step1_affordance as S1
import step3a_cue as S3a
import step3b_modules as S3b
from jobs import run_jobs, load

OUT = "../../outputs/modular/"
P = A.P
N = 200
ENVS = [(0.0, 10.0), (0.05, 100.0)]
EPSS = [1e-2, 1e-3]
V1 = "../../data/modular/mod_v1.txt"
ORG2 = {"Oa": (["A"], ["A"]), "Ob": (["B"], ["B"]), "W": (["A", "B"], ["A", "B"])}


def _cal2():
    return {row["key"]: row["result"]["threshold"] for row in load(OUT + "step2_calib.jsonl")}


def setting(name):
    """-> net, kbar, offsets, inflow species, organizations {name: (start, core)}."""
    if name.startswith("s1_"):
        d, s, k, t = S1.POINTS[name[3:]]
        return E.make_net(V1, d, s, k, t), [1, 1], [0.0, np.pi], ["Ra", "Rb"], ORG2
    if name.startswith("s2_"):
        r, da, k, s, t = (float(x) for x in name[3:].split("_"))
        cal = _cal2()
        db = cal[f"b|{r}"] * da / cal["a|1.0"]
        return E.make_net(V1, da, s, k, t, extra=dict(gb=r, db=db)), [1, 1], [0.0, np.pi], ["Ra", "Rb"], ORG2
    if name.startswith("s3a_"):
        d, c, lam, q, q2 = name[4:].split("_")
        return (S3a.net_of(float(d), c, float(q), float(q2)), [1, 1, 1, 1], S3a.offsets(float(lam)),
                S3a.INFL, S3a.ORGS)
    if name.startswith("s3b_"):
        net, m, k, s, t = name[4:].split("_")
        dstar = load(OUT + "step3b_calib.jsonl")[0]["result"]["threshold"]
        return (S3b.net_of(net, float(m) * dstar, float(k), float(s), float(t)), [1, 1, 1], S3b.OFF,
                S3b.INFL, S3b.orgs_of(net))
    raise KeyError(name)


SETTINGS = ["s1_slow1", "s1_c3", "s1_c6",
            "s2_0.25_0.44_4.0_0.3_2.0", "s2_2.0_0.44_2.0_0.3_0.5",
            "s3a_0.56_c6_-0.25_0.3_0.3", "s3a_0.56_slow_-0.25_0.3_0.3", "s3a_0.6_c6_0.5_0.3_0.0",
            "s3b_chain_1.05_0.5_0.03_1.0", "s3b_chain_1.05_1.0_0.1_2.0",
            "s3b_tri_1.05_0.5_0.03_1.0", "s3b_tri_1.05_2.0_0.1_2.0"]


class Checker:
    def __init__(self, net):
        self.net = net
        S = len(net.species)
        self.lhs = [frozenset(i for i, _ in lhs) for _, lhs, _, _ in net.terms]
        self.d = np.array([d for _, _, d, _ in net.terms])            # R x S
        self.prod = [frozenset(np.flatnonzero(d > 0)) for d in self.d]
        self.S = S

    @lru_cache(maxsize=None)
    def kind(self, code):
        """'org', 'not closed' or 'not self-maintaining' for the species set with bitmask code."""
        X = frozenset(i for i in range(self.S) if code >> i & 1)
        R = [j for j, l in enumerate(self.lhs) if l <= X]
        if any(not self.prod[j] <= X for j in R):
            return "not closed"
        if not R:
            return "org"
        xs = sorted(X)
        Ssub = self.d[np.ix_(R, xs)].T                                 # |X| x |R|
        res = linprog(np.zeros(len(R)), A_ub=-Ssub, b_ub=np.zeros(len(xs)), bounds=[(1, None)] * len(R),
                      method="highs")
        return "org" if res.status == 0 else "not self-maintaining"

    def label(self, code, infl):
        sp = [s for i, s in enumerate(self.net.species) if code >> i & 1 and s not in infl]
        return "{" + ",".join(sp) + "}"


def job(name, sigma, theta):
    net, kbar, off, infl, orgs = setting(name)
    t0, t1 = 20 * P, 25 * P
    seed = A.seed_of(sigma, theta)
    sig = [sigma, sigma, 0.0, 0.0] if name.startswith("s3a_") else sigma   # cue noise-free, as in step3a_kw
    env = A.sample_env2(np.random.default_rng(seed), N, kbar, 0.95, off, sig, theta, 26 * P)
    names = list(orgs)
    X0 = np.vstack([A.initial(net, N, orgs[o][0], infl) for o in names])
    idx = np.tile(np.arange(N), len(names))
    dt = 0.02
    n = int(round(t1 / dt))
    _, _, (ts, Ys) = M.integrate(net, X0, env, 0.0, t1, idx=idx, record=n // 5)
    chk = Checker(net)
    w = 1 << np.arange(len(net.species), dtype=np.int64)
    per = int(round(P / (ts[1] - ts[0])))
    late = ts > t0
    out = {}
    for eps in EPSS:
        codes = (Ys > eps).astype(np.int64) @ w                         # T x (orgs*N)
        uc = np.unique(codes)
        isorg = {int(c): chk.kind(int(c)) == "org" for c in uc}
        org_mask = np.vectorize(isorg.get)(codes)
        T = (len(ts) // per) * per                                       # per-period means
        Mp = Ys[len(ts) - T:].reshape(T // per, per, *Ys.shape[1:]).mean(axis=1)
        pcodes = (Mp > eps).astype(np.int64) @ w
        pmask = np.vectorize(lambda c: chk.kind(int(c)) == "org")(pcodes)
        fate = pcodes[-1]
        r = {}
        for k, o in enumerate(names):
            sl = slice(k * N, (k + 1) * N)
            fz = Counter(chk.label(int(c), infl) for c in fate[sl])
            per_run = org_mask[late][:, sl].mean(axis=0)                  # time share per run (window)
            alive = np.array([chk.label(int(c), infl) != "{}" for c in fate[sl]])
            cnt = Counter()
            for c in codes[late][:, sl].ravel():
                cnt[int(c)] += 1
            tot = sum(cnt.values())
            top = [(chk.label(c, infl), chk.kind(c), round(v / tot, 4)) for c, v in cnt.most_common(6)]
            r[o] = dict(t_org_all=float(org_mask[:, sl].mean()), t_org_late=float(org_mask[late][:, sl].mean()),
                        p_org_all=float(pmask[:, sl].mean()), p_org_late=float(pmask[-(5):, sl].mean()),
                        t_org_late_nonempty=float(per_run[alive].mean()) if alive.any() else None,
                        runs_ge90=float((per_run >= 0.9).mean()),
                        fates={k2: v / N for k2, v in fz.items()}, top_late=top)
        out[f"{eps:g}"] = r
    return out


def main():
    # s3a rows keyed "|cue0" have noise-free cues (as step3a_kw); the earlier s3a rows had noisy cues
    jobs = [(f"{s}|{sg}|{th}" + ("|cue0" if s.startswith("s3a_") else ""), dict(name=s, sigma=sg, theta=th))
            for s in SETTINGS for sg, th in ENVS]
    run_jobs(job, jobs, OUT + "occupancy.jsonl")


if __name__ == "__main__":
    sys.exit(main())
