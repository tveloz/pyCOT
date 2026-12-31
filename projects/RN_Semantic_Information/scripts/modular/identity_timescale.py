"""Identity timescale: the shortest window over which the organized system maintains itself.

For an instance that occupies its organization O through the observation window [t0, t1], the
integrated process over T = [t, t + D] is eta-self-maintaining for the organized system
Sigma(O) = O minus the inflow closure if, for every species i of Sigma(O),

    x_i(t + D) - x_i(t) >= -eta * G_i(T),

with G_i(T) the gross production of i over T (sum over reactions of the positive part of the
net change of i, times the integrated rate). eta = 0 is the exact condition of Definition 1
(net production non-negative); eta > 0 tolerates a net loss of at most a fraction eta of what
was produced. The identity timescale D_eta of the instance is the smallest D (on a grid of
0.1 time units up to 2P) for which every window of length D in [t0, t1] passes.

Settings, ensembles and supplies are those of occupancy.py (same seeds), so the instances are
the ones whose occupation ratio is reported. Output: outputs/modular/identity_timescale.jsonl.
"""
from __future__ import annotations

import sys

import numpy as np

import modsim as M
import affordance as A
from jobs import run_jobs
import occupancy as OC

OUT = "../../outputs/modular/"
P = A.P
N = 200
ETAS = [0.0, 0.01, 0.05, 0.1, 0.2]
DMAX = 2 * P
PROBE = [P / 8, P / 4, P / 2, 3 * P / 4, P]          # pass shares reported at these window lengths


def job(name, sigma, theta):
    net, kbar, off, infl, orgs = OC.setting(name)
    t0, t1 = 20 * P, 25 * P
    seed = A.seed_of(sigma, theta)
    sig = [sigma, sigma, 0.0, 0.0] if name.startswith("s3a_") else sigma
    env = A.sample_env2(np.random.default_rng(seed), N, kbar, 0.95, off, sig, theta, 26 * P)
    names = list(orgs)
    X0 = np.vstack([A.initial(net, N, orgs[o][0], infl) for o in names])
    idx = np.tile(np.arange(N), len(names))
    dt = 0.02
    n = int(round(t1 / dt))
    _, _, (ts, Ys) = M.integrate(net, X0, env, 0.0, t1, idx=idx, record=n // 5)
    step = ts[1] - ts[0]
    late = ts >= t0 - 1e-9
    ts, Ys = ts[late], Ys[late]                                    # T x runs x S
    nu, D, K, jin, cin = M._matrices(net, Ys.shape[1])
    Dpos = np.maximum(D, 0.0)                                      # R x S
    chk = OC.Checker(net)
    w = 1 << np.arange(len(net.species), dtype=np.int64)
    codes = (Ys > 1e-2).astype(np.int64) @ w                       # T x runs
    infl_ix = [net.ix[s] for s in infl]
    kD = np.arange(1, int(round(DMAX / step)) + 1)                 # window lengths in steps
    out = {}
    for k, o in enumerate(names):
        sl = slice(k * N, (k + 1) * N)
        c = codes[:, sl]
        final = c[-1]
        start_bits = sum(1 << net.ix[s] for s in orgs[o][0])
        cand = final[(final & start_bits) == start_bits]          # instances that kept the prepared species
        if len(cand) == 0:
            out[o] = dict(n_kept=0, species=[])
            continue
        vals, cnt = np.unique(cand, return_counts=True)
        target = int(vals[np.argmax(cnt)])
        keep = np.all(c == target, axis=0) & (chk.kind(target) == "org")
        sigma_ix = [i for i in range(len(net.species)) if target >> i & 1 and i not in infl_ix]
        if not sigma_ix or keep.sum() < 10:
            out[o] = dict(n_kept=int(keep.sum()), species=[net.species[i] for i in sigma_ix])
            continue
        runs = np.flatnonzero(keep) + k * N
        Y = Ys[:, runs]                                            # T x n x S
        rates = np.empty((len(ts), len(runs), len(net.terms)))
        for j, t in enumerate(ts):
            r = K[runs] * np.exp(np.log(np.maximum(Y[j], 1e-300)) @ nu)
            r[:, jin] = env.k(t, idx[runs])[:, cin]
            rates[j] = r
        g = rates @ Dpos                                           # T x n x S gross production rate
        G = np.concatenate([np.zeros((1,) + g.shape[1:]), np.cumsum(0.5 * (g[1:] + g[:-1]) * step, axis=0)])
        Xs, Gs = Y[:, :, sigma_ix], G[:, :, sigma_ix]
        Tn = len(ts)
        res = dict(n_kept=int(keep.sum()), species=[net.species[i] for i in sigma_ix])
        # worst relative balance over windows of each length: min_t min_i (net_i + eta G_i) >= 0  <=>  eta >= ratio
        need = np.full((len(kD), len(runs)), np.inf)               # smallest eta that passes every window
        share = {}
        for a, kk in enumerate(kD):
            if kk >= Tn:
                break
            net_ch = Xs[kk:] - Xs[:-kk]                            # windows x n x |Sigma|
            gross = Gs[kk:] - Gs[:-kk]
            ratio = np.where(gross > 0, -net_ch / np.maximum(gross, 1e-300), np.where(net_ch < 0, np.inf, -np.inf))
            worst = ratio.max(axis=2)                              # windows x n: eta needed by the window
            need[a] = worst.max(axis=0)
            Dlen = kk * step
            for pr in PROBE:
                if abs(Dlen - pr) < step / 2:
                    share[f"{pr / P:g}"] = {f"{e:g}": float((worst <= e).mean()) for e in ETAS}
        tau = {}
        for e in ETAS:
            ok = need <= e                                         # lengths x n
            first = np.where(ok.any(axis=0), kD[np.argmax(ok, axis=0)] * step / P, np.nan)
            tau[f"{e:g}"] = dict(min=float(np.nanmin(first)) if np.isfinite(first).any() else None,
                                 median=float(np.nanmedian(first)) if np.isfinite(first).any() else None,
                                 max=float(np.nanmax(first)) if np.isfinite(first).any() else None,
                                 undefined=float(np.isnan(first).mean()))
        res["tau_periods"] = tau
        res["pass_share"] = share
        res["eta_at_P"] = dict(median=float(np.median(need[int(round(P / step)) - 1])),
                               max=float(np.max(need[int(round(P / step)) - 1])))
        out[o] = res
    return out


def main():
    jobs = [(f"{s}|{sg}|{th}", dict(name=s, sigma=sg, theta=th)) for s in OC.SETTINGS for sg, th in OC.ENVS]
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        print(job("s1_c3", 0.0, 10.0))
        return
    run_jobs(job, jobs, OUT + "identity_timescale.jsonl")


if __name__ == "__main__":
    sys.exit(main())
