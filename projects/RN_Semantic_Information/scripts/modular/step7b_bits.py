"""Step 7b: semantic information in bits under periodic inflow (sigma = 0).

With sigma = 0 the inflow state of an established instance is its phase phi (uniform), and
its concentration state at t0 is a function of phi. The coarse-graining phi_m keeps the
sector of phi among m equal sectors; f_m continues each instance under the inflow of another
established instance of the same sector, so the phase is shifted by Delta, whose density is
triangular on (-w, w) with w = 2 pi / m. Then I(x; phi_m(y)) = log2 m and
  dV_m = V(0) - E[V(Delta)],  Delta ~ triangular(-w, w),
computed from the phase-shift survival curve V(Delta) on n_shift shifts (linear interpolation).
S = log2 of the smallest m in {1, 2, 4, ..., 64} with dV_m <= TAU (KW semantic information for
this family of coarse-grainings). Output: outputs/modular/step7b_bits.jsonl."""
from __future__ import annotations

import sys

import numpy as np

import modsim as M
import affordance as A
import step7_affordances as S7
from jobs import run_jobs

P = 10.0
TAU = 0.02
OUT = "../../outputs/modular/step7b_bits.jsonl"
MS = [1, 2, 4, 8, 16, 32, 64]


def loss_m(V, m):
    ns = len(V)
    d = np.linspace(0, 2 * np.pi, ns, endpoint=False)
    w = 2 * np.pi / m
    u = np.linspace(-w, w, 2001)
    dens = np.maximum(0.0, 1 - np.abs(u) / w)
    Vu = np.interp(np.mod(u, 2 * np.pi), np.append(d, 2 * np.pi), np.append(V, V[0]))
    return float(V[0] - np.sum(dens * Vu) / np.sum(dens))


def job(kind, name, n0=64, n_max=48, n_shift=64, n_cond=20, h=5):
    net, infl, kbar, amp, offs, orgs = S7.setting(kind, name)
    t0, t1 = n_cond * P, (n_cond + h) * P
    rng = np.random.default_rng(7)
    env = A.sample_env2(rng, n0, kbar, amp, offs, 0.0, 10.0, t1 + P)
    out = {}
    for org, (start, core, _) in orgs.items():
        X = A.initial(net, n0, start, infl)
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        g = np.flatnonzero(A.present(net, Mt0, core))[:n_max]
        if g.size < 8:
            continue
        n = g.size
        sh = np.linspace(0, 2 * np.pi, n_shift, endpoint=False)
        Xs = np.vstack([Xt0[g]] * n_shift)
        PH = np.concatenate([env.phase[g] + d for d in sh])
        e = A.Env2(env.kbar, env.amp, PH, np.zeros((env.logf.shape[0], Xs.shape[0], PH.shape[1])), P, env.dt_f)
        _, Ms, _ = M.integrate(net, Xs, e, t0, t1)
        V = A.present(net, Ms, core).reshape(n_shift, n).mean(axis=1)
        losses = {m: loss_m(V, m) for m in MS}
        ok = [m for m in MS if losses[m] <= TAU]
        out[org] = dict(n=int(n), V_shift=V.tolist(), dV=float(V[0] - V.mean()),
                        loss_m={str(m): v for m, v in losses.items()},
                        S_bits=float(np.log2(ok[0])) if ok else None)
    return out


if __name__ == "__main__":
    jobs = [(f"{k}|{nm}", dict(kind=k, name=nm)) for k, nm in S7.JOBS]
    run_jobs(job, jobs, OUT, workers=6)
