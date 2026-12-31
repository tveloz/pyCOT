"""Check of the identity I(x; chi_m(y)) = log2 m used for the semantic information in bits.

Under periodic inflow (sigma = 0) the inflow state of an established instance is its phase phi.
The identity H(chi_m) - H(chi_m | x) = log2 m needs two facts on the established instances G_O:

  (1) uniformity: phi is uniform on G_O, so that the m sectors are equally likely, H(chi_m) = log2 m;
  (2) separation: the concentration state x = (x_i(t0))_{i in Sigma(O)} determines the sector of phi,
      H(chi_m | x) = 0.

For every setting and organization of step7b_bits.py (same kinetics, t0 = 20 P, same preparation)
the instances are run on a grid of N_GRID equally spaced phases. Reported:

  - est_share: share of the grid that is established; est_by_sector: share per sector for m = 8;
  - H_m: entropy (bits) of the sector among established instances, for m = 2 .. 64 (log2 m if (1));
  - sep: min distance (log concentrations over Sigma(O)) between states whose phases are at least
    one sector of m = 64 apart, divided by the median distance between neighbouring grid points;
    a value well above 0 means the state map is one-to-one at that resolution;
  - nn_adjacent: share of established grid points whose nearest other state is a neighbouring grid
    point; with sep > 0 and nn_adjacent = 1 the state recovers the phase to the grid resolution 1/N_GRID.
Output: outputs/modular/phase_info.jsonl."""
from __future__ import annotations

import sys

import numpy as np

import modsim as M
import affordance as A
import step7_affordances as S7
from jobs import run_jobs

P = 10.0
N_GRID = 256
MS = [2, 4, 8, 16, 32, 64]
OUT = "../../outputs/modular/phase_info.jsonl"


def inflow_closure(net):
    """Species produced from the inflow alone (closure of the empty set)."""
    X = set()
    lhs = [frozenset(i for i, _ in l) for _, l, _, _ in net.terms]
    prod = [set(np.flatnonzero(np.asarray(d) > 0)) for _, _, d, _ in net.terms]
    changed = True
    while changed:
        changed = False
        for l, p in zip(lhs, prod):
            if l <= X and not p <= X:
                X |= p
                changed = True
    return X


def entropy(labels, m):
    c = np.bincount(labels, minlength=m).astype(float)
    q = c[c > 0] / c.sum()
    return float(-(q * np.log2(q)).sum())


def job(kind, name, n_cond=20):
    net, infl, kbar, amp, offs, orgs = S7.setting(kind, name)
    t0 = n_cond * P
    phi = np.linspace(0, 2 * np.pi, N_GRID, endpoint=False)
    env = A.sample_env2(np.random.default_rng(7), N_GRID, kbar, amp, offs, 0.0, 10.0, t0 + P, phi=phi)
    e0 = inflow_closure(net)
    out = {}
    for org, (start, core, _) in orgs.items():
        X = A.initial(net, N_GRID, start, infl)
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        est = A.present(net, Mt0, core)
        g = np.flatnonzero(est)
        r = dict(n_grid=N_GRID, est_share=float(est.mean()))
        sec8 = (np.arange(N_GRID) * 8) // N_GRID
        r["est_by_sector"] = [float(est[sec8 == s].mean()) for s in range(8)]
        if g.size < 8:
            out[org] = r
            continue
        sig = [i for i in range(len(net.species)) if i not in e0 and np.all(Mt0[g, i] > M.EPS)]
        r["sigma"] = [net.species[i] for i in sig]
        Z = np.log(np.maximum(Xt0[np.ix_(g, sig)], 1e-300))
        Dm = np.sqrt(((Z[:, None, :] - Z[None, :, :]) ** 2).sum(axis=2))
        k = g                                                   # grid indices of established points
        dk = np.abs(k[:, None] - k[None, :])
        dk = np.minimum(dk, N_GRID - dk)                        # circular grid distance
        step = np.median(Dm[dk == 1]) if (dk == 1).any() else np.nan
        far = dk >= N_GRID // 64
        r["sep"] = float(Dm[far].min() / step) if far.any() and step > 0 else None
        r["step_dist"] = float(step)
        np.fill_diagonal(Dm, np.inf)
        nn = np.argmin(Dm, axis=1)
        r["nn_adjacent"] = float((dk[np.arange(len(k)), nn] == 1).mean())
        r["H_m"] = {str(m): entropy((k * m) // N_GRID, m) for m in MS}
        out[org] = r
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        print(job("mod1", "slow1"))
        sys.exit()
    jobs = [(f"{k}|{nm}", dict(kind=k, name=nm)) for k, nm in S7.JOBS]
    run_jobs(job, jobs, OUT, workers=6)
