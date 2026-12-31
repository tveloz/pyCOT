"""General tools for affordance experiments on modular chemistries.

Environment (per inflow c): k_c(t) = kbar_c exp(sigma_c xi_c(t)) (1 + amp_c cos(w t - phi - off_c)),
with one common random phase phi per run, fixed offsets off_c (alternation, rotation,
cue lead), independent unit OU processes xi_c (correlation time theta periods; grid
P/10, linear interpolation), and optionally inflows whose phase is drawn at random per
run ("uninformative": present, but uncorrelated with the other supplies).

idx in Env.k may be 1-D (runs take the whole supply of run idx[i]) or 2-D (n x C:
inflow c of run i is supplied as in run idx[i, c]); the latter swaps single supplies.

measure_orgs runs every organization of a lattice from the same initial state under the
same supplies (common random numbers) and returns, per organization X:
  E      fraction of runs with the core of X present at t0,
  P      fraction with the core present at t1 under the own supply,
  P_scr  fraction present at t0 and at t1 when continued under a partner's supply,
  L      P - P_scr, with its standard error, and the losses of extra interventions
         (single-inflow supply swaps, state swaps of species sets), and the pair table.
"""
from __future__ import annotations

import zlib
from dataclasses import dataclass

import numpy as np

import modsim as M
import explore as E

P = E.P


@dataclass
class Env2:
    kbar: np.ndarray        # C
    amp: np.ndarray         # C
    phase: np.ndarray       # N x C (phi + off_c, or random)
    logf: np.ndarray        # G x N x C
    P: float
    dt_f: float

    def k(self, t, idx=None):
        u = t / self.dt_f
        i = min(int(u), self.logf.shape[0] - 2)
        f = u - i
        if idx is None:
            ph, a, b = self.phase, self.logf[i], self.logf[i + 1]
        else:
            idx = np.asarray(idx)
            if idx.ndim == 1:
                ph, a, b = self.phase[idx], self.logf[i, idx], self.logf[i + 1, idx]
            else:
                cols = np.arange(self.phase.shape[1])[None, :]
                ph, a, b = self.phase[idx, cols], self.logf[i, idx, cols], self.logf[i + 1, idx, cols]
        return self.kbar * np.exp(a * (1 - f) + b * f) * (1.0 + self.amp * np.cos(2 * np.pi * t / self.P - ph))

    def sub(self, g):
        return Env2(self.kbar, self.amp, self.phase[g], self.logf[:, g], self.P, self.dt_f)


def sample_env2(rng, N, kbar, amp, offsets, sigma, theta, t_total, random_phase=(), phi=None, random_shift=(),
                common=()):
    """common: pairs (a, b); inflow b gets the OU path of inflow a (drawn as usual, then
    copied, so the random numbers of the other inflows are unchanged)."""
    C = len(kbar)
    phi = rng.uniform(0, 2 * np.pi, N) if phi is None else np.asarray(phi, float)
    phase = phi[:, None] + np.asarray(offsets, float)[None, :]
    dt_f = P / 10
    G = int(np.ceil(t_total / dt_f)) + 2
    sig = np.broadcast_to(np.asarray(sigma, float), (C,))
    xi = np.empty((G, N, C))
    xi[0] = rng.standard_normal((N, C))
    rho = np.exp(-dt_f / (theta * P))
    for g in range(1, G):
        xi[g] = rho * xi[g - 1] + np.sqrt(1 - rho ** 2) * rng.standard_normal((N, C))
    for a, b in common:
        xi[:, :, b] = xi[:, :, a]
    prng = np.random.default_rng(rng.integers(1 << 62))   # drawn after xi: common random numbers kept
    for c in random_phase:
        phase[:, c] = prng.uniform(0, 2 * np.pi, N)
    if len(random_shift):                                  # common random shift: offsets kept
        sh = prng.uniform(0, 2 * np.pi, N)
        for c in random_shift:
            phase[:, c] += sh
    return Env2(np.asarray(kbar, float), np.broadcast_to(np.asarray(amp, float), (C,)).copy(), phase,
                sig[None, None, :] * xi, P, dt_f)


def present(net, Mn, core):
    return np.all(np.stack([Mn[:, net.ix[c]] > M.EPS for c in core]), axis=0)


def initial(net, N, start, inflow_species):
    X = np.zeros((N, len(net.species)))
    for q in inflow_species:
        X[:, net.ix[q]] = 1.0
    for q in start:
        X[:, net.ix[q]] = 2.0
    return X


def measure_orgs(net, env, orgs, inflow_species, n_cond=20, h=5, seed=0, supply_swaps=None, state_swaps=None):
    """orgs: {name: (start species, core species)}; supply_swaps: {name: [inflow columns]}
    (only those supplies come from the partner); state_swaps: {name: [species]}."""
    N = env.phase.shape[0]
    C = env.phase.shape[1]
    t0, t1 = n_cond * P, (n_cond + h) * P
    prng = np.random.default_rng(seed + 1)
    out = {}
    for org, (start, core) in orgs.items():
        X = initial(net, N, start, inflow_species)
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        alive0 = present(net, Mt0, core)
        g = np.flatnonzero(alive0)
        r = dict(E=float(alive0.mean()), n_group=int(g.size))
        if g.size < 2:
            r.update(P=0.0, P_scr=0.0, L=0.0, L_se=0.0)
            out[org] = r
            continue
        sub = env.sub(g)
        Xg = Xt0[g]
        n = g.size
        partner = M.pair_partner(prng, n)
        own = np.arange(n)
        runs = [("actual", Xg, own), ("env", Xg, partner)]
        for name, cols in (supply_swaps or {}).items():
            I = np.repeat(own[:, None], C, axis=1)
            I[:, cols] = partner[:, None]
            runs.append((name, Xg, I))
        for name, sp in (state_swaps or {}).items():
            sp = [q for q in sp if q in net.ix]
            if not sp:
                continue
            cidx = [net.ix[q] for q in sp]
            Xs = Xg.copy(); Xs[:, cidx] = Xg[partner][:, cidx]
            runs.append((name, Xs, own))
        Xall = np.vstack([x for _, x, _ in runs])
        I2 = np.vstack([(i[:, None] * np.ones((1, C), int)) if i.ndim == 1 else i for _, _, i in runs])
        _, Mh, _ = M.integrate(net, Xall, sub, t0, t1, idx=I2)
        alive = present(net, Mh, core).reshape(len(runs), n).astype(float)
        f = {name: alive[i] for i, (name, _, _) in enumerate(runs)}
        r["P"] = float(f["actual"].sum() / N)
        r["P_scr"] = float(f["env"].sum() / N)
        r["L"] = r["P"] - r["P_scr"]
        r["L_se"] = float(np.std(f["actual"] - f["env"]) * np.sqrt(n) / N)
        r["V"] = float(f["actual"].mean())
        r["L_extra"] = {name: float((f["actual"] - f[name]).sum() / N) for name, _, _ in runs[2:]}
        r["pairs"] = E.pair_table(f["actual"], f["env"], partner)
        out[org] = r
    return out


def match_orgs(net, orgs, inflow_species, kbar, amp, offsets, deltas, n_phase=16, n_cond=20, h=5,
               random_phase=()):
    """Periodic supply (sigma = 0): for each organization, the runs on a grid of phases
    are conditioned for n_cond periods; each established state then receives the whole
    supply shifted by delta (all inflows). Returns per organization: E and V(delta)."""
    t0, t1 = n_cond * P, (n_cond + h) * P
    phi = np.linspace(0, 2 * np.pi, n_phase, endpoint=False)
    rng = np.random.default_rng(0)
    env = sample_env2(rng, n_phase, kbar, amp, offsets, 0.0, 10.0, t1 + P, random_phase, phi=phi)
    out = {}
    for org, (start, core) in orgs.items():
        X = initial(net, n_phase, start, inflow_species)
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        ok = np.flatnonzero(present(net, Mt0, core))
        r = dict(E=ok.size / n_phase)
        if ok.size:
            nd = len(deltas)
            Xs = np.vstack([Xt0[ok]] * nd)
            ph = np.concatenate([env.phase[ok] + d for d in deltas])
            sh = Env2(env.kbar, env.amp, ph, np.zeros((env.logf.shape[0], Xs.shape[0], env.phase.shape[1])), P, env.dt_f)
            _, Mh, _ = M.integrate(net, Xs, sh, t0, t1)
            Fh = present(net, Mh, core).reshape(nd, ok.size)
            r["V"] = [float(v) for v in Fh.mean(axis=1)]
            r["contrast"] = 1 - float(np.mean(r["V"]))
        out[org] = r
    return out


def seed_of(*parts):
    return zlib.crc32("|".join(str(p) for p in parts).encode())
