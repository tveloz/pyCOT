"""Ensemble experiment on a modular chemistry (see modsim.py for the protocol).

experiment() returns, for one parameter set: establishment of the whole after the
conditioning, viability of the parts alone, viability V of the whole over the
horizon under the actual supply and under each intervention, the losses dV, and
the reciprocal-pair decomposition of the loss under environment scrambling:
  d_ij = f_ii + f_jj - f_ij - f_ji  (f_xy: fate of state x under supply y)
  matching pairs:        each state does better under its own supply,
  complementarity pairs: d_ij > 0 but one state (or supply) is better in both.
"""
from __future__ import annotations

import numpy as np

import modsim as M

P = 10.0


def make_net(path, delta, s, kap, tr, g=1.0, extra=None):
    r = dict(ia=1.0, ib=1.0, oa=1.0, ob=1.0, ga=g, gb=g, da=delta, db=delta,
             sa=s, sb=s, ka=kap, kb=kap, ta=tr, tb=tr)
    r.update(extra or {})
    return M.Net(path, r, dict(ia=0, ib=1))


def fates(net, Mn):
    ix = net.ix
    a = Mn[:, ix["A"]] > M.EPS
    b = Mn[:, ix["B"]] > M.EPS
    return np.where(a & b, "W", np.where(a, "Oa", np.where(b, "Ob", "empty")))


def experiment(net, sigma=0.5, theta=10.0, N=400, n_cond=20, h=5, amp=0.95, seed=0,
               antiphase=True, interventions=("env", "coupler", "module"), subsets=None):
    rng = np.random.default_rng(seed)
    ix = net.ix
    t0, t1 = n_cond * P, (n_cond + h) * P
    env = M.sample_env(rng, N, [1.0, 1.0], [amp, amp], P, t1 + P, sigma, theta, antiphase)
    S = len(net.species)
    X0 = np.zeros((N, S))
    X0[:, ix["Ra"]] = X0[:, ix["Rb"]] = 1.0
    X0[:, ix["A"]] = X0[:, ix["B"]] = 2.0
    # parts alone (same supplies): A only / B only
    Xa = X0.copy(); Xa[:, ix["B"]] = 0.0
    Xb = X0.copy(); Xb[:, ix["A"]] = 0.0
    out = {}
    _, Ma, _ = M.integrate(net, np.vstack([Xa, Xb]), _stack(env), 0.0, t0)
    fa = fates(net, Ma)
    out["part_a_alive"] = float(np.mean(fa[:N] == "Oa"))
    out["part_b_alive"] = float(np.mean(fa[N:] == "Ob"))
    # the whole
    Xt0, Mt0, _ = M.integrate(net, X0, env, 0.0, t0)
    grp = np.flatnonzero(fates(net, Mt0) == "W")
    out["established"] = grp.size / N
    if grp.size < 20:
        return out
    Xg = Xt0[grp]
    sub = _sub(env, grp)
    n = grp.size
    partner = M.pair_partner(rng, n)
    runs = {"actual": (Xg, None)}
    if "env" in interventions:
        runs["env"] = (Xg, partner)
    if "coupler" in interventions:
        X = Xg.copy(); X[:, [ix["Ka"], ix["Kb"]]] = Xg[partner][:, [ix["Ka"], ix["Kb"]]]
        runs["coupler"] = (X, None)
    if "module" in interventions:
        X = Xg.copy(); X[:, [ix["A"], ix["B"]]] = Xg[partner][:, [ix["A"], ix["B"]]]
        runs["module"] = (X, None)
    for name, sp in (subsets or {}).items():       # swap of the concentrations of a species set
        cols = [ix[q] for q in sp]
        X = Xg.copy(); X[:, cols] = Xg[partner][:, cols]
        runs[name] = (X, None)
    keys = list(runs)
    Xall = np.vstack([runs[k][0] for k in keys])
    idx = np.concatenate([np.arange(n) if runs[k][1] is None else runs[k][1] for k in keys])
    _, Mh, _ = M.integrate(net, Xall, sub, t0, t1, idx=idx)
    F = fates(net, Mh)
    f = {k: (F[i * n:(i + 1) * n] == "W").astype(float) for i, k in enumerate(keys)}
    out["n_group"] = n
    out["V"] = float(f["actual"].mean())
    out["dV"] = {k: float(f["actual"].mean() - f[k].mean()) for k in keys if k != "actual"}
    out["se"] = {k: float(np.std(f["actual"] - f[k]) / np.sqrt(n)) for k in keys if k != "actual"}
    out["falls"] = {k: dict(zip(*np.unique(F[i * n:(i + 1) * n], return_counts=True))) for i, k in enumerate(keys)}
    if "env" in interventions:
        out["pairs"] = pair_table(f["actual"], f["env"], partner)
    # syntactic correlation between the coupler balance and the supply phase at t0
    lk = np.log((Xg[:, ix["Ka"]] + 1e-12) / (Xg[:, ix["Kb"]] + 1e-12))
    ph = (2 * np.pi * t0 / P - sub.phase[:, 0]) % (2 * np.pi)
    out["corr_coupler_phase"] = (float(np.corrcoef(lk, np.cos(ph))[0, 1]), float(np.corrcoef(lk, np.sin(ph))[0, 1]))
    out["_raw"] = dict(f=f, partner=partner, lk=lk, ph=ph, Xg=Xg)
    return out


def pair_table(fa, fe, partner):
    """fa: actual fates; fe: fates under the partner's supply. For each pair (i,j):
    own = f_ii + f_jj, swapped = f_ij + f_ji."""
    seen, match, compl, neg, zero = set(), 0, 0, 0, 0
    allv = alll = sdec = idec = anti = other = 0
    for i, j in enumerate(partner):
        if i == j or (j, i) in seen:
            continue
        seen.add((i, j))
        fii, fjj, fij, fji = fa[i], fa[j], fe[i], fe[j]
        d = fii + fjj - fij - fji
        if d > 0:
            if fii > fij and fjj > fji:
                match += 1
            else:
                compl += 1
        elif d < 0:
            neg += 1
            if fii < fij and fjj < fji:
                anti += 1                      # each state does better under the other inflow
        else:
            zero += 1
            if fii == fjj == fij == fji:
                if fii: allv += 1
                else: alll += 1
            elif fii == fij and fjj == fji:
                sdec += 1                      # outcome follows the state, whatever the inflow
            elif fii == fji and fjj == fij:
                idec += 1                      # outcome follows the inflow, whatever the state
            else:
                other += 1
    return dict(matching=match, complementarity=compl, negative=neg, neutral=zero, pairs=len(seen),
                all_viable=allv, all_lost=alll, state_decided=sdec, inflow_decided=idec, anti_crossover=anti,
                neutral_other=other)


def _stack(env):
    return M.Env(env.kbar, env.amp, np.vstack([env.phase, env.phase]),
                 np.concatenate([env.logf, env.logf], axis=1), env.P, env.dt_f)


def _sub(env, idx):
    return M.Env(env.kbar, env.amp, env.phase[idx], env.logf[:, idx], env.P, env.dt_f)


def show(tag, o):
    s = f"{tag}: parts alive a={o['part_a_alive']:.2f} b={o['part_b_alive']:.2f}; whole established {o['established']:.2f}"
    if "V" in o:
        s += f"; n={o['n_group']} V={o['V']:.2f}"
        for k, v in o["dV"].items():
            s += f" | dV_{k}={v:+.3f}±{o['se'][k]:.3f}"
        if "pairs" in o:
            p = o["pairs"]
            s += f" | pairs match {p['matching']} compl {p['complementarity']} neg {p['negative']} of {p['pairs']}"
        s += f" | r(lnKa/Kb, cos/sin phase)=({o['corr_coupler_phase'][0]:+.2f},{o['corr_coupler_phase'][1]:+.2f})"
    print(s, flush=True)


def match_function(net, deltas, n_phase=24, n_cond=20, h=5, amp=0.95, level=1.0):
    """Deterministic periodic supply (sigma = 0). Runs with phases on a grid are
    conditioned for n_cond periods; at t0 each state receives the supply shifted
    by a phase delta and is followed for h periods. Returns parts-alone survival,
    establishment, and V(delta) = fraction of the established states whose whole
    survives under the shifted supply."""
    ix = net.ix
    t0, t1 = n_cond * P, (n_cond + h) * P
    phi = np.linspace(0, 2 * np.pi, n_phase, endpoint=False)
    rng = np.random.default_rng(0)
    env = M.sample_env(rng, n_phase, [level, level], [amp, amp], P, t1 + P, 0.0, 10.0)
    env.phase[:] = np.stack([phi, phi + np.pi], axis=1)
    S = len(net.species)
    X0 = np.zeros((n_phase, S)); X0[:, ix["Ra"]] = X0[:, ix["Rb"]] = 1.0; X0[:, ix["A"]] = X0[:, ix["B"]] = 2.0
    Xa = X0.copy(); Xa[:, ix["B"]] = 0.0
    Xb = X0.copy(); Xb[:, ix["A"]] = 0.0
    Xall = np.vstack([X0, Xa, Xb])
    big = M.Env(env.kbar, env.amp, np.vstack([env.phase] * 3), np.concatenate([env.logf] * 3, axis=1), P, env.dt_f)
    Xt0, Mt0, _ = M.integrate(net, Xall, big, 0.0, t0)
    F = fates(net, Mt0)
    out = dict(part_a=float(np.mean(F[n_phase:2 * n_phase] == "Oa")), part_b=float(np.mean(F[2 * n_phase:] == "Ob")),
               established=float(np.mean(F[:n_phase] == "W")))
    ok = np.flatnonzero(F[:n_phase] == "W")
    if ok.size == 0:
        return out
    nd = len(deltas)
    Xs = np.vstack([Xt0[ok]] * nd)
    ph = np.concatenate([np.stack([phi[ok] + d, phi[ok] + d + np.pi], axis=1) for d in deltas])
    shifted = M.Env(env.kbar, env.amp, ph, np.zeros((env.logf.shape[0], Xs.shape[0], 2)), P, env.dt_f)
    _, Mh, _ = M.integrate(net, Xs, shifted, t0, t1)
    Fh = fates(net, Mh).reshape(nd, ok.size)
    out["V"] = {float(d): float(np.mean(Fh[i] == "W")) for i, d in enumerate(deltas)}
    return out
