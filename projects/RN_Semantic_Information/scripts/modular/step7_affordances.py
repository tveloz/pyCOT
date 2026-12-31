"""Step 7: implemented and relevant affordances (periodic inflow, sigma = 0).

An affordance of an organization O is a pathway P (a set of reactions of O) over an
episode. Episodes are the eight phase windows of the cycle, measured relative to the
instance's own inflow of R_a (window 0 starts at the peak of R_a, window 4 at its trough).
For the established simulation instances of O, continued from t0 over h periods:
  implemented(P, w): the outcome S V_P of P over window w (mean over the periods of the
                     horizon) moves at least EPS of some species (EPS = abstraction threshold);
  relevant(P, w):    blocking every reaction of P whenever the instance is in window w
                     (recurrent episode: in every period of the horizon) loses O, while the
                     unblocked control keeps it;
  single(P, w):      the same with the block in the first period of the horizon only.
The semantic value is computed on the same instances: with sigma = 0 the scrambling is a
uniformly random phase shift of the inflow, so V_scr is the mean of the phase-shift survival
curve over n_shift shifts and dV = V - V_scr.
Pathways are chosen by mechanism: regeneration of each module on its resource (g_X), transfer
into X through its coupling species (s_X, t_X) and, in the cue chemistry, the catalytic action
of each cue (the two reactions it catalyses).
Output: outputs/modular/step7_affordances.jsonl (one line per setting and organization)."""
from __future__ import annotations

import sys

import numpy as np

import modsim as M
import affordance as A
import explore as E
from jobs import run_jobs, load

P = 10.0
NW = 8
OUT = "../../outputs/modular/step7_affordances.jsonl"
D1 = "../../data/modular/mod_v1.txt"
DCUE = "../../data/modular/mod_cue2.txt"
DCH = "../../data/modular/mod_abc.txt"
DTRI = "../../data/modular/mod_abc_tri.txt"

MOD1 = {"slow1": (0.46, 0.1, 0.1, 1.0), "slow2": (0.46, 0.1, 0.2, 1.0),
        "I": (0.46, 0.1, 1.0, 1.0), "II": (0.50, 0.1, 0.5, 1.0), "III": (0.44, 0.03, 1.0, 1.0),
        "IV": (0.44, 0.3, 4.0, 2.0), "V": (0.48, 0.1, 1.0, 2.0), "VI": (0.52, 0.1, 0.5, 2.0)}
MOD1_PATHS = {"reg_A": ["ga"], "reg_B": ["gb"], "tr_A": ["sa", "ta"], "tr_B": ["sb", "tb"]}
CUE_PATHS = dict(MOD1_PATHS, cue_Qa=["qaa", "qab"], cue_Qb=["qba", "qbb"])
CPL = {"AB": ("ab", "ba"), "BC": ("bc", "cb"), "AC": ("ca", "ac")}


def lattice_paths(pairs, orgmods):
    p = {f"reg_{m}": [f"g{m.lower()}"] for m in orgmods}
    for pr in pairs:
        a, b = pr[0], pr[1]
        if a in orgmods and b in orgmods:
            for c in CPL[pr]:                       # c = "xy": K_xy feeds x from y
                into = c[0].upper()
                p[f"tr_{into}<{c[1].upper()}"] = [f"s{c}", f"t{c}"]
    return p


def setting(kind, name):
    """-> net, inflow species, kbar, amp, offsets, organizations {name: (start, core, paths)}"""
    if kind == "mod1":
        d, s, k, t = MOD1[name]
        net = E.make_net(D1, d, s, k, t)
        return net, ["Ra", "Rb"], [1, 1], 0.95, [0.0, np.pi], {"W": (["A", "B"], ["A", "B"], MOD1_PATHS)}
    if kind == "rvar":
        import step2_timescales as S2
        cal = {row["key"]: row["result"]["threshold"] for row in load("../../outputs/modular/step2_calib.jsonl")}
        r = float(name)
        da, k, s, t = {0.25: (0.44, 4.0, 0.3, 2.0), 0.5: (0.44, 2.0, 0.1, 1.0),
                       2.0: (0.44, 2.0, 0.3, 0.5), 4.0: (0.44, 2.0, 0.1, 2.0)}[r]
        net, _ = S2.make(r, da, k, s, t, cal)
        return net, ["Ra", "Rb"], [1, 1], 0.95, [0.0, np.pi], {"W": (["A", "B"], ["A", "B"], MOD1_PATHS)}
    if kind == "cue":
        import step3a_cue as S3a
        delta, coupler, lam, q, q2 = {"slow": (0.56, "slow", -0.25, 0.3, 0.3),
                                      "VI": (0.56, "c6", -0.25, 0.3, 0.3),
                                      "VI_0.6": (0.6, "c6", 0.5, 0.3, 0.0)}[name]
        net = S3a.net_of(delta, coupler, q, q2)
        return net, ["Ra", "Rb", "Qa", "Qb"], [1, 1, 1, 1], 0.95, S3a.offsets(lam), \
            {"W": (["A", "B"], ["A", "B"], CUE_PATHS)}
    import step3b_modules as S3b
    dstar = load("../../outputs/modular/step3b_calib.jsonl")[0]["result"]["threshold"]
    netname, kap, s, tr = {"chain_0.5": ("chain", 0.5, 0.03, 1.0), "tri_0.5": ("tri", 0.5, 0.03, 1.0),
                           "chain_1": ("chain", 1.0, 0.1, 2.0), "tri_1": ("tri", 1.0, 0.03, 2.0),
                           "tri_2": ("tri", 2.0, 0.1, 2.0)}[name]
    net = S3b.net_of(netname, 1.05 * dstar, kap, s, tr)
    pairs = S3b.PAIRS[netname]
    orgs = {"AB": (["A", "B"], ["A", "B"], lattice_paths(pairs, "AB")),
            "ABC": (["A", "B", "C"], ["A", "B", "C"], lattice_paths(pairs, "ABC"))}
    return net, ["Ra", "Rb", "Rc"], [1, 1, 1], 0.95, S3b.OFF, orgs


def rk4_masked(net, X0, env, t0, t1, block, win, phref, single=False, dt=0.02):
    """RK4 as modsim._rk4; rows with win >= 0 have the reactions block[row] set to zero while
    the phase (2 pi t / P - phref) is in window win (in every period, or the first only).
    Returns X(t1), the mean over the last period, and the per-reaction integrated flux per
    phase window, averaged over the periods of [t0, t1] (rows x reactions x NW)."""
    N, S = X0.shape
    nu, D, K, jin, cin = M._matrices(net, N)
    R = D.shape[0]
    n = int(round((t1 - t0) / dt)); n_last = int(round(P / dt))
    blk = block.astype(float)

    def mask(t):
        th = np.mod(2 * np.pi * t / P - phref, 2 * np.pi)
        w = np.minimum((th / (2 * np.pi / NW)).astype(int), NW - 1)
        on = (w == win) & (win >= 0)
        if single:
            on &= (t < t0 + P)
        return 1.0 - blk * on[:, None], w

    def f(t):
        m, _ = mask(t)
        def g(X):
            rates = K * np.exp(np.log(np.maximum(X, 1e-300)) @ nu)
            rates[:, jin] = env.k(t)[:, cin]
            return rates * m
        return g

    X = X0.copy(); acc = np.zeros_like(X); flux = np.zeros((N, R, NW))
    rows = np.arange(N)
    with np.errstate(over="ignore", invalid="ignore"):
        for s_ in range(n):
            t = t0 + s_ * dt
            g1, gh, g2 = f(t), f(t + 0.5 * dt), f(t + dt)
            r1 = g1(X); k1 = r1 @ D
            r2 = gh(X + 0.5 * dt * k1); k2 = r2 @ D
            r3 = gh(X + 0.5 * dt * k2); k3 = r3 @ D
            r4 = g2(X + dt * k3); k4 = r4 @ D
            rr = (r1 + 2 * r2 + 2 * r3 + r4) / 6
            _, w = mask(t + 0.5 * dt)
            flux[rows, :, w] += rr * dt
            X = np.maximum(X + dt * (rr @ D), 0.0)
            if s_ >= n - n_last:
                acc += X
    if not np.all(np.isfinite(acc)):
        raise RuntimeError("non-finite")
    return X, acc / n_last, flux / ((t1 - t0) / P)


def job(kind, name, n0=64, n_max=48, n_shift=16, n_cond=20, h=5):
    net, infl, kbar, amp, offs, orgs = setting(kind, name)
    t0, t1 = n_cond * P, (n_cond + h) * P
    rng = np.random.default_rng(7)
    env = A.sample_env2(rng, n0, kbar, amp, offs, 0.0, 10.0, t1 + P)
    rx = [r[0] for r in net.rx]
    out = {}
    for org, (start, core, paths) in orgs.items():
        X = A.initial(net, n0, start, infl)
        Xt0, Mt0, _ = M.integrate(net, X, env, 0.0, t0)
        g = np.flatnonzero(A.present(net, Mt0, core))[:n_max]
        o = dict(E=float(np.mean(A.present(net, Mt0, core))), n=int(g.size), paths=list(paths))
        if g.size < 8:
            out[org] = o
            continue
        n = g.size
        Xg, ph = Xt0[g], env.phase[g]
        phref = ph[:, 0]
        names = list(paths)
        # rows: control, then (path, window) blocks recurrent, then single-episode blocks
        cases = [(-1, -1)] + [(p, w) for p in range(len(names)) for w in range(NW)]
        Xs = np.vstack([Xg] * len(cases))
        PH = np.vstack([ph] * len(cases))
        blk = np.zeros((Xs.shape[0], len(rx)), bool)
        win = np.full(Xs.shape[0], -1)
        for c, (p, w) in enumerate(cases):
            if p >= 0:
                blk[c * n:(c + 1) * n, [rx.index(r) for r in paths[names[p]]]] = True
                win[c * n:(c + 1) * n] = w
        envc = A.Env2(env.kbar, env.amp, PH, np.zeros((env.logf.shape[0], Xs.shape[0], PH.shape[1])), P, env.dt_f)
        res = {}
        for single in (False, True):
            _, Mh, flux = rk4_masked(net, Xs, envc, t0, t1, blk, win, np.tile(phref, len(cases)), single)
            res[single] = (A.present(net, Mh, core).reshape(len(cases), n), flux)
        alive, flux = res[False]
        ctrl = alive[0]
        o["V"] = float(ctrl.mean())
        # implemented: outcome of P in window w, from the control fluxes
        Fc = flux[:n]                                           # n x R x NW
        D = np.array([d for _, _, d, _ in net.terms])           # R x S
        impl = np.zeros((len(names), NW)); outc = np.zeros((len(names), NW))
        for p, nm in enumerate(names):
            J = [rx.index(r) for r in paths[nm]]
            Out = np.einsum("nrw,rs->nws", Fc[:, J, :], D[J])  # n x NW x S
            mx = np.abs(Out).max(axis=2)
            impl[p] = (mx >= M.EPS).mean(axis=0)
            outc[p] = mx.mean(axis=0)
        rel = np.zeros((len(names), NW)); rel1 = np.zeros((len(names), NW))
        for c, (p, w) in enumerate(cases[1:], start=1):
            rel[p, w] = float(np.mean(ctrl & ~alive[c]))
            rel1[p, w] = float(np.mean(ctrl & ~res[True][0][c]))
        o.update(implemented=impl.tolist(), outcome=outc.tolist(), relevant=rel.tolist(),
                 relevant_single=rel1.tolist())
        # phase-shift survival curve on the same instances
        sh = np.linspace(0, 2 * np.pi, n_shift, endpoint=False)
        Xsh = np.vstack([Xg] * n_shift)
        PHs = np.concatenate([ph + d for d in sh])
        env_s = A.Env2(env.kbar, env.amp, PHs, np.zeros((env.logf.shape[0], Xsh.shape[0], PHs.shape[1])), P, env.dt_f)
        _, Ms, _ = M.integrate(net, Xsh, env_s, t0, t1)
        Vsh = A.present(net, Ms, core).reshape(n_shift, n).mean(axis=1)
        o["V_shift"] = Vsh.tolist()
        o["dV"] = float(Vsh[0] - Vsh.mean())
        out[org] = o
    return out


JOBS = [("mod1", k) for k in MOD1] + [("rvar", k) for k in ("0.25", "0.5", "2.0", "4.0")] + [("cue", k) for k in ("slow", "VI", "VI_0.6")] + \
       [("lattice", k) for k in ("chain_0.5", "tri_0.5", "chain_1", "tri_1", "tri_2")]

if __name__ == "__main__":
    only = sys.argv[1:]
    jobs = [(f"{k}|{nm}", dict(kind=k, name=nm)) for k, nm in JOBS if not only or nm in only]
    run_jobs(job, jobs, OUT, workers=6)
