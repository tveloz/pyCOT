"""Exploration of modular chemistries: from viability to semantic information.

Mass-action kinetics, integrated with a vectorized fixed-step RK4 over an
ensemble of runs. The environment is the v7 supply: inflow c has rate
    k_c(t) = kbar_c exp(sigma xi_c(t)) (1 + amp_c cos(2 pi t / P - phi_c)),
xi_c a unit-variance OU process with correlation time theta (periods), sampled
as AR(1) on a grid of P/10 and interpolated linearly. Inflow phases are
phi_b = phi_a + pi (alternating supply) unless independent phases are asked.

Protocol (per parameter set):
  1. conditioning: n_cond periods from a common initial state; the group is
     the runs whose whole W is alive at t0 (every core species above EPS in
     its mean over the last period);
  2. continuation over h periods under (i) the run's own supply (actual),
     (ii) the partner's supply (environment scrambled: phases and level paths),
     (iii) the partner's coupler concentrations (state swap of the couplers),
     (iv) the partner's module concentrations (state swap of the modules).
     Partners are a random perfect matching inside the group, so every
     intervention is reciprocal and the 2x2 fate table of each pair is known;
  3. fate = the organization of the lattice whose core species are alive in
     the mean over the last period of the horizon.
The parts alone are tested by the same conditioning started from a part.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

EPS = 1e-2          # abundance threshold of the abstraction (mean over a period)


def parse(path):
    """Reactions of a pyCOT text file: list of (name, {sp: nu}, {sp: nu})."""
    out = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, body = line.rstrip(";").split(":", 1)
        lhs, rhs = body.split("=>")

        def side(s):
            d = {}
            for term in s.split("+"):
                term = term.strip()
                if not term:
                    continue
                m = re.match(r"(\d*)\s*([A-Za-z_]\w*)", term)
                d[m.group(2)] = d.get(m.group(2), 0) + int(m.group(1) or 1)
            return d
        out.append((name.strip(), side(lhs), side(rhs)))
    return out


@dataclass
class Net:
    path: str
    rates: dict                      # reaction name -> rate constant (inflows: kbar)
    inflows: dict                    # inflow reaction name -> inflow index c
    species: list = field(default_factory=list)

    def __post_init__(self):
        self.rx = parse(self.path)
        sp = []
        for _, l, r in self.rx:
            for s in list(l) + list(r):
                if s not in sp:
                    sp.append(s)
        self.species = self.species or sp
        self.ix = {s: i for i, s in enumerate(self.species)}
        S = len(self.species)
        self.terms = []                     # (k, [(i, nu)], net change vector, inflow c or None)
        for name, l, r in self.rx:
            d = np.zeros(S)
            for s, v in l.items():
                d[self.ix[s]] -= v
            for s, v in r.items():
                d[self.ix[s]] += v
            self.terms.append((self.rates.get(name, 0.0), [(self.ix[s], v) for s, v in l.items()], d,
                               self.inflows.get(name)))

    def rhs(self, X, kin):
        """X: N x S; kin: N x C inflow rates now."""
        dX = np.zeros_like(X)
        for k, lhs, d, c in self.terms:
            if c is not None:
                rate = kin[:, c]
            else:
                if np.all(np.asarray(k) == 0.0):
                    continue
                rate = np.broadcast_to(np.asarray(k, float), (X.shape[0],)).copy()   # scalar or per run
                for i, v in lhs:
                    rate = rate * (X[:, i] if v == 1 else X[:, i] ** v)
            dX += rate[:, None] * d[None, :]
        return dX


@dataclass
class Env:
    kbar: np.ndarray                 # C
    amp: np.ndarray                  # C
    phase: np.ndarray                # N x C
    logf: np.ndarray                 # G x N x C (sigma * xi on the grid)
    P: float
    dt_f: float

    def k(self, t, idx=None):
        ph = self.phase if idx is None else self.phase[idx]
        lf = self.logf if idx is None else self.logf[:, idx]
        u = t / self.dt_f
        i = min(int(u), lf.shape[0] - 2)
        f = u - i
        mod = np.exp(lf[i] * (1 - f) + lf[i + 1] * f)
        return self.kbar * mod * (1.0 + self.amp * np.cos(2 * np.pi * t / self.P - ph))


def sample_env(rng, N, kbar, amp, P, t_total, sigma, theta, antiphase=True):
    C = len(kbar)
    if antiphase:
        phi = rng.uniform(0, 2 * np.pi, N)
        phase = np.stack([phi + np.pi * c for c in range(C)], axis=1)   # C = 2: phi, phi + pi
    else:
        phase = rng.uniform(0, 2 * np.pi, (N, C))
    dt_f = P / 10
    G = int(np.ceil(t_total / dt_f)) + 2
    xi = np.empty((G, N, C))
    xi[0] = rng.standard_normal((N, C))
    if sigma > 0:
        rho = np.exp(-dt_f / (theta * P))
        for g in range(1, G):
            xi[g] = rho * xi[g - 1] + np.sqrt(1 - rho ** 2) * rng.standard_normal((N, C))
    else:
        xi[:] = 0.0
    return Env(np.asarray(kbar, float), np.asarray(amp, float), phase, sigma * xi, P, dt_f)


def _matrices(net, N, rows=None):
    S, R = len(net.species), len(net.terms)
    nu = np.zeros((S, R)); D = np.zeros((R, S)); K = np.zeros((N, R)); inflow = np.full(R, -1)
    for j, (k, lhs, d, c) in enumerate(net.terms):
        for i, v in lhs:
            nu[i, j] = v
        D[j] = d
        k = np.asarray(k, float)
        K[:, j] = (k[rows] if rows is not None else k) if k.ndim else np.broadcast_to(k, (N,))
        if c is not None:
            inflow[j] = c
    jin = np.flatnonzero(inflow >= 0)
    return nu, D, K, jin, inflow[jin]


def integrate(net, X0, env, t0, t1, idx=None, method="rk4", dt=0.02, **kw):
    """Integrate the ensemble from t0 to t1 (env evaluated for the runs idx: partner
    supplies). Default: vectorized fixed-step RK4 over all runs at once, with the
    step halved (up to 3 times) if any run becomes non-finite; method="bdf" uses
    the stiff solver in chunks. Returns final X, the mean of X over the last
    period and, with record=n points, a trajectory."""
    if method == "bdf":
        return _integrate_bdf(net, X0, env, t0, t1, idx=idx, **kw)
    for _ in range(4):
        out = _rk4(net, X0, env, t0, t1, dt, idx, kw.get("record"))
        if np.all(np.isfinite(out[1])):
            return out
        dt /= 2
    raise RuntimeError("RK4 not finite at dt=%g" % dt)


def _rk4(net, X0, env, t0, t1, dt, idx, record=None):
    N, S = X0.shape
    nu, D, K, jin, cin = _matrices(net, N)
    def f(t, X):
        rates = K * np.exp(np.log(np.maximum(X, 1e-300)) @ nu)
        rates[:, jin] = env.k(t, idx)[:, cin]
        return rates @ D
    n = int(round((t1 - t0) / dt))
    n_last = int(round(env.P / dt))
    X = X0.copy(); acc = np.zeros_like(X)
    every = max(1, n // record) if record else 0
    ts, Ys = [], []
    t = t0
    with np.errstate(over="ignore", invalid="ignore"):
        for s_ in range(n):
            k1 = f(t, X)
            k2 = f(t + 0.5 * dt, X + 0.5 * dt * k1)
            k3 = f(t + 0.5 * dt, X + 0.5 * dt * k2)
            k4 = f(t + dt, X + dt * k3)
            X = np.maximum(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0.0)
            t = t0 + (s_ + 1) * dt
            if s_ >= n - n_last:
                acc += X
            if every and s_ % every == 0:
                ts.append(t); Ys.append(X.copy())
    traj = (np.array(ts), np.array(Ys)) if record else None
    return X, acc / n_last, traj


def _integrate_bdf(net, X0, env, t0, t1, idx=None, chunk=60, **kw):
    """integrate_chunk over chunks of runs (each chunk has its own adaptive steps)."""
    N = X0.shape[0]
    idx_all = np.arange(env.phase.shape[0]) if idx is None else np.asarray(idx)
    outs = [integrate_chunk(net, X0[a:a + chunk], env, t0, t1, idx=idx_all[a:a + chunk],
                            rows=np.arange(a, min(a + chunk, N)), **kw)
            for a in range(0, N, chunk)]
    Xf = np.vstack([o[0] for o in outs]); Mn = np.vstack([o[1] for o in outs])
    traj = None
    if outs[0][2] is not None:
        traj = (outs[0][2][0], np.concatenate([o[2][1] for o in outs], axis=1))
    return Xf, Mn, traj


def integrate_chunk(net, X0, env, t0, t1, idx=None, rtol=1e-6, atol=1e-9, n_avg=200, record=None, rows=None):
    """Stiff integration (BDF, block-diagonal Jacobian sparsity) of the whole
    ensemble from t0 to t1; env evaluated for the runs idx (partner supplies).
    Returns final X, the mean of X over the last period (n_avg points, trapezoid)
    and, if record = number of points, the trajectory on an even grid."""
    from scipy.integrate import solve_ivp
    from scipy.sparse import block_diag, csr_matrix
    N, S = X0.shape
    R = len(net.terms)
    nu = np.zeros((S, R)); D = np.zeros((R, S)); K = np.zeros((N, R)); inflow = np.full(R, -1)
    for j, (k, lhs, d, c) in enumerate(net.terms):
        for i, v in lhs:
            nu[i, j] = v
        D[j] = d
        k = np.asarray(k, float)
        K[:, j] = k[rows] if (k.ndim and rows is not None) else np.broadcast_to(k, (N,))
        if c is not None:
            inflow[j] = c
    jin = np.flatnonzero(inflow >= 0)
    cin = inflow[jin]

    def f(t, y):
        X = np.maximum(y.reshape(N, S), 0.0)
        rates = K * np.exp(np.log(np.maximum(X, 1e-300)) @ nu)
        rates[:, jin] = env.k(t, idx)[:, cin]
        return (rates @ D).ravel()
    blk = csr_matrix(np.ones((S, S)))
    sp = block_diag([blk] * N, format="csr")
    t_last = np.linspace(t1 - env.P, t1, n_avg)
    t_eval = t_last if record is None else np.union1d(np.linspace(t0, t1, record), t_last)
    sol = None
    for method in ("BDF", "Radau", "LSODA"):
        try:
            kw = dict(jac_sparsity=sp) if method != "LSODA" else {}
            sol = solve_ivp(f, (t0, t1), X0.ravel(), method=method, t_eval=t_eval, rtol=rtol, atol=atol, **kw)
            if sol.success:
                break
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            sol = None
    if sol is None or not sol.success:
        raise RuntimeError("integration failed with BDF, Radau and LSODA")
    Y = np.maximum(sol.y.T.reshape(-1, N, S), 0.0)
    sel = sol.t >= t1 - env.P - 1e-9
    Mn = np.trapezoid(Y[sel], sol.t[sel], axis=0) / (sol.t[sel][-1] - sol.t[sel][0])
    traj = (sol.t, Y) if record is not None else None
    return Y[-1], Mn, traj


def pair_partner(rng, n):
    p = rng.permutation(n)
    partner = np.arange(n)
    for a, b in zip(p[0::2], p[1::2]):
        partner[a], partner[b] = b, a
    return partner                    # an unpaired run (odd n) is its own partner


def fate(net, M, cores):
    """Name of the largest organization whose core species are all alive (mean > EPS)."""
    out = []
    for row in M:
        alive = {s for s in net.species if row[net.ix[s]] > EPS}
        best = "empty"
        for name, core in cores:          # ordered from largest to smallest
            if core <= alive:
                best = name
                break
        out.append(best)
    return np.array(out)
