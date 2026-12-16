"""
control.py — Cognitive control: how a self-maintaining X compensates challenges.

A challenge is described by its net effect d on the species of X (a rate;
negative entries are losses), whatever produced it: the environment, an
internal process outside the cognitive domain, or another system. X controls
d when some process of its cognitive domain compensates it:

        exists v > 0 :  S v + d >= 0.

Proposition B (controllability). For an organization X, d is controllable
iff y^T d >= 0 for every conservation law y >= 0, y^T S = 0. Otherwise a law
with y^T d < 0 is returned as a certificate: d erodes a conserved quantity
that no process of X can restore.

Response geometry. For fixed d the responses U(d) = {v > 0 : S v >= -d} form
a polyhedron whose recession cone is the cognitive domain, so every response
is a minimal response plus a self-maintaining process (Minkowski–Weyl).

Bounded capacity. Real processes run at bounded rates, floor <= v <= kappa.
Then the tolerance of X to a challenge direction d is

        lambda*(d) = max { lambda : S v + lambda d >= 0,  floor <= v <= kappa },

the largest intensity of d that X can absorb indefinitely. For a pulse loss
delta >= 0 (an amount, not a rate), the shortest recovery time is
tau(delta) = 1 / lambda*(-delta): absorbing the drain rate lambda·delta
forever and repaying the stock delta in time 1/lambda are the same LP.
These recovery times are the organization's natural rhythms.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import linprog

from .space import ProcessSpace


@dataclass
class ControlResult:
    """
    controllable : some admissible process compensates d.
    response     : such a process (minimal cost), or None.
    certificate  : (unbounded case, not controllable) a law y >= 0, y^T S <= 0,
                   sum(y) = 1, with y^T d < 0; None otherwise.
    erosion      : y^T d for the certificate (negative), else 0.
    """
    controllable: bool
    response: np.ndarray | None
    certificate: np.ndarray | None = None
    erosion: float = 0.0


def _bounds(n, floor, kappa):
    if kappa is None:
        return [(floor, None)] * n
    k = np.broadcast_to(np.asarray(kappa, dtype=float), (n,))
    return [(floor, float(ki)) for ki in k]


def cognitive_control(space: ProcessSpace, d, kappa=None, floor: float | None = None,
                      cost=None) -> ControlResult:
    """
    Decide whether X controls the challenge d (species vector or {name: rate}).

    kappa : None (unbounded rates) or an upper bound on v (scalar or vector).
    floor : lower bound on v. Default 1 when kappa is None (exact, by the
            homogeneity argument of Proposition B), 1e-6 * min(kappa) otherwise.
    cost  : objective for the response (default: total flux), giving a
            minimal response.
    """
    S = space.S
    m, n = S.shape
    d = space.species_vector(d)
    if floor is None:
        floor = 1.0 if kappa is None else 1e-6 * float(np.min(kappa))
    c = np.ones(n) if cost is None else np.asarray(cost, dtype=float)
    res = linprog(c, A_ub=-S, b_ub=d, bounds=_bounds(n, floor, kappa), method="highs")
    if res.success:
        return ControlResult(True, res.x)
    if kappa is not None:
        return ControlResult(False, None)
    # certificate: min y^T d  s.t.  S^T y <= 0, y >= 0, sum(y) = 1
    cert = linprog(d, A_ub=S.T, b_ub=np.zeros(n), A_eq=np.ones((1, m)), b_eq=[1.0],
                   bounds=[(0, None)] * m, method="highs")
    if cert.success and cert.fun < -1e-9:
        return ControlResult(False, None, cert.x, float(cert.fun))
    return ControlResult(False, None)


def tolerance(space: ProcessSpace, d, kappa, floor: float | None = None,
              lam_max: float = 1e9) -> float:
    """
    lambda*(d): the largest multiple of the challenge d that X absorbs
    indefinitely within floor <= v <= kappa. Returns nan if X cannot even
    maintain itself within the bounds (lambda = 0 infeasible), and lam_max
    if d is absorbed at any intensity (e.g. d >= 0).
    """
    S = space.S
    m, n = S.shape
    d = space.species_vector(d)
    if floor is None:
        floor = 1e-6 * float(np.min(kappa))
    # variables [v, lambda]; maximise lambda s.t. -S v - lambda d <= 0
    c = np.zeros(n + 1); c[-1] = -1.0
    A_ub = np.hstack([-S, -d.reshape(-1, 1)])
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(m),
                  bounds=_bounds(n, floor, kappa) + [(0, lam_max)], method="highs")
    if not res.success:
        return float("nan")
    return float(res.x[-1])


def recovery_time(space: ProcessSpace, delta, kappa, floor: float | None = None) -> float:
    """Shortest time to restore a pulse loss delta >= 0 at constant admissible rates."""
    delta = space.species_vector(delta)
    if np.any(delta < 0):
        raise ValueError("delta is a loss: use nonnegative entries")
    lam = tolerance(space, -delta, kappa, floor)
    return float("inf") if not lam > 0 else 1.0 / lam


def capacity_profile(space: ProcessSpace, kappa, floor: float | None = None) -> dict:
    """Per-species tolerance to a pure drain: lambda*(-e_s) for each s in X."""
    out = {}
    for i, s in enumerate(space.species):
        e = np.zeros(space.n_species); e[i] = -1.0
        out[s] = tolerance(space, e, kappa, floor)
    return out


def pareto_slice(space: ProcessSpace, s1: str, s2: str, kappa, n_angles: int = 33,
                 floor: float | None = None) -> np.ndarray:
    """
    Frontier of simultaneous drains on s1 and s2 that X can absorb: for each
    direction (cos t, sin t), t in [0, pi/2], the point lambda*(-u) u.
    Returns an (n_angles x 2) array of (drain on s1, drain on s2).
    """
    i, j = space.idx([s1, s2])
    pts = []
    for t in np.linspace(0, np.pi / 2, n_angles):
        u = np.zeros(space.n_species); u[i], u[j] = np.cos(t), np.sin(t)
        lam = tolerance(space, -u, kappa, floor)
        pts.append((lam * u[i], lam * u[j]))
    return np.array(pts)
