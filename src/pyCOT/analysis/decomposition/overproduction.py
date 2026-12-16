"""
overproduction.py — Compute F, the maximal simultaneously overproducible set,
with an exact certificate for every species left out of it.

Definition (Sec. 2, decomposing_RAF_v2 / systems-05-00030-v2): species s is
overproducible in X if there is v in the flux cone V(X) = {v >= 0 : v_r > 0
for r in R_X, v_r = 0 otherwise, S v >= 0} with (S v)_s > 0.

Proposition 2.7: F, the set of ALL overproducible species, is itself
SIMULTANEOUSLY overproducible — one witness works for all of them at once.

Duality (Motzkin's alternative; see projects/Cognitive_Domain): s is NOT
overproducible iff there is y >= 0 with y_s > 0 and y^T S <= 0. Hence

        X \\ F  =  union of supports of {y >= 0 : y^T S <= 0},

and when X is an organization y^T S = 0 (semipositive conservation laws,
"conserved moieties"; catalysts are the trivial ones y = e_s).

Method. Both sets are computed with one "maximal support" LP each, whose
optimal indicator t is 0/1 (Prop 2.7 on the primal side, closedness of the
dual cone under addition on the other):

    primal:  max sum(t)  s.t.  t <= S v,  0 <= t <= 1,  S v >= 0,  v >= 0
             -> t_s = 1  iff  s in F                (v is a joint witness)
    dual:    max sum(t)  s.t.  t <= y,    0 <= t <= 1,  y^T S <= 0,  y >= 0
             -> t_s = 1  iff  s in X \\ F            (y is a joint certificate)

Because the answers are 0 or 1 and the constraints are exact (no slack
margin), solver tolerances cannot flip a species: the previous per-species
LP (S v >= -1e-9, threshold 1e-7) reported calcium as overproducible in
BIOMD0000000183 because the slack was amplified 128x past the threshold,
although the total-calcium conservation law forbids it. The two masks are
checked to be complementary; if they are not, every disputed species is
re-decided by per-species exact LPs, and a warning is raised.

Native food (E0) species are added directly: they are net-produced by their
own inflow reaction by construction (Prop 5.1a: F0 ⊆ F).
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import linprog

from .bridge import SODomain

_EPS = 1e-7        # threshold for a per-species LP value (fallback path only)
_HALF = 0.5        # threshold on the 0/1 support indicators


# ── maximal-support LPs ───────────────────────────────────────────────────────

def overproducible_support(S: np.ndarray):
    """
    Primal maximal-support LP. Returns (indicator t in {0,1}^m, joint witness v)
    or (None, None) if the solver fails. Variables are [v (n), t (m)].
    """
    m, n = S.shape
    if m == 0 or n == 0:
        return np.zeros(m), np.zeros(n)
    c = np.concatenate([np.zeros(n), -np.ones(m)])
    #  t - S v <= 0     and     -S v <= 0
    A_ub = np.block([[-S, np.eye(m)], [-S, np.zeros((m, m))]])
    b_ub = np.zeros(2 * m)
    bounds = [(0, None)] * n + [(0, 1)] * m
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return None, None
    return res.x[n:], res.x[:n]


def conservation_support(S: np.ndarray):
    """
    Dual maximal-support LP. Returns (indicator t in {0,1}^m, joint certificate y)
    with y >= 0, y^T S <= 0, or (None, None) if the solver fails.
    Variables are [y (m), t (m)].
    """
    m, n = S.shape
    if m == 0:
        return np.zeros(0), np.zeros(0)
    c = np.concatenate([np.zeros(m), -np.ones(m)])
    #  t - y <= 0      and      S^T y <= 0
    A_ub = np.block([[-np.eye(m), np.eye(m)], [S.T, np.zeros((n, m))]])
    b_ub = np.zeros(m + n)
    bounds = [(0, None)] * m + [(0, 1)] * m
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return None, None
    return res.x[m:], res.x[:m]


# ── per-species tests (fallback, and API kept for witness.py) ────────────────

def _max_overproduction(S: np.ndarray, row: int):
    """max (S v)_row s.t. S v >= 0 (exact), v >= 0, sum(v) = n. -> (value, v)."""
    m, n = S.shape
    res = linprog(-S[row, :], A_ub=-S, b_ub=np.zeros(m),
                  A_eq=np.ones((1, n)), b_eq=[float(n)],
                  bounds=[(0, None)] * n, method="highs")
    if not res.success:
        return 0.0, None
    return float(S[row, :] @ res.x), res.x


def _conservation_weight(S: np.ndarray, row: int) -> float:
    """max y_row s.t. y^T S <= 0, 0 <= y <= 1  (> 0 certifies NOT overproducible)."""
    m, _n = S.shape
    c = np.zeros(m); c[row] = -1.0
    res = linprog(c, A_ub=S.T, b_ub=np.zeros(S.shape[1]),
                  bounds=[(0, 1)] * m, method="highs")
    return float(-res.fun) if res.success else 0.0


def test_overproducible(S: np.ndarray, row: int, n_reactions: int):
    """
    Decide whether species `row` is overproducible, certified by duality.

    Returns (is_overproducible, v or None, value), where value is
    max (S v)_row over {S v >= 0, v >= 0, sum(v) = n_reactions} (exact
    constraints, no slack). The decision is taken by the conservation
    certificate when one exists (y_row > 0 => not overproducible), else by
    the primal value.
    """
    if n_reactions == 0:
        return False, None, 0.0
    value, v = _max_overproduction(S, row)
    if _conservation_weight(S, row) > 1e-6:
        return False, None, value
    ok = value > _EPS
    return ok, (v if ok else None), value


# ── F for a semi-organization ────────────────────────────────────────────────

def compute_overproduced(domain: SODomain, e0_mask: int, e_mask: int):
    """
    Return (F_mask, witnesses) where witnesses is a dict
    {species_index -> flux vector (over domain.R_X)} for every species
    outside the skip set (e0_mask | e_mask) found overproducible. All
    entries share the joint witness of the maximal-support LP, which
    overproduces every one of them at once (Prop 2.7).
    """
    f_mask = e0_mask & domain.X_full_mask
    witnesses: dict[int, np.ndarray] = {}
    S = domain.S
    if S.size == 0:
        return f_mask, witnesses
    skip = e0_mask | e_mask

    t_op, v_joint = overproducible_support(S)
    t_cons, _y = conservation_support(S)
    if t_op is None or t_cons is None:
        in_f = None
    else:
        in_f = t_op > _HALF
        disputed = np.flatnonzero(in_f == (t_cons > _HALF))
        if disputed.size:
            warnings.warn(
                f"compute_overproduced: primal/dual support LPs disagree on "
                f"{disputed.size} species; re-deciding them one by one.",
                RuntimeWarning, stacklevel=2)
            for i in disputed:
                in_f[i] = test_overproducible(S, int(i), S.shape[1])[0]

    for i, sp in enumerate(domain.sp_indices):
        if (skip >> sp) & 1:
            continue
        if in_f is None:                       # solver failure: per-species path
            ok, v, _ = test_overproducible(S, i, S.shape[1])
        else:
            ok, v = bool(in_f[i]), v_joint
        if ok:
            f_mask |= 1 << sp
            witnesses[sp] = v
    return f_mask, witnesses


def joint_witness(domain: SODomain, witnesses: dict[int, np.ndarray]) -> np.ndarray | None:
    """
    Sum the individual witnesses into one joint flux vector demonstrating
    simultaneous overproducibility of every species in `witnesses` at once
    (the constructive content of Proposition 2.7). Returns None if there
    are no witnesses to sum.
    """
    if not witnesses:
        return None
    total = np.zeros(len(domain.R_X))
    for v in witnesses.values():
        total += v
    return total
