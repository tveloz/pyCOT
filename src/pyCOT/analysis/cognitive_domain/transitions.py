"""
transitions.py — The extended cognitive domain: actions that change identity.

EXPLORATORY: material for the discussion paper (identity-changing actions),
not for the Cognitive Domain / cognitive control paper. See
papers/InPreparation/CognitiveDomain/discussion_paper_notes_identity_change.md.

The cognitive domain V_X contains the complete processes that keep X. But a
complete process of X (every reaction of R_X running, i.e. X acting with all
of its organization) may also steer X out of itself: shedding a part,
retreating to a smaller organization, or dissolving altogether. These are
actions of X, not things that happen to X, and they belong to its extended
cognitive domain. For an organization Y strictly inside X, the transition
cone

        T(X -> Y) = { v > 0 on R_X :  (S v)_Y >= 0,  (S v)_{X \\ Y} < 0 }

collects the complete processes of X that maintain Y while depleting
everything else. Y = X gives back the cognitive domain; Y = the inflow
closure (food only) is self-dissolution. Closure of X implies that no
process of X can create species outside X, so by its own action X can only
persist or contract: expansion requires the environment.

Obstruction (Farkas). T(X -> Y) is empty iff there are u >= 0 on Y and
w >= 0 on X \\ Y, w != 0, with u^T S_Y - w^T S_{X\\Y} <= 0. The functional
phi(x) = u·x_Y - w·x_{X\\Y} never increases under a process of X, so X \\ Y
cannot be removed without removing part of Y: Y is bound to X \\ Y.
Special cases (Proposition C): a catalyst of X, or the whole support of a
conservation law of X, cannot lie in X \\ Y. An organization cannot dispose
of its conserved core by its own operation.

Attribution. Given an observed internal process v and an external challenge
d over the same interval, `attribute` says whether a loss was undergone
(v in the cognitive domain, the loss carried by d) or enacted (the loss is
carried by S v itself), which separates dying from self-directed change.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import linprog

from .space import ProcessSpace, process_space
from .control import cognitive_control, ControlResult


@dataclass
class TransitionResult:
    """
    target      : the species kept (Y).
    feasible    : T(X -> Y) is nonempty.
    process     : a complete process of X in T(X -> Y) (v >= 1), or None.
    obstruction : when infeasible, the functional g (g_Y = u, g_{X\\Y} = -w),
                  g^T S <= 0, as {species: coefficient}; None otherwise.
    """
    target: tuple
    feasible: bool
    process: np.ndarray | None = None
    obstruction: dict | None = None


def transition(space: ProcessSpace, keep) -> TransitionResult:
    """Test T(X -> Y) for Y = `keep` (a subset of X's species)."""
    S = space.S
    m, n = S.shape
    keep = tuple(sorted(set(keep), key=space.species.index))
    Y = np.zeros(m, bool); Y[space.idx(keep)] = True
    if Y.all():
        raise ValueError("Y = X: use domain_witness for the cognitive domain itself")
    # v >= 1 ;  -S_Y v <= 0 ;  S_{X\Y} v <= -1
    A_ub = np.vstack([-S[Y], S[~Y]])
    b_ub = np.concatenate([np.zeros(Y.sum()), -np.ones((~Y).sum())])
    res = linprog(np.ones(n), A_ub=A_ub, b_ub=b_ub, bounds=[(1, None)] * n, method="highs")
    if res.success:
        return TransitionResult(keep, True, res.x)
    # obstruction: z = (u, w) >= 0,  u^T S_Y - w^T S_{X\Y} <= 0,  sum(w) = 1
    k, r = int(Y.sum()), int((~Y).sum())
    A = np.hstack([S[Y].T, -S[~Y].T])
    A_eq = np.concatenate([np.zeros(k), np.ones(r)]).reshape(1, -1)
    cert = linprog(np.ones(k + r), A_ub=A, b_ub=np.zeros(n), A_eq=A_eq, b_eq=[1.0],
                   bounds=[(0, None)] * (k + r), method="highs")
    obstruction = None
    if cert.success:
        z = cert.x
        names_y = [s for s, f in zip(space.species, Y) if f]
        names_r = [s for s, f in zip(space.species, Y) if not f]
        obstruction = {s: round(float(c), 9) for s, c in zip(names_y, z[:k]) if c > 1e-9}
        obstruction.update({s: -round(float(c), 9) for s, c in zip(names_r, z[k:]) if c > 1e-9})
    return TransitionResult(keep, False, None, obstruction)


@dataclass
class Destination:
    target: tuple
    kind: str                 # 'contraction' or 'dissolution'
    result: TransitionResult


def destinations(org_result, so) -> list[Destination]:
    """
    Test every organization strictly inside the semi-organization `so`, and
    dissolution (the inflow closure), as a destination of X's own action.
    """
    X = set(so.species_names)
    space = process_space(org_result.rn, so.species_names)
    out = []
    seen = set()
    for org in org_result.organizations:
        Y = set(org.species_names)
        if Y < X and frozenset(Y) not in seen:
            seen.add(frozenset(Y))
            out.append(Destination(tuple(sorted(Y)), "contraction", transition(space, Y)))
    food = set(org_result.inflow_closure) & X
    if food != X and frozenset(food) not in seen:
        out.append(Destination(tuple(sorted(food)), "dissolution", transition(space, food)))
    return out


def retreat_options(org_result, so, d) -> list[tuple[tuple, ControlResult]]:
    """
    For a challenge d ({species: rate}) that X may not control, list the
    destinations Y reachable by X's own action together with Y's control of
    d restricted to Y: the options of giving up part of X to keep Y.
    """
    out = []
    for dest in destinations(org_result, so):
        if not dest.result.feasible or dest.kind == "dissolution":
            continue
        space_y = process_space(org_result.rn, dest.target)
        d_y = {s: x for s, x in d.items() if s in dest.target}
        out.append((dest.target, cognitive_control(space_y, d_y)))
    return out


@dataclass
class Attribution:
    """
    label    : 'maintained'   S v + d >= 0 (the challenge, if any, is controlled)
               'undergone'    S v >= 0 but S v + d has losses: the loss is imposed
               'enacted'      every loss of S v + d is carried by S v itself
               'mixed'        losses carried by both
    imposed  : species whose loss is carried by d only
    enacted  : species whose loss is carried by S v
    complete : v runs every reaction of R_X
    """
    label: str
    imposed: tuple = field(default_factory=tuple)
    enacted: tuple = field(default_factory=tuple)
    complete: bool = True


def attribute(space: ProcessSpace, v, d=None, tol: float = 1e-7) -> Attribution:
    v = np.asarray(v, dtype=float)
    internal = space.S @ v
    ext = np.zeros(space.n_species) if d is None else space.species_vector(d)
    total = internal + ext
    scale = max(1.0, float(np.abs(v).max(initial=0.0)))
    loss = total < -tol * scale
    by_self = loss & (internal < -tol * scale)
    by_env = loss & ~by_self
    complete = bool(np.all(v > tol * scale))
    if not loss.any():
        label = "maintained"
    elif not by_self.any():
        label = "undergone"
    elif not by_env.any():
        label = "enacted"
    else:
        label = "mixed"
    return Attribution(label, space.names(by_env), space.names(by_self), complete)
