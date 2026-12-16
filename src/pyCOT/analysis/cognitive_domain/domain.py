"""
domain.py — The cognitive domain of a semi-organization X.

The cognitive domain is the cone of complete self-maintaining processes

        V_X = { v in R^{R_X} : v > 0,  S v >= 0 },

the actions X can execute without loss of identity. Its closure
{v >= 0, S v >= 0} is a pointed polyhedral cone whose extreme rays are the
elementary self-maintaining modes.

Two facts organise its structure (proofs in projects/Cognitive_Domain):

  * Repertoire. The image S·V_X is supported exactly on F, the maximal
    overproducible set of the Decomposition Theorem.
  * Duality (Proposition A). X \\ F is the union of the supports of
    {y >= 0 : y^T S <= 0}; for an organization y^T S = 0, i.e. the
    semipositive conservation laws (conserved moieties). Catalysts are the
    trivial laws y = e_s. Along any process of X, y^T x is constant: these
    quantities can be carried by X but never restored by it.

Numerical convention. Strict positivity v > 0 is imposed as v >= 1, which is
exact because every condition here is homogeneous in v (a cone): if some
v > 0 works, a positive multiple has all entries >= 1. This avoids the
epsilon/margin interplay of minimize_sv.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import lcm
import warnings

import numpy as np
from scipy.optimize import linprog

from .space import ProcessSpace
from pyCOT.analysis.decomposition.overproduction import (overproducible_support,
                                                           conservation_support)

TOL = 1e-9


# ── classification of single processes ───────────────────────────────────────

@dataclass(frozen=True)
class ProcessClass:
    """
    mode      : 'stationary' (S v = 0), 'overproduction' (S v >= 0, != 0),
                'challenge' (mixed signs), 'problem' (S v <= 0, != 0),
                'null' (v = 0).
    complete  : every reaction of R_X runs (v_r > tol).
    depleted  : species with (S v)_s < 0, the challenged set H(v).
    produced  : species with (S v)_s > 0.
    """
    mode: str
    complete: bool
    depleted: tuple
    produced: tuple

    @property
    def in_cognitive_domain(self) -> bool:
        return self.complete and self.mode in ("stationary", "overproduction")


def classify_process(space: ProcessSpace, v, tol: float = 1e-7) -> ProcessClass:
    v = np.asarray(v, dtype=float)
    sv = space.S @ v
    scale = max(1.0, float(np.abs(v).max(initial=0.0)))
    pos, neg = sv > tol * scale, sv < -tol * scale
    if not np.any(v > tol * scale):
        mode = "null"
    elif not pos.any() and not neg.any():
        mode = "stationary"
    elif not neg.any():
        mode = "overproduction"
    elif not pos.any():
        mode = "problem"
    else:
        mode = "challenge"
    return ProcessClass(mode, bool(np.all(v > tol * scale)), space.names(neg), space.names(pos))


def in_cognitive_domain(space: ProcessSpace, v, tol: float = 1e-7) -> bool:
    return classify_process(space, v, tol).in_cognitive_domain


# ── witness and membership ───────────────────────────────────────────────────

def domain_witness(space: ProcessSpace):
    """
    A process of the cognitive domain (v >= 1, S v >= 0, minimal total flux),
    or None if V_X is empty, i.e. X is not self-maintaining.
    """
    m, n = space.S.shape
    if n == 0:
        return None
    res = linprog(np.ones(n), A_ub=-space.S, b_ub=np.zeros(m),
                  bounds=[(1, None)] * n, method="highs")
    return res.x if res.success else None


def is_self_maintaining(space: ProcessSpace) -> bool:
    return domain_witness(space) is not None


# ── repertoire: F and its complement, certified ──────────────────────────────

@dataclass
class Repertoire:
    """
    overproducible : F, species some process of the domain can net-produce
                     (all of them at once, through `witness`).
    conserved      : X \\ F, species covered by a conservation certificate
                     (`certificate` is a y >= 0 with y^T S <= 0 whose support
                     is exactly X \\ F).
    witness        : v >= 0, S v >= 0 with (S v)_s >= 1 for every s in F.
    """
    overproducible: tuple
    conserved: tuple
    witness: np.ndarray
    certificate: np.ndarray


def repertoire(space: ProcessSpace) -> Repertoire:
    t_op, v = overproducible_support(space.S)
    t_cons, y = conservation_support(space.S)
    if t_op is None or t_cons is None:
        raise RuntimeError("support LP failed")
    in_f, in_c = t_op > 0.5, t_cons > 0.5
    if np.any(in_f == in_c):
        bad = space.names(in_f == in_c)
        warnings.warn(f"repertoire: primal/dual supports not complementary on {bad} "
                      f"(numerical trouble; Proposition A guarantees complementarity)",
                      RuntimeWarning, stacklevel=2)
    return Repertoire(space.names(in_f), space.names(in_c), v, y)


# ── conservation laws (the precarious core) ──────────────────────────────────

@dataclass
class ConservationLaw:
    """y >= 0 with y^T S <= 0 (= 0 on an organization). `coefficients` maps
    species to y_s (rationalised); `support` lists them."""
    coefficients: dict
    support: tuple

    def __str__(self):
        terms = [f"{'' if c == 1 else str(c) + '·'}{s}" for s, c in self.coefficients.items()]
        return " + ".join(terms)


def _rationalise(y: np.ndarray, max_den: int = 1000) -> list[Fraction]:
    fr = [Fraction(float(x)).limit_denominator(max_den) if abs(x) > 1e-9 else Fraction(0) for x in y]
    den = lcm(*[f.denominator for f in fr if f]) if any(fr) else 1
    ints = [f * den for f in fr]
    g = 0
    from math import gcd
    for f in ints:
        g = gcd(g, int(f))
    return [f / g for f in ints] if g else ints


def conservation_laws(space: ProcessSpace) -> list[ConservationLaw]:
    """
    A list of conservation laws whose supports cover X \\ F. Each is obtained
    as a vertex of {y >= 0, y^T S <= 0, y_s = 1} minimising sum(y) for some
    still-uncovered species s, which tends to give minimal (moiety-like)
    supports; the list is a cover, not a canonical basis.
    """
    m, n = space.S.shape
    t, _ = conservation_support(space.S)
    uncovered = [i for i in range(m) if t is not None and t[i] > 0.5]
    laws = []
    while uncovered:
        s = uncovered[0]
        A_eq = np.zeros((1, m)); A_eq[0, s] = 1.0
        res = linprog(np.ones(m), A_ub=space.S.T, b_ub=np.zeros(n), A_eq=A_eq, b_eq=[1.0],
                      bounds=[(0, None)] * m, method="highs")
        if not res.success:
            uncovered.pop(0)
            continue
        coeffs = _rationalise(res.x)
        support = [i for i in range(m) if coeffs[i] != 0]
        law = ConservationLaw({space.species[i]: coeffs[i] for i in support},
                              tuple(space.species[i] for i in support))
        laws.append(law)
        uncovered = [i for i in uncovered if i not in support]
    return laws


# ── exact extreme rays (small networks) ──────────────────────────────────────

def elementary_modes(space: ProcessSpace, max_rays: int = 20000) -> np.ndarray:
    """
    Extreme rays of the closed cognitive cone {v >= 0, S v >= 0}: the
    elementary self-maintaining modes. Exact double-description method in
    rational arithmetic, starting from the orthant (rays e_1..e_n) and adding
    the rows of S one at a time, with the combinatorial adjacency test.

    Returns an array (n_rays x n_reactions), each row integer and primitive.
    Intended for small and medium networks: the number of rays can grow
    exponentially (as for elementary flux modes). Raises RuntimeError when
    an intermediate ray set exceeds `max_rays`.
    """
    m, n = space.S.shape
    S = [[Fraction(float(x)).limit_denominator(10**6) for x in row] for row in space.S]
    # each ray: (vector of Fractions, zero set = indices of tight constraints)
    rays = []
    for j in range(n):
        vec = [Fraction(int(i == j)) for i in range(n)]
        rays.append((vec, frozenset(i for i in range(n) if i != j)))
    for k, row in enumerate(S):
        cid = n + k
        val = [sum(a * b for a, b in zip(row, r[0])) for r in rays]
        plus = [i for i, x in enumerate(val) if x > 0]
        minus = [i for i, x in enumerate(val) if x < 0]
        zero = [i for i, x in enumerate(val) if x == 0]
        new = [(rays[i][0], rays[i][1]) for i in plus]
        new += [(rays[i][0], rays[i][1] | {cid}) for i in zero]
        for p in plus:
            zp = rays[p][1]
            for q in minus:
                common = zp & rays[q][1]
                if len(common) < n - 2:
                    continue
                if any(common <= rays[r][1] for r in range(len(rays)) if r not in (p, q)):
                    continue
                vec = [val[p] * b - val[q] * a for a, b in zip(rays[p][0], rays[q][0])]
                # vec = a(p) * r_q - a(q) * r_p  with a(p) > 0 > a(q): tight on cid
                vec = [-x for x in vec] if any(x < 0 for x in vec) else vec
                new.append((vec, common | {cid}))
        rays = new
        if len(rays) > max_rays:
            raise RuntimeError(f"more than {max_rays} rays after row {k}; network too large "
                               f"for exact enumeration")
    out = []
    for vec, _z in rays:
        den = lcm(*[x.denominator for x in vec])
        ints = [int(x * den) for x in vec]
        from math import gcd
        g = 0
        for x in ints:
            g = gcd(g, abs(x))
        out.append([x // g for x in ints])
    return np.array(sorted(out), dtype=float).reshape(-1, n)
