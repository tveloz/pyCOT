"""
cone.py — Exact computation of the cognitive cone of a semi-organization,
constructively from the Decomposition Theorem.

Objects (X a semi-organization, S its matrix on X x R_X):

  closed cognitive cone  C = { v >= 0 : S v >= 0 }  (pointed polyhedral cone)
  elementary modes       the extreme rays of C; each is either
                           stationary      S e = 0   (elementary flux modes of X)
                           overproducing   S e >= 0, S e != 0
  cognitive domain       V_X = C ∩ {v > 0} = the nonnegative combinations of
                         elementary modes whose supports together cover R_X;
                         nonempty iff X is an organization.
  overproduction cone    K = S·C, supported on F.

Constructive method. Let F be the maximal overproducible set. On C every row
of X \\ F vanishes identically (those species are never net-produced), so

        C = { v >= 0 :  S_{X\\F} v = 0,  S_F v >= 0 }.

Catalyst rows are zero and drop out. The equality system S_{X\\F} v = 0 is
block-diagonal: grouping the remaining (fragile) rows into the connected
components of their row–reaction incidence gives blocks b with their own
reactions R_b, and reactions outside every R_b are free. Hence

        { v >= 0 : S_{X\\F} v = 0 } = prod_b K_b  x  R_+^{R_free},
        K_b = { u >= 0 on R_b : S_{D_b} u = 0 }   (local circuit cones),

whose extreme rays are the union of the (padded) rays of the K_b and the unit
vectors of free reactions. C is then obtained from this product by adding
only the |F| overproduction inequalities. The blocks coincide with the
fragile circuits of the Decomposition Theorem unless a feeding reaction
couples two circuits, in which case they are merged. A block whose local
rays do not cover R_b certifies that X is not an organization (the cone
form of Theorem 2.16).

Engine: double description in exact integer arithmetic, rows processed as
equalities or inequalities, combinatorial adjacency test with bit-packed zero
sets, and the rank bound |Z(p) ∩ Z(q)| >= dim - 2.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd, lcm
import time

import numpy as np
from scipy.optimize import linprog

from .space import ProcessSpace
from pyCOT.analysis.decomposition.overproduction import (overproducible_support,
                                                           conservation_support)


# ── exact double description ─────────────────────────────────────────────────

def _integer_rows(S: np.ndarray) -> list[list[int]]:
    rows = []
    for row in S:
        fr = [Fraction(float(x)).limit_denominator(10**6) for x in row]
        den = lcm(*[f.denominator for f in fr]) if fr else 1
        rows.append([int(f * den) for f in fr])
    return rows


def _primitive(vec: list[int]) -> tuple:
    g = 0
    for x in vec:
        g = gcd(g, x)
    return tuple(x // g for x in vec) if g > 1 else tuple(vec)


class _DD:
    """
    Double description of a pointed cone in R^n. Constraint ids: 0..n-1 are
    the orthant constraints v_j >= 0; inequality rows get ids n, n+1, ...
    Equalities are never recorded in zero sets (they are tight everywhere).
    """

    def __init__(self, n: int, n_ineq_max: int, rays=None, zeros=None, max_rays=200000):
        self.n = n
        self.n_ids = n + n_ineq_max
        self.n_words = (self.n_ids + 63) // 64
        self.next_id = n
        self.max_rays = max_rays
        if rays is None:   # orthant
            rays = [tuple(int(i == j) for i in range(n)) for j in range(n)]
            zeros = [sum(1 << i for i in range(n) if i != j) for j in range(n)]
        self.rays = list(rays)
        self.zeros = list(zeros)
        self.dim = self._rank()

    def _rank(self) -> int:
        if not self.rays:
            return 0
        return int(np.linalg.matrix_rank(np.array(self.rays, dtype=float)))

    def _packed(self, zeros):
        arr = np.zeros((len(zeros), self.n_words), dtype=np.uint64)
        mask = (1 << 64) - 1
        for i, z in enumerate(zeros):
            for w in range(self.n_words):
                arr[i, w] = (z >> (64 * w)) & mask
        return arr

    def add(self, row: list[int], equality: bool):
        cid = None if equality else self.next_id
        if not equality:
            self.next_id += 1
        val = [sum(a * b for a, b in zip(row, r) if a) for r in self.rays]
        plus = [i for i, x in enumerate(val) if x > 0]
        minus = [i for i, x in enumerate(val) if x < 0]
        zero = [i for i, x in enumerate(val) if x == 0]
        bit = 0 if cid is None else (1 << cid)
        new_rays, new_zeros = [], []
        for i in zero:
            new_rays.append(self.rays[i]); new_zeros.append(self.zeros[i] | bit)
        if not equality:
            for i in plus:
                new_rays.append(self.rays[i]); new_zeros.append(self.zeros[i])
        if plus and minus:
            packed = self._packed(self.zeros)
            need = self.dim - 2
            mask = (1 << 64) - 1
            for p in plus:
                zp = self.zeros[p]
                for q in minus:
                    common = zp & self.zeros[q]
                    if bin(common).count("1") < need:
                        continue
                    cw = np.array([(common >> (64 * w)) & mask for w in range(self.n_words)],
                                  dtype=np.uint64)
                    # rays whose zero set contains `common`: p and q always do
                    if int(np.all((packed & cw) == cw, axis=1).sum()) > 2:
                        continue
                    a, b = val[p], -val[q]           # a > 0, b > 0
                    vec = [a * y + b * x for x, y in zip(self.rays[p], self.rays[q])]
                    new_rays.append(_primitive(vec))
                    new_zeros.append(common | bit)
                    if len(new_rays) > self.max_rays:
                        raise RuntimeError(f"more than {self.max_rays} rays; cone too large "
                                           f"for exact enumeration")
        self.rays, self.zeros = new_rays, new_zeros
        self.dim = self._rank()


def _order_rows(rows: list[list[int]], rays) -> list[int]:
    """Process first the rows that split the current rays least (|+|·|-|)."""
    scores = []
    for k, row in enumerate(rows):
        vals = [sum(a * b for a, b in zip(row, r) if a) for r in rays]
        scores.append((sum(v > 0 for v in vals) * sum(v < 0 for v in vals), k))
    return [k for _, k in sorted(scores)]


# ── result ───────────────────────────────────────────────────────────────────

@dataclass
class CircuitBlock:
    """A block of the fragile equality system and its local cone K_b."""
    species: tuple
    reactions: tuple
    rays: np.ndarray            # local elementary balanced modes (on `reactions`)
    covers: bool                # union of supports == reactions


@dataclass
class CognitiveCone:
    """
    rays          : elementary modes (k x |R_X|), integer, primitive.
    stationary    : bool per ray, S e = 0.
    overproduced  : species with (S e)_s > 0, per ray.
    F, conserved  : the repertoire split of X (overproducible / X \\ F).
    catalysts     : zero rows of S.
    blocks        : fragile equality blocks with their local cones.
    free          : reactions touching no fragile row.
    is_organization : union of ray supports == R_X (V_X nonempty).
    stats         : sizes and timings.
    """
    space: ProcessSpace
    rays: np.ndarray
    stationary: np.ndarray
    overproduced: list
    F: tuple
    conserved: tuple
    catalysts: tuple
    blocks: list
    free: tuple
    is_organization: bool
    stats: dict = field(default_factory=dict)

    @property
    def n_rays(self) -> int:
        return self.rays.shape[0]

    def interior_point(self):
        """A process of V_X (sum of all modes), or None if V_X is empty."""
        if not self.is_organization:
            return None
        return self.rays.sum(axis=0)

    def contains(self, v, tol: float = 1e-9) -> bool:
        """v in the closed cone C (checked by LP on the generators)."""
        v = np.asarray(v, dtype=float)
        res = linprog(np.zeros(self.n_rays), A_eq=self.rays.T, b_eq=v,
                      bounds=[(0, None)] * self.n_rays, method="highs")
        return bool(res.success)

    def indispensable(self) -> list[int]:
        """Modes that are the only ones running some reaction: every process of
        the cognitive domain uses them."""
        out = set()
        for j in range(self.rays.shape[1]):
            users = np.flatnonzero(self.rays[:, j] > 0)
            if len(users) == 1:
                out.add(int(users[0]))
        return sorted(out)

    def overproduction_generators(self) -> np.ndarray:
        """Extreme rays of K = S·C (redundant images removed by LP)."""
        imgs = []
        for e in self.rays[~self.stationary]:
            w = self.space.S @ e
            w = w / np.abs(w).max()
            if not any(np.allclose(w, u) for u in imgs):
                imgs.append(w)
        keep = []
        for i, w in enumerate(imgs):
            others = [u for j, u in enumerate(imgs) if j != i]
            if not others:
                keep.append(w); continue
            res = linprog(np.zeros(len(others)), A_eq=np.array(others).T, b_eq=w,
                          bounds=[(0, None)] * len(others), method="highs")
            if not res.success:
                keep.append(w)
        return np.array(keep).reshape(-1, self.space.n_species)

    def summary(self) -> str:
        n_st = int(self.stationary.sum())
        return (f"|X|={self.space.n_species} |R_X|={self.space.n_reactions} |F|={len(self.F)} "
                f"|E|={len(self.catalysts)} blocks={len(self.blocks)} free={len(self.free)} | "
                f"modes={self.n_rays} (stationary {n_st}, overproducing {self.n_rays - n_st}) | "
                f"organization={self.is_organization}")


# ── main entry points ────────────────────────────────────────────────────────

def _split(space: ProcessSpace):
    S = space.S
    t_op, _ = overproducible_support(S)
    t_c, _ = conservation_support(S)
    in_f = t_op > 0.5
    if np.any(in_f == (t_c > 0.5)):
        raise RuntimeError("primal/dual supports not complementary (Proposition A); "
                           "numerical trouble")
    catalysts = ~np.any(S != 0, axis=1)
    fragile = ~in_f & ~catalysts
    return in_f, catalysts, fragile


def _blocks(S: np.ndarray, fragile: np.ndarray):
    """Connected components of the (fragile row)–reaction incidence of S."""
    rows = list(np.flatnonzero(fragile))
    parent = {r: r for r in rows}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for j in range(S.shape[1]):
        touched = [r for r in rows if S[r, j] != 0]
        for r in touched[1:]:
            parent[find(r)] = find(touched[0])
    groups = {}
    for r in rows:
        groups.setdefault(find(r), []).append(r)
    out = []
    for rs in groups.values():
        cols = sorted({j for j in range(S.shape[1]) for r in rs if S[r, j] != 0})
        out.append((sorted(rs), cols))
    return out


def cognitive_cone(space: ProcessSpace, method: str = "constructive",
                   max_rays: int = 200000) -> CognitiveCone:
    """
    Exact elementary modes of the closed cognitive cone of X.

    method = 'constructive' : decomposition-based (local circuit cones, then
                              the |F| overproduction inequalities).
             'direct'       : double description on all rows of S as
                              inequalities (independent oracle).
    """
    t0 = time.perf_counter()
    S = space.S
    m, n = S.shape
    in_f, catalysts, fragile = _split(space)
    rows_int = _integer_rows(S)
    blocks_out, stats = [], {}

    if method == "direct":
        dd = _DD(n, m, max_rays=max_rays)
        for k in _order_rows([rows_int[i] for i in range(m)], dd.rays):
            dd.add(rows_int[k], equality=False)
        rays = dd.rays
    elif method == "constructive":
        rays_init, zeros_init = [], []
        covered_cols = set()
        for rs, cols in _blocks(S, fragile):
            local_rows = [[rows_int[r][j] for j in cols] for r in rs]
            ddb = _DD(len(cols), 0, max_rays=max_rays)
            for k in _order_rows(local_rows, ddb.rays):
                ddb.add(local_rows[k], equality=True)
            loc = np.array(ddb.rays, dtype=float).reshape(-1, len(cols))
            covers = bool(loc.size) and bool(np.all(loc.sum(axis=0) > 0))
            blocks_out.append(CircuitBlock(tuple(space.species[r] for r in rs),
                                           tuple(space.reactions[j] for j in cols), loc, covers))
            for ray in ddb.rays:
                full = [0] * n
                for c, x in zip(cols, ray):
                    full[c] = x
                rays_init.append(tuple(full))
                zeros_init.append(sum(1 << j for j in range(n) if full[j] == 0))
            covered_cols |= set(cols)
        free = [j for j in range(n) if j not in covered_cols]
        for j in free:
            rays_init.append(tuple(int(i == j) for i in range(n)))
            zeros_init.append(sum(1 << i for i in range(n) if i != j))
        stats["local_modes"] = sum(b.rays.shape[0] for b in blocks_out)
        t1 = time.perf_counter()
        f_rows = [rows_int[i] for i in np.flatnonzero(in_f)]
        dd = _DD(n, len(f_rows), rays_init, zeros_init, max_rays=max_rays)
        for k in _order_rows(f_rows, dd.rays):
            dd.add(f_rows[k], equality=False)
        rays = dd.rays
        stats["t_local_s"] = t1 - t0
    else:
        raise ValueError("method must be 'constructive' or 'direct'")

    R = np.array(sorted(rays), dtype=float).reshape(-1, n)
    SV = R @ S.T
    stationary = np.all(SV == 0, axis=1) if R.size else np.zeros(0, bool)
    overproduced = [space.names(row > 0) for row in SV]
    is_org = bool(R.size) and bool(np.all(R.sum(axis=0) > 0))
    stats["t_total_s"] = time.perf_counter() - t0
    free_names = tuple(space.reactions[j] for j in range(n)
                       if method == "constructive" and j not in
                       {space.reactions.index(r) for b in blocks_out for r in b.reactions})
    return CognitiveCone(space, R, stationary, overproduced, space.names(in_f),
                         space.names(~in_f), space.names(catalysts), blocks_out,
                         free_names, is_org, stats)


def response_polyhedron(space: ProcessSpace, d, max_rays: int = 200000):
    """
    U(d) = { v >= 0 : S v + d >= 0 } = conv(minimal responses) + C, by
    homogenisation: the extreme rays (v, t) of { (v, t) >= 0 : S v + t d >= 0 }
    with t > 0 give the vertices (minimal responses, scaled to t = 1), those
    with t = 0 the elementary modes. Returns (vertices, modes).
    """
    d = space.species_vector(d)
    S_h = np.hstack([space.S, d.reshape(-1, 1)])
    m, n1 = S_h.shape
    rows = _integer_rows(S_h)
    dd = _DD(n1, m, max_rays=max_rays)
    for k in _order_rows(rows, dd.rays):
        dd.add(rows[k], equality=False)
    R = np.array(dd.rays, dtype=float).reshape(-1, n1)
    t = R[:, -1]
    vertices = R[t > 0, :-1] / t[t > 0, None]
    modes = R[t == 0, :-1]
    return vertices, modes
