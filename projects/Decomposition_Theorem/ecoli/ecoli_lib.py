"""
ecoli_lib.py -- E. coli reconstructions through organizations, irreducibles
and the E/F/circuit decomposition, under controlled media.

A BiGG model converted by bigg_to_pycot.py encodes one medium: the exchange
reactions that the BiGG default bounds open for uptake appear as inflow
lines "=> 1 X_e".  `load_model(name, medium)` drops every inflow line and
writes one inflow "=> 1 X_e" for each species X of the medium that the model
exchanges, so that every model is analysed on the same media.

`fast_decompose(rn_data, S_full, X)` gives the decomposition of the
semi-organization X with one LP for the non-overproducible set instead of one
LP per species.  It rests on the duality (Gordan): a species s of X is not
overproducible by R_X iff some z >= 0 with z_s > 0 has z^T S_X <= 0.  The
cone of such z is closed under sums, so one LP that maximizes
sum_s min(z_s, 1) returns the union C' of all such supports; then
F = X_full minus C' and the fragile circuits are the dynamical components of
C' minus the catalysts E.
"""
from __future__ import annotations

import os
import re
import sys
import tempfile
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack, identity

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))

from pyCOT.io.functions import read_txt                                  # noqa: E402
from pyCOT.analysis.decomposition import build_full_stoich, so_domain   # noqa: E402
from pyCOT.analysis.decomposition.catalysts import compute_catalysts     # noqa: E402
from pyCOT.analysis.decomposition.circuits import compute_fragile_circuits  # noqa: E402

BIGG = os.path.join(ROOT, "data", "biochemical_databases", "BiGG")

# ---------------------------------------------------------------- media
SALTS = ["pi", "co2", "fe3", "h", "mn2", "fe2", "zn2", "mg2", "ca2", "ni2", "cu2",
         "sel", "cobalt2", "h2o", "mobd", "so4", "nh4", "k", "na1", "cl", "tungs",
         "slnt", "cbl1"]
AMINO = ["ala__L", "arg__L", "asn__L", "asp__L", "cys__L", "gln__L", "glu__L", "gly",
         "his__L", "ile__L", "leu__L", "lys__L", "met__L", "phe__L", "pro__L", "ser__L",
         "thr__L", "trp__L", "tyr__L", "val__L"]
NUCLEO = ["adn", "gsn", "cytd", "uri", "thymd"]
VITAMINS = ["nac", "thm", "pnto__R", "ribflv", "pydxn", "btn", "fol"]

MEDIA = {
    "salts_only":     SALTS + ["o2"],
    "glc_aer":        SALTS + ["glc__D", "o2"],
    "glc_anaer":      SALTS + ["glc__D"],
    "glyc_aer":       SALTS + ["glyc", "o2"],
    "ac_aer":         SALTS + ["ac", "o2"],
    "succ_aer":       SALTS + ["succ", "o2"],
    "glyc_fum_anaer": SALTS + ["glyc", "fum"],
    "glc_no3_anaer":  SALTS + ["glc__D", "no3"],
    "rich_aer":       SALTS + ["glc__D", "o2"] + AMINO + NUCLEO + VITAMINS,
}

_INFLOW = re.compile(r"^\S+:\s*=>")
_EXCH = re.compile(r"^\S+:\s*(?:1 (\S+)_e\s*=>\s*|=>\s*1 (\S+)_e\s*);\s*EX_")


def model_path(name: str) -> str:
    return os.path.join(BIGG, f"bigg_{name}.txt")


def exchanged(name: str) -> set[str]:
    """BiGG base ids X with an exchange reaction 'X_e =>' or '=> X_e' in the model."""
    out = set()
    for line in open(model_path(name), encoding="utf-8"):
        m = _EXCH.match(line.strip())
        if m:
            out.add(m.group(1) or m.group(2))
    return out


def default_medium(name: str) -> list[str]:
    out = []
    for line in open(model_path(name), encoding="utf-8"):
        line = line.strip()
        if _INFLOW.match(line):
            m = re.match(r"^\S+:\s*=>\s*1 (\S+?)_([a-z]+)\s*;", line)
            if m:
                out.append(f"{m.group(1)}_{m.group(2)}")
    return out


def load_model(name: str, medium: str | list[str] | None = None):
    """Read bigg_<name>.txt; with a medium, replace its inflows by the medium.

    Returns (rn, used, missing): the species of the medium given an inflow and
    those the model does not exchange.
    """
    if medium is None:
        return read_txt(model_path(name)), default_medium(name), []
    species = MEDIA[medium] if isinstance(medium, str) else list(medium)
    ex = exchanged(name)
    used = [s for s in species if s in ex]
    missing = [s for s in species if s not in ex]
    lines = [l for l in open(model_path(name), encoding="utf-8")
             if not _INFLOW.match(l.strip())]
    lines += [f"IN_{s}:  => 1 {s}_e; EX_{s}_e (medium inflow)\n" for s in used]
    fd, tmp = tempfile.mkstemp(suffix=".txt")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.writelines(lines)
    try:
        rn = read_txt(tmp)
    finally:
        os.remove(tmp)
    return rn, used, missing


def reaction_descriptions(name: str) -> dict[str, str]:
    desc = {}
    for line in open(model_path(name), encoding="utf-8"):
        m = re.match(r"(\S+):.*?;\s*(.*)", line.strip())
        if m:
            desc[m.group(1)] = m.group(2)
    return desc


# ---------------------------------------------------------------- decomposition
def max_conserved_support(S: np.ndarray, fixed_zero: list[int]) -> np.ndarray:
    """Rows s for which some z >= 0, z_s > 0, z^T S <= 0 exists.

    LP: max sum t  s.t.  S^T z <= 0,  0 <= t_s <= z_s,  t_s <= 1,  z >= 0,
    z_s = 0 for s in fixed_zero.  Returns a boolean vector over the rows.
    """
    m, n = S.shape
    if m == 0:
        return np.zeros(0, dtype=bool)
    St = csr_matrix(S.T)
    I = identity(m, format="csr")
    Z = csr_matrix((n, m))
    # variables [z (m), t (m)]
    A_ub = vstack([hstack([St, Z]), hstack([-I, I])]).tocsr()
    b_ub = np.zeros(n + m)
    bz = [(0, None)] * m
    for s in fixed_zero:
        bz[s] = (0, 0)
    bounds = bz + [(0, 1)] * m
    c = np.r_[np.zeros(m), -np.ones(m)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"conservation LP failed: {res.message}")
    return res.x[m:] > 1e-7


class Decomp:
    __slots__ = ("X", "E", "F", "circuits", "n_RX", "is_org", "seconds")

    def __repr__(self):
        pc = lambda m: bin(m).count("1")
        return (f"Decomp(|X|={pc(self.X)}, |E|={pc(self.E)}, |F|={pc(self.F)}, "
                f"circuits={sorted((c.size() for c in self.circuits), reverse=True)}, "
                f"org={self.is_org})")


def fast_decompose(rn_data, S_full: np.ndarray, X: int) -> Decomp:
    t = time.perf_counter()
    dom = so_domain(X, rn_data, S_full)
    e_mask = compute_catalysts(dom)
    # E0 rows stay in the LP (they must not be net consumed), as in
    # decomposition.overproduction; E0 itself is in F by definition
    cons = max_conserved_support(dom.S, [])
    c_full = 0
    for i, s in enumerate(dom.sp_indices):
        if cons[i]:
            c_full |= 1 << s
    f_mask = (dom.X_full_mask & ~c_full) | (rn_data.E0_mask & dom.X_full_mask)
    circuits = compute_fragile_circuits(dom, rn_data, e_mask, f_mask)
    d = Decomp()
    d.X, d.E, d.F, d.circuits = dom.X_full_mask, e_mask, f_mask, circuits
    d.n_RX = len(dom.R_X)
    d.is_org = all(c.is_self_maintaining for c in circuits)
    d.seconds = time.perf_counter() - t
    return d


def is_closed(rn_data, X_full: int) -> bool:
    return all((p & ~X_full) == 0 for s, p in zip(rn_data.supp_raw, rn_data.prod_raw)
               if (s & ~X_full) == 0)


def prune_to_organization(rn_data, S_full: np.ndarray, X: int, max_rounds: int = 50):
    """Remove the species of failing circuits until none fails.

    A reaction of R_X that produces a species of a fragile circuit D consumes
    a species of D (a reaction fed by E and F only makes overproducible
    products, and a reactant in another circuit would connect the two), so
    X minus the failing circuits is closed; when no circuit fails, the set is
    an organization (Theorem 2.16).  Returns (O*, final Decomp, rounds), O*
    a quotiented mask (E0 excluded).
    """
    E0 = rn_data.E0_mask
    rounds = []
    for _ in range(max_rounds):
        d = fast_decompose(rn_data, S_full, X)
        fail = 0
        for c in d.circuits:
            if not c.is_self_maintaining:
                fail |= c.species_mask
        rounds.append(bin(fail).count("1"))
        if not fail:
            return X & ~E0, d, rounds
        X = (X | E0) & ~fail & ~E0
        assert is_closed(rn_data, X | E0), "pruned set not closed"
    raise RuntimeError("pruning did not converge")


def max_support_flux(S: np.ndarray) -> np.ndarray:
    """v >= 0 with S v >= 0 of maximal support (LP: max sum min(v_r, 1))."""
    m, n = S.shape
    if n == 0:
        return np.zeros(0)
    Sm = csr_matrix(S)
    I = identity(n, format="csr")
    Z = csr_matrix((m, n))
    # variables [v (n), t (n)]:  -S v <= 0 ;  t - v <= 0
    A_ub = vstack([hstack([-Sm, Z]), hstack([-I, I])]).tocsr()
    b_ub = np.zeros(m + n)
    bounds = [(0, None)] * n + [(0, 1)] * n
    c = np.r_[np.zeros(n), -np.ones(n)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"support LP failed: {res.message}")
    return res.x[:n]


def greatest_organization(rn_data, S_full: np.ndarray, X: int, max_rounds: int = 1000):
    """The greatest organization contained in the closed set X, if there is one.

    Invariant: Y contains every organization O within X.  Each round removes
    species that no organization within Y can contain:
      (a) species not touched by R_live, the support of a maximal-support
          self-maintaining flux of R_Y.  O's own flux (positive on R_O) is a
          self-maintaining flux of R_Y, because O is closed, so R_O lies in
          R_live and O lies in the species R_live touches;
      (b) the only non-inflow reactant of a blocked reaction of R_Y (if O held
          it, the reaction would be in R_O, hence live);
      (c) the only non-inflow reactant of a reaction whose support lies in Y
          and which produces outside Y (O is closed).
    At a fixed point with nothing blocked and Y closed, Y is an organization
    holding every organization within X: the greatest one.  Otherwise some
    blocked or escaping reaction has two or more non-inflow reactants, every
    organization misses one of them, and a greatest organization need not
    exist (several maximal ones); org=None and the reactions are returned.
    Returns dict(org, candidate, blocked, escaping, rounds) (masks quotiented).
    """
    E0 = rn_data.E0_mask
    Y = X | E0
    rounds = 0
    while rounds < max_rounds:
        rounds += 1
        dom = so_domain(Y & ~E0, rn_data, S_full)
        v = max_support_flux(dom.S)
        T = E0
        blocked = []
        for r, x in zip(dom.R_X, v):
            if x > 1e-9:
                T |= rn_data.supp_raw[r] | rn_data.prod_raw[r]
            else:
                blocked.append(r)
        escaping = [r for r in dom.R_X if rn_data.prod_raw[r] & ~Y]
        forced = 0
        for r in blocked + escaping:
            q = rn_data.supp_raw[r] & ~E0
            if q and q & (q - 1) == 0:
                forced |= q
        newY = (T & Y) & ~forced
        if newY != Y:
            Y = newY
            continue
        bad = blocked or escaping
        return {"org": None if bad else Y & ~E0, "candidate": Y & ~E0,
                "blocked": blocked, "escaping": escaping, "rounds": rounds}
    raise RuntimeError("greatest_organization did not converge")


def _reduce(rn_data, S_full, Y):
    """Fixed point of the forced deletions (a)-(c) of greatest_organization.
    Y includes E0.  Returns (Y, stuck reactions)."""
    E0 = rn_data.E0_mask
    while True:
        dom = so_domain(Y & ~E0, rn_data, S_full)
        v = max_support_flux(dom.S)
        T = E0
        blocked = []
        for r, x in zip(dom.R_X, v):
            if x > 1e-9:
                T |= rn_data.supp_raw[r] | rn_data.prod_raw[r]
            else:
                blocked.append(r)
        escaping = [r for r in dom.R_X if rn_data.prod_raw[r] & ~Y]
        forced = 0
        for r in blocked + escaping:
            q = rn_data.supp_raw[r] & ~E0
            if q and q & (q - 1) == 0:
                forced |= q
        newY = (T & Y) & ~forced
        if newY == Y:
            return Y, sorted(set(blocked) | set(escaping))
        Y = newY


def maximal_organizations(rn_data, S_full: np.ndarray, X: int, *, max_nodes: int = 2000,
                          largest_only: bool = False):
    """All maximal (non-empty) organizations contained in the closed set X.

    _reduce removes species no organization can hold.  If reactions stay
    stuck (blocked, or producing outside Y, with two or more non-inflow
    reactants), every organization misses a reactant of the first one, so we
    branch on which reactant to drop: the least consumed one first, so that
    large organizations are found early, and a branch whose set lies inside
    an organization already found is cut.  Exact when complete=True.
    largest_only: branch and bound for the largest maximal set(s) only (a
    branch whose set is no larger than the best found is cut).
    Returns (list of quotiented masks, complete, nodes).
    """
    E0 = rn_data.E0_mask
    found: list[int] = []
    nodes = 0
    complete = True
    n_cons = {}

    def consumers(sp, Y):
        return sum(1 for s in rn_data.supp_raw if (s >> sp) & 1 and (s & ~Y) == 0)

    best = [0]

    def rec(Y):
        nonlocal nodes, complete
        if largest_only and bin(Y & ~E0).count("1") < best[0]:
            return
        if any((Y & ~E0) & ~f == 0 for f in found):
            return
        nodes += 1
        if nodes > max_nodes:
            complete = False
            return
        Y, stuck = _reduce(rn_data, S_full, Y)
        core = Y & ~E0
        if core == 0 or any(core & ~f == 0 for f in found):
            return
        if largest_only and bin(core).count("1") < best[0]:
            return
        if not stuck:
            found[:] = [f for f in found if f & ~core]
            found.append(core)
            k = bin(core).count("1")
            if largest_only and k > best[0]:
                best[0] = k
                found[:] = [f for f in found if bin(f).count("1") >= k]
            return
        r = min(stuck, key=lambda r: bin(rn_data.supp_raw[r] & ~E0).count("1"))
        q = rn_data.supp_raw[r] & ~E0
        cands = [i for i in range(q.bit_length()) if (q >> i) & 1]
        cands.sort(key=lambda i: consumers(i, Y))
        for i in cands:
            rec(Y & ~(1 << i))

    rec(X | E0)
    return found, complete, nodes


def components(rn_data, X: int) -> list[int]:
    """Connected components of X (quotiented) under co-occurrence in the
    reactions of R_X, inflow species removed (pyCOT's SO connectivity)."""
    E0 = rn_data.E0_mask
    X &= ~E0
    Xf = X | E0
    comps: list[int] = []
    for s, p in zip(rn_data.supp_raw, rn_data.prod_raw):
        if s & ~Xf:
            continue
        v = (s | p) & X
        if not v:
            continue
        merged = v
        keep = []
        for c in comps:
            if c & merged:
                merged |= c
            else:
                keep.append(c)
        comps = keep + [merged]
    covered = 0
    for c in comps:
        covered |= c
    rest = X & ~covered
    while rest:
        b = rest & -rest
        comps.append(b)
        rest ^= b
    return comps


def maximal_connected_organizations(rn_data, S_full, X, **kw):
    """Maximal organizations in pyCOT's (connected) sense: the maximal elements
    among the components of the maximal closed self-maintaining sets."""
    found, complete, nodes = maximal_organizations(rn_data, S_full, X, **kw)
    comps = set()
    for f in found:
        comps.update(components(rn_data, f))
    comps = [c for c in comps if not any(c != d and c & ~d == 0 for d in comps)]
    return comps, found, complete, nodes
