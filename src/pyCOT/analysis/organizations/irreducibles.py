"""
irreducibles.py -- the standard computation of semi-organizations and
organizations in pyCOT.

Implements the algorithm of T. Veloz, "Computing irreducible organizations in
reaction networks" (projects/COT_Fundamental_Generators_Exploration/
paper_irreducible_orgs/main_bioinf.tex, Section 2; the statement numbers
below refer to that text).

Definitions (Section 2.1)
-------------------------
E_inflow = clos(emptyset), the inflow closure (rn_data.E0_mask).
A set X of species is
  closed                 if prod(X) is contained in X;
  semi-self-maintaining  if req(X) = supp(X) minus prod(X) is empty;
  connected              (inflow-free) if it is reactive and the graph on
                         X minus E_inflow, two species adjacent when they
                         occur in a common reaction of R_X, is non-empty and
                         connected.
A semi-organization (SO) is closed, semi-self-maintaining and connected; an
organization is a self-maintaining SO (a linear program).
J = the closed, semi-self-maintaining, reactive sets = the joins of SOs; a
finite lattice with bottom E_inflow (Proposition "join"). The lower join of
an SO X is X_* = join of the SOs strictly inside X; X is irreducible if
X_* != X. Irr is the least family of SOs that generates every SO, and every
member of J, by joins (Theorem "Basis"). Elementary SOs are the minimal SOs.

Pipeline
--------
  1. ERCs and ERC hierarchy           erc.compute_ercs, hierarchy.build_hierarchy
  2. live ERCs and X^max              live_ercs (Proposition "max")
  3. Min(E) for every live ERC        minimal_sos (Algorithm 1: one completion
     E != E_inflow                    search shared by all seeds)
  4. Irr = {X in F : X_* != X}        irreducible_sos (Corollary "irr-from-min",
                                      Lemma "restrict")
  5. every SO                         enumerate_sos: the SOs are the joins of
                                      members of F that overlap outside
                                      E_inflow (optional: the output can be
                                      exponential in |Irr|)
  6. organizations                    SelfMaintenanceLP (linear program on the
                                      stoichiometric matrix)
  7. Hasse diagram                    cover_relation, SOLattice

organizations.compute_organizations runs the whole pipeline.

Mask conventions
----------------
Species masks are in the index space of RNData with the species of E_inflow
REMOVED (quotiented), as ERCData.species_mask: add rn_data.E0_mask back to
obtain the species of the set (names, linear program). The ERC E_inflow
itself (species_mask == E0_mask, no minimal support) is live whenever the
network has inflow, but it is never a seed: E_inflow is not an SO. ERC masks:
bit j stands for ercs[j].
"""
from __future__ import annotations

import heapq
import time
from dataclasses import dataclass, field

import numpy as np

from .closure import ClosureSystem
from .max_semiorg import compute_max_semiorganization


def _bits(m: int):
    while m:
        lsb = m & (-m)
        yield lsb.bit_length() - 1
        m &= m - 1


def popcount(m: int) -> int:
    return bin(m).count("1")


class _TimeBudgetExceeded(Exception):
    pass


# ---------------------------------------------------------------------------
# Live ERCs (Proposition "max")
# ---------------------------------------------------------------------------

def inflow_erc_index(ercs, rn_data) -> int | None:
    """Index of the ERC E_inflow (species_mask == E0_mask), or None."""
    if not rn_data.E0_mask:
        return None
    for i, e in enumerate(ercs):
        if e.species_mask == rn_data.E0_mask and not e.min_bases:
            return i
    return None


def live_ercs(ercs) -> tuple[list[int], int]:
    """
    Live ERCs (contained in X^max) and the species mask of X^max, by the
    reduction of Proposition "max": discard every ERC whose requirement is not
    produced by the remaining ERCs, until nothing changes.
    Returns (sorted live ERC indices, species mask of X^max).
    """
    act, _rounds = compute_max_semiorganization(ercs)
    xmax = 0
    for i in act:
        xmax |= ercs[i].species_mask
    return sorted(act), xmax


def minimal_producers(ercs, live) -> dict[int, list[int]]:
    """species bit -> the subset-minimal live ERCs E with the species in prod(E)."""
    producers: dict[int, list[int]] = {}
    for i in live:
        for s in _bits(ercs[i].prod_mask):
            producers.setdefault(s, []).append(i)
    masks = [e.species_mask for e in ercs]
    out: dict[int, list[int]] = {}
    for s, ps in producers.items():
        out[s] = [i for i in ps
                  if not any(j != i and masks[j] & ~masks[i] == 0 and masks[j] != masks[i]
                             for j in ps)]
    return out


# ---------------------------------------------------------------------------
# Algorithm 1: Min(E) for every live ERC, one shared completion search
# ---------------------------------------------------------------------------

@dataclass
class MinimalSOs:
    """
    Output of minimal_sos.

    minimal  : seed ERC index -> set of species masks, Min(E).
    F        : union of the Min(E), the family F of the paper.
    state    : species mask -> ClosureSystem state (S, P, rho, pr) of every
               member of F; P = E(S), the ERCs contained in S.
    stats    : search counters (states, forced steps, branch points, ...).
    complete : False if the time budget cut the search short (then minimal
               and F are subsets of the true ones).
    """
    minimal: dict[int, set[int]]
    F: set[int]
    state: dict[int, tuple]
    stats: dict = field(default_factory=dict)
    complete: bool = True


def minimal_sos(ercs, hier, *, live=None, seeds=None, rn_data=None,
                cs: ClosureSystem | None = None, time_budget_s: float | None = None,
                dominance: bool = True) -> MinimalSOs:
    """
    Algorithm 1 (Section 2.6): Min(E) for every seed E in one best-first
    completion search shared by all seeds.

    * A state is a closed set S generated by ERCs; every distinct S is one
      state, taken from the queue at most once, in increasing size (ties by
      mask value), with a label L(S) = the seeds whose search contains it.
    * Line 4 (pruning): a seed E is removed from L(S) if a known SO Y with
      E contained in Y and Y strictly inside S exists.
    * Lines 7-8 (completion): if S requires species, choose the required
      species s with the fewest live minimal producers not yet in S, and pass
      to the subset-minimal ones among S v E', E' in minprod(s).
    Theorem "Correctness": returns Min(E) for every seed, visiting only
    connected states.

    ercs, hier : compute_ercs / build_hierarchy.
    live       : live ERC indices (default: live_ercs(ercs)).
    seeds      : ERC indices (default: live ERCs except E_inflow; rn_data is
                 then needed to recognize E_inflow).
    """
    if live is None:
        live, _ = live_ercs(ercs)
    live = list(live)
    live_set = set(live)
    alive = 0
    for i in live:
        alive |= ercs[i].species_mask
    dead = ~alive
    if seeds is None:
        e0 = inflow_erc_index(ercs, rn_data) if rn_data is not None else None
        seeds = [i for i in live if i != e0]
    else:
        seeds = [i for i in seeds if i in live_set]
    mp = minimal_producers(ercs, live)
    if cs is None:
        cs = ClosureSystem(ercs, hier)
    masks = [e.species_mask for e in ercs]
    stats = {"states": 0, "forced_steps": 0, "branch_points": 0, "dead_ends": 0,
             "subsumed": 0, "seeds": len(seeds), "label_merges": 0, "dominated": 0,
             "closures": 0}
    rec: dict[int, list] = {}          # S -> [state, label]   (pending states)
    heap: list = []
    for e in seeds:
        st = cs.extend(cs.EMPTY, 1 << e)
        stats["closures"] += 1
        S = st[0]
        if S & dead:
            continue
        r = rec.get(S)
        if r is None:
            rec[S] = [st, 1 << e]
            heapq.heappush(heap, (popcount(S), S))
        else:
            r[1] |= 1 << e
    minimal: dict[int, set] = {e: set() for e in seeds}
    found: list[tuple[int, int]] = []            # (Y, P(Y)) for every SO found
    found_state: dict[int, tuple] = {}
    containing: dict[int, list[int]] = {}        # ERC index -> indices into found
    t0 = time.perf_counter()
    complete = True
    try:
        while heap:
            _, S = heapq.heappop(heap)
            st, L = rec.pop(S)
            _S, P, rho, pr = st
            stats["states"] += 1
            if time_budget_s is not None and stats["states"] % 256 == 0 \
                    and time.perf_counter() - t0 > time_budget_s:
                raise _TimeBudgetExceeded()
            # line 4: drop the seeds contained in a known SO strictly inside S
            for e in _bits(L):
                if not (L >> e & 1):
                    continue
                for k in containing.get(e, ()):
                    Y, PY = found[k]
                    if Y & ~S == 0:            # Y inside S, and Y != S (S not yet found)
                        L &= ~PY
                        break
            rq = rho & ~pr
            if not rq:                          # lines 5-6: S is a semi-organization
                k = len(found)
                found.append((S, P))
                found_state[S] = st
                for j in _bits(P):
                    containing.setdefault(j, []).append(k)
                for e in _bits(L):
                    minimal[e].add(S)
                if not L:
                    stats["subsumed"] += 1
                continue
            if not L:
                stats["subsumed"] += 1
                continue
            best = None                         # line 8: fewest live minimal producers
            for s in _bits(rq):
                c = [m for m in mp.get(s, []) if masks[m] & ~S]
                if best is None or len(c) < len(best):
                    best = c
                    if len(best) <= 1:
                        break
            if not best:
                stats["dead_ends"] += 1
                continue
            stats["forced_steps" if len(best) == 1 else "branch_points"] += 1
            kids = []
            for w in best:
                kst = cs.extend(st, 1 << w)
                stats["closures"] += 1
                if not (kst[0] & dead):
                    kids.append(kst)
            if dominance and len(kids) > 1:     # keep the subset-minimal completions
                ks = [k[0] for k in kids]
                kept = [k for k in kids if not any(o != k[0] and o & ~k[0] == 0 for o in ks)]
                stats["dominated"] += len(kids) - len(kept)
                kids = kept
            for kst in kids:                    # lines 9-10
                r = rec.get(kst[0])
                if r is None:
                    rec[kst[0]] = [kst, L]
                    heapq.heappush(heap, (popcount(kst[0]), kst[0]))
                else:
                    r[1] |= L
                    stats["label_merges"] += 1
    except _TimeBudgetExceeded:
        complete = False
    F: set[int] = set()
    for v in minimal.values():
        F |= v
    state = {X: found_state[X] for X in F}
    return MinimalSOs(minimal=minimal, F=F, state=state, stats=stats, complete=complete)


# ---------------------------------------------------------------------------
# Irreducibles (Corollary "irr-from-min", Lemma "restrict")
# ---------------------------------------------------------------------------

@dataclass
class Irreducibles:
    """
    Output of irreducible_sos. All species masks are members of F.

    irreducible : list of the irreducible SOs, by size.
    elementary  : the irreducibles with no SO strictly inside (atoms of J).
    reducible   : members of F with X_* = X (synergetic joins).
    lower_join  : X -> X_* for every member of F (0 = E_inflow when nothing
                  lies below X).
    novelty     : X -> ERC mask of Nov(X) = E(X) minus E(X_*) (non-zero iff X
                  is irreducible).
    """
    irreducible: list[int]
    elementary: list[int]
    reducible: list[int]
    lower_join: dict[int, int]
    novelty: dict[int, int]


def irreducible_sos(mins: MinimalSOs, cs: ClosureSystem) -> Irreducibles:
    """
    Split F into irreducible and reducible members. By Lemma "restrict",
    X_* = join of the members Y of Min(E), E an ERC contained in X, with Y
    strictly inside X; only those Min(E) are scanned (E(X) is the ERC mask P
    of the state of X).
    """
    order = sorted(mins.F, key=lambda m: (popcount(m), m))
    irreducible, elementary, reducible = [], [], []
    lower: dict[int, int] = {}
    nov: dict[int, int] = {}
    minimal = mins.minimal
    for X in order:
        PX = mins.state[X][1]
        Pbelow = 0
        any_below = False
        seen = set()
        for e in _bits(PX):
            for Y in minimal.get(e, ()):
                if Y != X and Y & ~X == 0 and Y not in seen:
                    seen.add(Y)
                    Pbelow |= mins.state[Y][1]
                    any_below = True
        if any_below:
            J, PJ, _, _ = cs.extend(cs.EMPTY, Pbelow)
        else:
            J, PJ = 0, 0
        lower[X] = J
        nov[X] = PX & ~PJ
        if J == X:
            reducible.append(X)
        else:
            irreducible.append(X)
            if not any_below:
                elementary.append(X)
    return Irreducibles(irreducible=irreducible, elementary=elementary, reducible=reducible,
                        lower_join=lower, novelty=nov)


# ---------------------------------------------------------------------------
# All semi-organizations: overlapping joins of F
# ---------------------------------------------------------------------------

def enumerate_sos(mins: MinimalSOs, cs: ClosureSystem, *, cap: int | None = None,
                  time_budget_s: float | None = None) -> tuple[dict[int, tuple], bool]:
    """
    Every semi-organization, as the smallest family that contains F and the
    join X v Y of each of its members X with each member Y of F that shares a
    species with X (outside E_inflow) and is not contained in X.

    Why this is all of them: an SO X is the join of E(X); every ERC E of X has
    a member of Min(E) inside X, and these members overlap along the
    connected graph of X, so X is reached by joining them one at a time in a
    breadth-first order of their overlaps; each intermediate join is a
    connected member of J, i.e. an SO. Conversely the join of two
    overlapping SOs is in J and connected.

    Hasse diagram for free: if Z covers X among the SOs, then Z = X v Y for
    some Y in F that overlaps X and is not contained in X (Z is connected, so
    a reaction of R_Z has a species of X and a species of Z minus X; its ERC
    E lies in Z and meets X outside E_inflow; take Y in Min(E) inside Z; then
    X < X v Y <= Z). Hence the upper covers of X are the minimal sets among
    the joins X v Y computed here.

    Returns (states, complete, upper):
      states   {species mask: ClosureSystem state} of every SO found;
      complete False when `cap` SOs or `time_budget_s` seconds are exceeded
               (then `upper` is only exact for the SOs already expanded);
      upper    {species mask: list of upper covers}.
    Cost: one incremental closure per (SO, member of F) pair that overlaps.
    """
    gens = sorted(mins.F, key=lambda m: (popcount(m), m))
    gstate = [mins.state[g] for g in gens]
    # species -> generators containing it (overlap candidates)
    by_sp: dict[int, list[int]] = {}
    for k, g in enumerate(gens):
        for s in _bits(g):
            by_sp.setdefault(s, []).append(k)
    out: dict[int, tuple] = {g: mins.state[g] for g in gens}
    upper: dict[int, list[int]] = {}
    frontier = list(gens)
    t0 = time.perf_counter()
    n = 0
    complete = True
    while frontier and complete:
        nxt = []
        for X in frontier:
            stX = out[X]
            cand = set()
            for s in _bits(X):
                cand.update(by_sp.get(s, ()))
            ups = set()
            for k in sorted(cand):
                g = gens[k]
                if g & ~X == 0:
                    continue
                st = cs.extend(stX, gstate[k][1])
                Z = st[0]
                ups.add(Z)
                if Z not in out:
                    out[Z] = st
                    nxt.append(Z)
            upper[X] = _minimal_sets(ups)
            n += 1
            if (cap is not None and len(out) > cap) or (
                    time_budget_s is not None and n % 64 == 0
                    and time.perf_counter() - t0 > time_budget_s):
                complete = False
                break
        frontier = nxt
    for X in out:
        upper.setdefault(X, [])
    return out, complete, upper


def _minimal_sets(sets) -> list[int]:
    """The subset-minimal members of a family of masks."""
    kept: list[int] = []
    for Y in sorted(sets, key=lambda m: (popcount(m), m)):
        if not any(K & ~Y == 0 for K in kept):
            kept.append(Y)
    return kept


# ---------------------------------------------------------------------------
# Hasse diagram
# ---------------------------------------------------------------------------

def cover_relation(masks) -> dict[int, list[int]]:
    """
    X -> its lower covers: the maximal members of `masks` strictly contained
    in X (the Hasse diagram of the family ordered by inclusion).
    Quadratic in the number of sets.
    """
    order = sorted(set(masks), key=lambda m: (popcount(m), m))
    covers: dict[int, list[int]] = {}
    for i, X in enumerate(order):
        below = [Y for Y in order[:i] if Y & ~X == 0]
        kept: list[int] = []
        for Y in reversed(below):                       # largest first
            if not any(Y & ~K == 0 for K in kept):
                kept.append(Y)
        covers[X] = sorted(kept, key=lambda m: (popcount(m), m))
    return covers


def heights(covers: dict[int, list[int]]) -> dict[int, int]:
    """X -> length of the longest chain of the family below X (0 = minimal)."""
    h: dict[int, int] = {}
    for X in sorted(covers, key=lambda m: (popcount(m), m)):
        h[X] = 1 + max((h[Y] for Y in covers[X]), default=-1)
    return h


@dataclass
class SOLattice:
    """
    A family of species masks ordered by inclusion, in the form used by
    pyCOT.analysis.decomposition.decompose_hierarchy:

    nodes      : the masks.
    order_of   : mask -> height (longest chain below; 0 = minimal member).
    parents_of : mask -> lower covers (the members immediately below it).
    children_of: mask -> upper covers.
    """
    nodes: list[int]
    order_of: dict[int, int]
    parents_of: dict[int, list[int]]
    children_of: dict[int, list[int]]

    @classmethod
    def from_masks(cls, masks) -> "SOLattice":
        cov = cover_relation(masks)
        up: dict[int, list[int]] = {X: [] for X in cov}
        for X, ys in cov.items():
            for Y in ys:
                up[Y].append(X)
        nodes = sorted(cov, key=lambda m: (popcount(m), m))
        return cls(nodes=nodes, order_of=heights(cov), parents_of=cov, children_of=up)

    @classmethod
    def from_upper_covers(cls, upper: dict[int, list[int]]) -> "SOLattice":
        """From {mask: upper covers} (as returned by enumerate_sos)."""
        low: dict[int, list[int]] = {X: [] for X in upper}
        for X, zs in upper.items():
            for Z in zs:
                low.setdefault(Z, []).append(X)
        for X in low:
            low[X].sort(key=lambda m: (popcount(m), m))
        up = {X: sorted(upper.get(X, []), key=lambda m: (popcount(m), m)) for X in low}
        nodes = sorted(low, key=lambda m: (popcount(m), m))
        return cls(nodes=nodes, order_of=heights(low), parents_of=low, children_of=up)

    def edges(self) -> list[tuple[int, int]]:
        """(lower, upper) pairs of the Hasse diagram."""
        return [(Y, X) for X in self.nodes for Y in self.parents_of[X]]


# ---------------------------------------------------------------------------
# Definition check (reaction level, independent of ERCs; for tests)
# ---------------------------------------------------------------------------

def is_semiorganization(rn_data, X: int) -> bool:
    """
    Definition "so" checked directly on the reactions: X v E_inflow is
    closed, semi-self-maintaining, reactive, and the graph on X (E_inflow
    removed) of co-occurrence in reactions of R_X is non-empty and connected.
    X is a quotiented mask.
    """
    E0 = rn_data.E0_mask
    X &= ~E0
    if not X:
        return False
    Xf = X | E0
    supp = prod = 0
    edges = []
    for s, p in zip(rn_data.supp_raw, rn_data.prod_raw):
        if s & ~Xf == 0:
            supp |= s
            prod |= p
            v = (s | p) & ~E0
            if v:
                edges.append(v)
    if prod & ~Xf:                       # not closed
        return False
    if supp & ~prod:                     # requires a species
        return False
    if Xf & ~(supp | prod):              # not reactive
        return False
    comp = X & -X
    while True:
        new = comp
        for v in edges:
            if v & new:
                new |= v
        if new == comp:
            return comp == X
        comp = new


# ---------------------------------------------------------------------------
# Self-maintenance (linear program)
# ---------------------------------------------------------------------------

class SelfMaintenanceLP:
    """
    Self-maintenance of species sets of one network, by the linear program of
    self_maintenance.minimize_sv on the columns of the reactions of R_X:
    v_r >= epsilon for r in R_X, sum v = |R_X|, S v >= -margin on the species
    of X. Same program as check_self_maintenance, without building a
    sub-network per set: the stoichiometric matrix is built once (its rows
    and columns follow RNData's indices; see decomposition/bridge.py).

    Call with a quotiented species mask (E_inflow is added). Returns
    (is_self_maintaining, flux) with flux = {reaction name: rate} or None.
    Results are cached.
    """

    def __init__(self, rn, rn_data, *, epsilon: float = 1e-6):
        from .self_maintenance import minimize_sv
        self._minimize = minimize_sv
        self.rn_data = rn_data
        self.S = np.asarray(rn.stoichiometry_matrix(), dtype=float)
        self.epsilon = epsilon
        self.cache: dict[int, tuple[bool, dict | None]] = {}
        self.calls = 0
        self.seconds = 0.0

    def reactions_of(self, X: int) -> list[int]:
        """R_X: reactions whose support lies in X v E_inflow (inflow included)."""
        Xf = X | self.rn_data.E0_mask
        return [r for r, s in enumerate(self.rn_data.supp_raw) if s & ~Xf == 0]

    def __call__(self, X: int) -> tuple[bool, dict | None]:
        Xf = X | self.rn_data.E0_mask
        hit = self.cache.get(Xf)
        if hit is not None:
            return hit
        t = time.perf_counter()
        rows = list(_bits(Xf))
        cols = self.reactions_of(X)
        if not rows or not cols:
            res = (False, None)
        else:
            ok, v = self._minimize(self.S[np.ix_(rows, cols)], epsilon=self.epsilon)
            names = self.rn_data.reaction_names
            res = (True, {names[r]: float(x) for r, x in zip(cols, v)}) if ok else (False, None)
        self.cache[Xf] = res
        self.calls += 1
        self.seconds += time.perf_counter() - t
        return res
