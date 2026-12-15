r"""
centler_constructive.py -- reimplementation of the constructive algorithm of
Centler, Kaleta, Speroni di Fenizio & Dittrich, "Computing chemical
organizations in biological networks", Bioinformatics 24:1611 (2008),
Section 3 ("Algorithm I") and its Supplementary Material (Sections 1.1-1.3),
used as the competitor in benchmarks/compare_centler.py.

Their tool is written in Java (2008) and C/MPI (2010); this is a Python
reimplementation on the same bitmask closure primitives as our engine, so a
comparison measures the algorithms, not the languages.

Main text, Section 3 (computeSemiOrganizations):

  SOsToCheck <- {closure({})}
  while SOsToCheck is not empty:
      current <- the smallest set in SOsToCheck
      SOsToCheck <- SOsToCheck u SOsDirectlyAbove(current) minus processed
      remove current; mark it processed            (hash of processed sets)

  SOsDirectlyAbove(so): SOsDirectlyAboveContaining(so, {x}) for every species
      x not in so.

  SOsDirectlyAboveContaining(so, X):
      C <- closure(so u X)
      if C is semi-self-maintaining: return {C}
      U <- species consumed but not produced in C
      for every P in producerSets(U):
          collect SOsDirectlyAboveContaining(so, X u P)

Supplement 1.1, producerSets(U): for every s in U, productionSets_s = the
  educt sets of the reactions that produce s; the result is the set of all
  unions that take exactly one member of productionSets_s for every s in U
  (no minimality filter).

Supplement 1.2, ConnectedSOsDirectlyAbove(so) (connected variant): if so is
  empty, the usable sets are the singletons {s}; otherwise, for every
  reaction whose educts are not all in so and which involves (as educt or
  product) a species of so, educts(reaction) \ so is a usable set; the result
  is the union of SOsDirectlyAboveContaining(so, set) over the usable sets.

Supplement 1.3, all semi-organizations from the connected ones
  (centler_via_connected): O_init = connected semi-organizations of the
  network; O_wo = connected semi-organizations of the network without its
  inflow reactions (= O_init when there is no inflow); every union of exactly
  one member of O_init with any subfamily of O_wo is tested for closure and
  semi-self-maintenance (|O_init| * 2^|O_wo| combinations; a union already
  tested is not tested again).

Connectivity in their sense (connected_centler): two species of O are directly
  connected if they occur in a common reaction whose educts lie in O; input
  species (products of inflow reactions) are all connected to each other; O
  is connected if this graph on O is connected (the empty set is connected).
  For networks without inflow this is the connectivity of the paper (graph
  Gamma_X on X \ E_empty); with inflow it is not, so connected sets are
  compared only on networks without inflow.

Convention shared with our engine: a species is consumed by a reaction if it
is an educt, produced if it is a product, and C is semi-self-maintaining if
supp(R_C) is contained in prod(R_C). (Centler et al. use net stoichiometric
coefficients; the masks of RNData carry no coefficients, and the same
convention on both sides makes both compute the same sets.) With this
convention Step 1 enumerates the closed semi-self-maintaining sets, a
superset of the lattice J of the paper (J = those with prod(R_C) = C).

Masks are raw species masks (E_empty included); compare_centler.py converts.
"""
import heapq
import time
from itertools import product


class BudgetExceeded(Exception):
    pass


class Network:
    """Raw reactions of an RNData with an incremental closure that tracks
    the supports and products of the fired reactions."""

    def __init__(self, rn, drop_inflow: bool = False):
        self.n = rn.n_species
        R = [(sp, pp) for sp, pp in zip(rn.supp_raw, rn.prod_raw) if not (drop_inflow and sp == 0)]
        self.supp = [sp for sp, _ in R]
        self.prod = [pp for _, pp in R]
        self.inputs = 0
        for sp, pp in R:
            if sp == 0:
                self.inputs |= pp
        self.full = (1 << self.n) - 1
        self.by_sp = [[] for _ in range(self.n)]
        for r, s in enumerate(self.supp):
            m = s
            while m:
                b = m & -m
                self.by_sp[b.bit_length() - 1].append(r)
                m ^= b
        self.producers = [[] for _ in range(self.n)]
        for r, p in enumerate(self.prod):
            m = p
            while m:
                b = m & -m
                self.producers[b.bit_length() - 1].append(r)
                m ^= b
        self.closures = 0
        # closure of the empty set: fire the reactions without reactants
        Prod = 0
        for s, p in zip(self.supp, self.prod):
            if s == 0:
                Prod |= p
        self.EMPTY = self.extend((0, 0, 0), Prod)

    def extend(self, state, A):
        """state = (C, Sup, Prod) of a closed set C; returns the state of
        closure(C u A)."""
        self.closures += 1
        C, Sup, Prod = state
        supp, prod = self.supp, self.prod
        Y = C | A
        new = A & ~C
        if C == 0:                            # reactions without reactants
            for s, p in zip(supp, prod):
                if s == 0:
                    Prod |= p
                    np_ = p & ~Y
                    Y |= np_
                    new |= np_
        while new:
            b = new & -new
            new ^= b
            for r in self.by_sp[b.bit_length() - 1]:
                s = supp[r]
                if s & ~Y == 0:                  # r contains b, so it did not fire before
                    Sup |= s
                    Prod |= prod[r]
                    np_ = prod[r] & ~Y
                    if np_:
                        Y |= np_
                        new |= np_
        return Y, Sup, Prod


def _bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def connected_centler(N: Network, X: int) -> bool:
    """Connectivity in the sense of Centler et al. (see module docstring)."""
    if X == 0:
        return True
    groups = [(sp | pp) & X for sp, pp in zip(N.supp, N.prod) if sp & ~X == 0]
    if N.inputs & X:
        groups.append(N.inputs & X)
    comp = X & -X
    while True:
        new = comp
        for v in groups:
            if v & new:
                new |= v
        if new == comp:
            return comp == X
        comp = new


def centler_sos(rn, *, connected: bool = False, time_budget_s: float | None = None,
                net: Network | None = None, t_start: float | None = None) -> dict:
    """Algorithm I, Step 1 (connected=True: Supplement 1.2). Returns
    dict(complete, sos: {raw mask: (Sup, Prod)}, closures, producer_sets,
    seconds)."""
    t0 = time.perf_counter() if t_start is None else t_start
    N = net or Network(rn)
    N.closures = 0
    n_psets = 0
    n_iter = 0

    def check():
        if time_budget_s is not None and time.perf_counter() - t0 > time_budget_s:
            raise BudgetExceeded

    def producer_sets(U):
        nonlocal n_psets
        opts = []
        for u in _bits(U):
            o = {N.supp[r] for r in N.producers[u]}
            if not o:
                return set()
            opts.append(o)
        out = set()
        for combo in product(*opts):
            P = 0
            for x in combo:
                P |= x
            out.add(P)
            n_psets += 1
            if n_psets & 1023 == 0:
                check()
        return out

    # processedSets of the thesis (Figs. 3.1, 3.3): global over all calls, bucketed by size so
    # that the sets not larger than the semi-organization being processed can be dropped (the
    # result of SOsDirectlyAboveContaining depends only on the closure, so a closure met again
    # yields nothing new)
    processed_by_size: dict[int, set] = {}

    def above_containing(state, X):
        nonlocal n_iter
        res = {}
        stack = [N.extend(state, X)]
        while stack:
            st = stack.pop()
            n_iter += 1
            if n_iter & 255 == 0:
                check()
            C, Sup, Prod = st
            bucket = processed_by_size.setdefault(bin(C).count("1"), set())
            if C in bucket:
                continue
            bucket.add(C)
            U = Sup & ~Prod
            if not U:
                res[C] = st
                continue
            for P in producer_sets(U):
                stack.append(N.extend(st, P))
        return res

    def usable_sets(so):
        if not connected:
            return [1 << x for x in _bits(N.full & ~so)]
        if so == 0:
            return [1 << x for x in range(N.n)]
        out = set()
        for sp, pp in zip(N.supp, N.prod):
            miss = sp & ~so
            if miss and (sp | pp) & so:
                out.add(miss)
        return out

    sos: dict[int, tuple[int, int]] = {}
    complete = True
    try:
        start = above_containing((0, 0, 0), N.EMPTY[0])
        heap = []
        for C, st in start.items():
            sos[C] = st
            heapq.heappush(heap, (bin(C).count("1"), C))
        processed = set()
        while heap:
            _, cur = heapq.heappop(heap)
            if cur in processed:
                continue
            processed.add(cur)
            k = bin(cur).count("1")
            for size in [s for s in processed_by_size if s <= k]:
                del processed_by_size[size]
            st = sos[cur]
            for A in usable_sets(cur):
                for C, stC in above_containing(st, A).items():
                    if C not in sos:
                        sos[C] = stC
                        heapq.heappush(heap, (bin(C).count("1"), C))
            check()
    except BudgetExceeded:
        complete = False
    return {"complete": complete, "sos": {C: (st[1], st[2]) for C, st in sos.items()},
            "closures": N.closures, "producer_sets": n_psets,
            "seconds": time.perf_counter() - t0}


def centler_basis(rn, *, time_budget_s: float | None = None) -> dict:
    """Supplement 1.3, steps 1-3: the basis O_basis = O_init u O_wo, where
    O_init = connected semi-organizations of the network and O_wo = connected
    semi-organizations of the network without inflow (= O_init without
    inflow). Returns dict(complete, O_init, O_wo, basis: {raw mask: (Sup,
    Prod)}, net, seconds); 'basis' holds the semi-organizations of both runs
    that are connected in their sense."""
    t0 = time.perf_counter()
    N = Network(rn)
    out = {"complete": False, "O_init": None, "O_wo": None, "basis": {}, "net": N,
           "init_complete": False, "t_init": None}
    a = centler_sos(rn, connected=True, time_budget_s=time_budget_s, net=N, t_start=t0)
    if not a["complete"]:
        out["seconds"] = out["t_init"] = time.perf_counter() - t0
        return out
    O_init = {C: v for C, v in a["sos"].items() if connected_centler(N, C)}
    out.update(init_complete=True, O_init=O_init, t_init=time.perf_counter() - t0)
    if N.inputs:
        Nw = Network(rn, drop_inflow=True)
        b = centler_sos(rn, connected=True, time_budget_s=time_budget_s, net=Nw, t_start=t0)
        if not b["complete"]:
            out["seconds"] = time.perf_counter() - t0
            return out
        O_wo = {C: v for C, v in b["sos"].items() if connected_centler(Nw, C)}
    else:
        O_wo = O_init
    basis = dict(O_wo)
    basis.update(O_init)
    out.update(complete=True, O_init=O_init, O_wo=O_wo, basis=basis,
               seconds=time.perf_counter() - t0)
    return out


def centler_via_connected(rn, *, time_budget_s: float | None = None) -> dict:
    """Supplement 1.3: every closed semi-self-maintaining set as a union of
    one connected semi-organization of the network and connected
    semi-organizations of the network without inflow. Returns dict(complete,
    sos: {raw mask: (Sup, Prod)}, n_init, n_wo, tested, seconds)."""
    t0 = time.perf_counter()
    out = {"complete": False, "sos": {}, "n_init": None, "n_wo": None, "tested": 0}
    B = centler_basis(rn, time_budget_s=time_budget_s)
    if not B["complete"]:
        out["seconds"] = time.perf_counter() - t0
        return out
    N = B["net"]
    O_init, O_wo = list(B["O_init"]), list(B["O_wo"])
    out.update(n_init=len(O_init), n_wo=len(O_wo))
    tested = {}
    n_comb = 0
    try:
        for o in O_init:
            stack = [(o, 0)]                      # (union so far, next index of O_wo)
            while stack:
                U, k = stack.pop()
                n_comb += 1
                if n_comb & 1023 == 0 and time_budget_s is not None \
                        and time.perf_counter() - t0 > time_budget_s:
                    raise BudgetExceeded
                if U not in tested:
                    st = N.extend((0, 0, 0), U)
                    ok = st[0] == U and not (st[1] & ~st[2])
                    tested[U] = (st[1], st[2]) if ok else None
                for j in range(k, len(O_wo)):
                    stack.append((U | O_wo[j], j + 1))
        out["complete"] = True
    except BudgetExceeded:
        pass
    out["tested"] = len(tested)
    out["combinations"] = n_comb
    out["sos"] = {U: v for U, v in tested.items() if v is not None}
    out["seconds"] = time.perf_counter() - t0
    return out
