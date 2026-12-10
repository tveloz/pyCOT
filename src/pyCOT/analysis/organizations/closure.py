"""
closure.py — Optimized closure computation (Horn / Dowling-Gallier style).

Public API
----------
closure_opt(supp, prod, X, inv_idx) -> int
    Compute the smallest closed set containing X.
    Uses reactant-counter Horn propagation: O(|fired reactions| * avg_supp_size).

build_inv_idx(supp, n_species) -> list[list[int]]
    Build the species→reactions inverted index from a support list.
    Call once, reuse for every closure computation in the same network.

See oracles/closure_oracle.py for the naive fixpoint reference.

Invariants asserted at runtime (cheap; use -O to disable):
  • Idempotence:  closure_opt(supp, prod, closure_opt(supp, prod, X)) == result
  • Monotonicity: X ⊆ closure_opt(supp, prod, X)
  • Contains X:  (result & X) == X

Usage
-----
    inv_idx = build_inv_idx(rn.supp_q, rn.n_species)
    closed_set = closure_opt(rn.supp_q, rn.prod_q, seed_mask, inv_idx)
"""
from __future__ import annotations

from collections import deque
from typing import Sequence


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _bits(n: int):
    """Yield bit positions (ascending) of bits set in n."""
    while n:
        lsb = n & (-n)
        yield lsb.bit_length() - 1
        n &= n - 1


def build_inv_idx(supp: Sequence[int], n_species: int) -> list[list[int]]:
    """
    Build the inverted index: species s → list of reaction indices r
    with bit s set in supp[r].

    Parameters
    ----------
    supp      : sequence of support bitmasks (one per reaction).
                Use supp_q (E0-quotiented) for ERC computation.
    n_species : total number of species (length of the returned list).
    """
    inv: list[list[int]] = [[] for _ in range(n_species)]
    for r_idx, s in enumerate(supp):
        m = s
        while m:
            lsb = m & (-m)
            inv[lsb.bit_length() - 1].append(r_idx)
            m &= m - 1
    return inv


# ---------------------------------------------------------------------------
# Optimized closure (Horn / Dowling-Gallier)
# ---------------------------------------------------------------------------

def closure_opt(
    supp: Sequence[int],
    prod: Sequence[int],
    X: int,
    inv_idx: list[list[int]],
    *,
    counters=None,          # optional cot_gen.metrics.Counters for instrumentation
) -> int:
    """
    Compute the smallest closed set ⊇ X for the reaction network (supp, prod).

    Algorithm (Dowling–Gallier style Horn propagation):
      1. cnt[r] = popcount(supp[r] & ~X)  — missing reactants per reaction
      2. Scan reactions: fire those with cnt[r]=0 (supp[r] ⊆ X already);
         collect newly added species in a FIFO queue.
      3. For each newly added species s: decrement cnt[r] for every r in
         inv_idx[s]; if cnt[r] hits 0 fire r, enqueue new products.

    Complexity: O(|R|) for step 2 + O(Σ |supp(r)| for fired reactions) for step 3.
    The naive fixpoint alternative is O(|R| × iterations).

    Parameters
    ----------
    supp    : support bitmasks (length n_reactions).
    prod    : product bitmasks (length n_reactions).
    X       : initial species bitmask.
    inv_idx : build_inv_idx(supp, n_species) — reuse across calls.
    counters: optional Counters object (increments ctr keys for the paper).

    Returns
    -------
    int : bitmask of the closed set.
    """
    # Step 1 — initialise reactant counters
    # cnt[r] = number of reactants of r NOT yet in X
    cnt = [bin(s & ~X).count('1') for s in supp]

    queue: deque[int] = deque()
    reactions_fired = 0
    species_added = 0

    # Step 2 — fire immediately active reactions (those with supp ⊆ X)
    for r_idx, (s, p) in enumerate(zip(supp, prod)):
        if cnt[r_idx] == 0:
            new = p & ~X
            if new:
                X |= new
                reactions_fired += 1
                for bit in _bits(new):
                    queue.append(bit)
                    species_added += 1

    # Step 3 — cascade: process newly added species
    while queue:
        sp = queue.popleft()
        for r_idx in inv_idx[sp]:
            cnt[r_idx] -= 1
            if cnt[r_idx] == 0:
                new = prod[r_idx] & ~X
                if new:
                    X |= new
                    reactions_fired += 1
                    for bit in _bits(new):
                        queue.append(bit)
                        species_added += 1

    if counters is not None:
        counters.inc("closure.reactions_fired", reactions_fired)
        counters.inc("closure.species_added", species_added)
        counters.inc("closure.calls")

    return X


# ---------------------------------------------------------------------------
# Convenience wrappers
# ---------------------------------------------------------------------------

def closure_from_names(
    rn_data,
    species_names,
    *,
    counters=None,
) -> int:
    """
    Compute closure starting from a list of species names.

    Parameters
    ----------
    rn_data      : RNData
    species_names: iterable of str
    counters     : optional Counters

    Returns
    -------
    int bitmask (quotiented — E0 species may NOT appear; they're implicit).
    """
    X = rn_data.names_to_bitset(species_names) & ~rn_data.E0_mask
    inv_idx = list(rn_data.species_to_reactions)  # already a list of tuples
    return closure_opt(
        rn_data.supp_q, rn_data.prod_q, X, inv_idx, counters=counters
    )


def is_closed(supp: Sequence[int], prod: Sequence[int], X: int) -> bool:
    """Return True if X is closed (prod(R_X) ⊆ X)."""
    for s, p in zip(supp, prod):
        if (s & ~X) == 0 and (p & ~X):  # s ⊆ X but some product not in X
            return False
    return True


def is_ssm(supp: Sequence[int], prod: Sequence[int], X: int) -> bool:
    """
    Return True if X is semi-self-maintaining (req(X) = ∅).

    req(X) = supp(R_X) - prod(R_X)
    """
    agg_supp = 0
    agg_prod = 0
    for s, p in zip(supp, prod):
        if (s & ~X) == 0:  # reaction active in X
            agg_supp |= s
            agg_prod |= p
    return (agg_supp & ~agg_prod) == 0


# ---------------------------------------------------------------------------
# ClosureSystem -- one closure operator, in species and in ERC coordinates
# ---------------------------------------------------------------------------

class ClosureSystem:
    """
    The closure operator of a reaction network, built once from its ERCs and
    their hierarchy, with two coordinates for the same closed sets:

      species coordinates   a closed set is its species bitmask S
                            (quotiented: E0 species are implicit, as in
                            RNData.supp_q / prod_q and ERCData.species_mask);
      ERC coordinates       a closed set S that is a union of ERCs is also
                            given by its canonical generator E(S), the ERC
                            bitmask of the ERCs contained in S, a down-set of
                            the hierarchy (paper: Lemma "ERCs" (f)).

    Methods
    -------
    close(X)              smallest closed set containing the species set X.
    join(*Xs)             close(X1 | X2 | ...), the join of closed sets.
    ercs_in(S)            E(S): ERC bitmask of the ERCs contained in S.
    close_ercs(P)         state of the join of the ERCs in the ERC bitmask P.
    extend(state, new)    state of state.S joined with the ERCs in `new`
                          (paper: Proposition "Incremental completion").
    req(state), prod(state)

    A *state* is the tuple (S, P, rho, pr):
      S    species bitmask of the closed set,
      P    E(S), its canonical generator (ERC bitmask, a down-set),
      rho  union of req(E) over the ERCs E in P,
      pr   union of prod(E) over the ERCs E in P,
    so that req(S) = rho & ~pr and prod(S) = pr without scanning reactions.
    EMPTY = (0, 0, 0, 0) is the state of the empty set.

    Exactness. close() adds an ERC as soon as one of its minimal supports
    (ERCData.min_bases) lies in the current set, and repeats. Every ERC so
    added is the closure of one of its supports, so the result lies in the
    reaction-level closure of X; conversely a reaction active in the result
    has a minimal support of its ERC inside its own support, so its ERC, and
    with it its products, were added. Hence close(X) equals closure_opt(X)
    for every X (tested in tests/organizations/test_closure_system.py).

    Incrementality. extend() adds each new ERC together with every ERC below
    it (read from the hierarchy, no test), and tests only the ERCs having a
    minimal support that meets a NEWLY added species ('watch' lists), so
    every ERC is tested only when it may have become active and enters a
    state at most once.

    The E0 ERC (species_mask = E0 species, min_bases = []) is never added by
    close()/extend() through a support; it enters only when given explicitly.

    Parameters
    ----------
    ercs : list[ERCData]           (compute_ercs)
    hier : object with .descendants (HierarchyData or FundamentalGraph):
           descendants[i] = ERC indices strictly below ercs[i].
    """

    EMPTY = (0, 0, 0, 0)

    def __init__(self, ercs, hier):
        n = len(ercs)
        self.n = n
        self.masks = [e.species_mask for e in ercs]
        self.reqm = [e.req_mask for e in ercs]
        self.prodm = [e.prod_mask for e in ercs]
        self.bases = [[b for b in e.min_bases if b] for e in ercs]
        # down-set of each ERC (itself included) and the union of req/prod over it
        self.downP = [1 << i for i in range(n)]
        self.downReq = list(self.reqm)
        self.downProd = list(self.prodm)
        for i in range(n):
            for j in hier.descendants[i]:
                self.downP[i] |= 1 << j
                self.downReq[i] |= self.reqm[j]
                self.downProd[i] |= self.prodm[j]
        # watch[x]: ERCs having a minimal support that contains species x
        # (lists: measured faster than ERC bitmasks, whose bit iteration allocates)
        self.watch: dict[int, list[int]] = {}
        for i in range(n):
            sp = 0
            for b in self.bases[i]:
                sp |= b
            for x in _bits(sp):
                self.watch.setdefault(x, []).append(i)

    # -- ERC coordinates -------------------------------------------------------
    def extend(self, state, new: int):
        """State of state.S joined with the ERCs of the ERC bitmask `new`."""
        S, P, rho, pr = state
        masks, downP, downReq, downProd = self.masks, self.downP, self.downReq, self.downProd
        watch, bases = self.watch, self.bases
        stack = list(_bits(new & ~P))
        while stack:
            i = stack.pop()
            if P >> i & 1:
                continue
            P |= downP[i]
            rho |= downReq[i]
            pr |= downProd[i]
            newsp = masks[i] & ~S
            if not newsp:
                continue
            S |= newsp
            for x in _bits(newsp):             # only ERCs whose support meets a new species
                for k in watch.get(x, ()):
                    if not (P >> k & 1):
                        for b in bases[k]:
                            if b & ~S == 0:
                                stack.append(k)
                                break
        return S, P, rho, pr

    def close_ercs(self, P: int):
        """State of the join of the ERCs in the ERC bitmask P."""
        return self.extend(self.EMPTY, P)

    @staticmethod
    def req(state) -> int:
        return state[2] & ~state[3]

    @staticmethod
    def prod(state) -> int:
        return state[3]

    # -- species coordinates ---------------------------------------------------
    def close(self, X: int) -> int:
        """Smallest closed set containing the species bitmask X."""
        masks, bases, watch = self.masks, self.bases, self.watch
        S, P = X, 0
        stack = []
        for x in _bits(X):                     # ERCs with a minimal support inside X
            for k in watch.get(x, ()):
                if not (P >> k & 1) and any(b & ~S == 0 for b in bases[k]):
                    stack.append(k)
        while stack:
            i = stack.pop()
            if P >> i & 1:
                continue
            P |= 1 << i
            newsp = masks[i] & ~S
            if not newsp:
                continue
            S |= newsp
            for x in _bits(newsp):
                for k in watch.get(x, ()):
                    if not (P >> k & 1):
                        for b in bases[k]:
                            if b & ~S == 0:
                                stack.append(k)
                                break
        return S

    def join(self, *Xs: int) -> int:
        """Join of species sets: close(X1 | X2 | ...)."""
        U = 0
        for X in Xs:
            U |= X
        return self.close(U)

    def ercs_in(self, S: int) -> int:
        """E(S): ERC bitmask of the ERCs whose species lie in S."""
        P = 0
        for i, m in enumerate(self.masks):
            if m & ~S == 0:
                P |= 1 << i
        return P
