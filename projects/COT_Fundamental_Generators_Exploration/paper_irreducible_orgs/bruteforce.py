"""
bruteforce.py -- brute-force reference for the semi-organizations of a
reaction network, used as the oracle of main.tex, Section "Correctness".

Uses nothing but the reactions: no synergies, complementarities, minimal
producers, ERC hierarchy or maximal semi-organization.

  1. ERCs: E(r) = clos(supp(r)) for every reaction r (deduplicated), in a
     fixed order E_0, ..., E_{m-1} (by size, then by bitmask).
  2. Every join of ERCs is enumerated exactly once, by Close-by-One
     (Kuznetsov 1993) over the ERC indices: from a closed set X reached by
     adding ERC y, add each ERC j > y not contained in X, close, and keep
     Y = clos(X u E_j) only if no ERC i < j lies in Y but not in X
     (canonicity: Y is reached only from its lexicographically first path).
     The empty join is clos(emptyset) = E_empty.
  3. A join X is a semi-organization iff prod(R_X) = X (Lemma fixed of
     main.tex); every semi-organization is a join of ERCs (Lemma ercs(c)),
     so step 2 visits every semi-organization.

Sets are bitmasks over the species of RNData (raw indices, E_empty
included). brute_force_sos returns them with E_empty removed, the
convention of the engine.
"""
from __future__ import annotations

import time


class BudgetExceeded(Exception):
    pass


def _closure_fn(supp, prod):
    R = list(zip(supp, prod))

    def close(X: int) -> int:
        while True:
            Y = X
            for s, p in R:
                if s & ~Y == 0:
                    Y |= p
            if Y == X:
                return X
            X = Y

    def produced(X: int) -> int:
        P = 0
        for s, p in R:
            if s & ~X == 0:
                P |= p
        return P

    return close, produced


def _extender(supp, prod, n_species):
    """extend(X, P, A) for a closed set X with P = prod(R_X): returns
    (clos(X u A), prod(R_clos(X u A))). Worklist closure: a reaction that is
    not in R_X has a reactant outside X, so it is examined when that
    reactant is added."""
    by_sp = [[] for _ in range(n_species)]
    for r, s in enumerate(supp):
        m = s
        while m:
            b = m & -m
            by_sp[b.bit_length() - 1].append(r)
            m ^= b

    def extend(X: int, P: int, A: int) -> tuple[int, int]:
        Y = X | A
        new = A & ~X
        while new:
            b = new & -new
            new ^= b
            for r in by_sp[b.bit_length() - 1]:
                if supp[r] & ~Y == 0:
                    P |= prod[r]
                    np_ = prod[r] & ~Y
                    if np_:
                        Y |= np_
                        new |= np_
        return Y, P

    return extend


def brute_force_sos(rn, *, time_budget_s: float | None = None) -> dict:
    """All semi-organizations of rn (RNData), by exhaustive enumeration of
    the joins of ERCs. Returns dict(complete, sos (set of masks without
    E_empty, E_empty itself excluded), n_closed (joins enumerated),
    n_ercs, seconds)."""
    t0 = time.perf_counter()
    supp, prod = list(rn.supp_raw), list(rn.prod_raw)
    extend = _extender(supp, prod, rn.n_species)
    inflow = 0
    for s, p in zip(supp, prod):
        if s == 0:
            inflow |= p
    E0, P0 = extend(0, inflow, inflow)
    ercs = sorted({extend(E0, P0, s)[0] for s in supp}, key=lambda m: (bin(m).count("1"), m))
    m = len(ercs)
    sos: set[int] = set()
    n_closed = 0
    complete = True

    def visit(X: int, P: int):
        nonlocal n_closed
        n_closed += 1
        if n_closed & 63 == 0 and time_budget_s is not None \
                and time.perf_counter() - t0 > time_budget_s:
            raise BudgetExceeded
        if X != E0 and P == X:
            sos.add(X & ~E0)

    try:
        visit(E0, P0)
        stack = [(E0, P0, -1)]
        while stack:
            X, P, y = stack.pop()
            for j in range(m - 1, y, -1):           # push in reverse: pop in lexicographic order
                Ej = ercs[j]
                if Ej & ~X == 0:
                    continue
                Y, PY = extend(X, P, Ej)
                canonical = True
                for i in range(j):
                    Ei = ercs[i]
                    if Ei & ~Y == 0 and Ei & ~X:
                        canonical = False
                        break
                if canonical:
                    visit(Y, PY)
                    stack.append((Y, PY, j))
    except BudgetExceeded:
        complete = False
    return {"complete": complete, "sos": sos, "n_closed": n_closed, "n_ercs": m,
            "seconds": time.perf_counter() - t0, "E0": E0}


def connected_fn(rn):
    """is_connected(X) for X a quotient mask (E_empty removed): the graph
    Gamma_X of Definition "connected" (species of X outside E_empty,
    adjacent when they occur in a common reaction of R_X) is connected."""
    E0 = rn.E0_mask
    R = [((s | p) & ~E0, s) for s, p in zip(rn.supp_raw, rn.prod_raw)]

    def is_connected(X: int) -> bool:
        if X == 0:
            return False
        Xr = X | E0
        edges = [v for v, s in R if s & ~Xr == 0 and v]
        comp = X & -X
        while True:
            new = comp
            for v in edges:
                if v & new:
                    new |= v
            if new == comp:
                return comp == X
            comp = new

    return is_connected


def nextclosure_list(irr: list[int], close_q, *, cap: int, time_budget_s: float | None = None):
    """Corollary "nextclosure" of main.tex: Ganter's NextClosure on the
    closure operator phi(A) = {Z in Irr : Z subset join(A)} over the
    irreducibles ordered by size. Returns (set of joins, complete); the
    bottom (empty join) is left out. close_q closes a quotient mask."""
    t0 = time.perf_counter()
    Z = sorted(irr, key=lambda m: (bin(m).count("1"), m))
    m = len(Z)

    def phi(idx_mask: int) -> tuple[int, int]:
        U = 0
        for i in range(m):
            if idx_mask >> i & 1:
                U |= Z[i]
        J = close_q(U)
        out = 0
        for i in range(m):
            if Z[i] & ~J == 0:
                out |= 1 << i
        return out, J

    out = set()
    A, _ = phi(0)
    n = 0
    while True:
        found = False
        for i in range(m - 1, -1, -1):
            bit = 1 << i
            if A & bit:
                continue
            low = A & (bit - 1)
            B, J = phi(low | bit)
            if B & (bit - 1) == low:
                A = B
                out.add(J)
                found = True
                break
        n += 1
        if not found:
            return out, True
        if len(out) > cap or (time_budget_s is not None and n & 255 == 0
                              and time.perf_counter() - t0 > time_budget_s):
            return out, False


def minimal_containing(F: set[int], E: int) -> set[int]:
    """The subset-minimal members of F that contain E."""
    up = [X for X in F if E & ~X == 0]
    return {X for X in up if not any(Y != X and Y & ~X == 0 for Y in up)}


def irreducibles(F: set[int], close_q) -> set[int]:
    """Join-irreducible members of F: X is irreducible iff the join of the
    members of F strictly below X is not X (or nothing is below X)."""
    out = set()
    Fl = sorted(F, key=lambda x: bin(x).count("1"))
    for X in Fl:
        U = 0
        below = False
        for Y in Fl:
            if Y != X and Y & ~X == 0:
                U |= Y
                below = True
        if not below or close_q(U) != X:
            out.add(X)
    return out
