"""
Faithful reimplementation of the constructive algorithm of Centler et al.
(Bioinformatics 2008; F. Centler, PhD thesis, Jena 2008, Sections 2.1-2.2 and
3.1-3.3, Figures 3.1-3.5), written for the audit of
benchmarks/centler_constructive.py.

Differences from centler_constructive.py, each taken from the thesis text:
  (1) consumed / produced use NET stoichiometry (thesis 2.1.3: s is consumed
      (produced) if it appears more (less) often in the reactants than in the
      products); a catalyst is neither consumed nor produced;
  (2) setsOfProducers uses the reactions in which s has a positive net
      stoichiometric coefficient (Fig. 3.4);
  (3) processedSets is global and pruned by size in the main loop (Figs. 3.1,
      3.3);
  (4) the basis consists of connected ORGANIZATIONS (thesis 2.2.2, steps 1-4):
      connected semi-organizations are computed, the self-maintaining ones are
      kept, and unions with exactly one member of O_init are tested for
      closure and self-maintenance.

Usage: python centler_faithful.py NETWORK.txt [budget_s] [--setconv]
  --setconv switches (1)-(2) to the convention of centler_constructive.py
  (consumed = reactant, produced = product), to isolate its effect.
"""
import os, sys, time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BENCH)
import org_lp  # noqa: F401  (sets sys.path for pyCOT)
from pyCOT.io.functions import read_txt


class Budget(Exception):
    pass


class Net:
    def __init__(self, path, drop_inflow=False, setconv=False):
        o = read_txt(path)
        names = [s.name for s in o.species()]
        idx = {n: i for i, n in enumerate(names)}
        self.names, self.n = names, len(names)
        R = []
        for r in o.reactions():
            sup = {e.species_name: e.coefficient for e in r.support_edges()}
            pro = {e.species_name: e.coefficient for e in r.products_edges()}
            if drop_inflow and not sup:
                continue
            R.append((sup, pro))
        self.m = len(R)
        self.supp = [sum(1 << idx[s] for s in sup) for sup, _ in R]
        self.prod = [sum(1 << idx[s] for s in pro) for _, pro in R]
        self.S = np.zeros((self.n, self.m))
        for j, (sup, pro) in enumerate(R):
            for s, c in sup.items():
                self.S[idx[s], j] -= c
            for s, c in pro.items():
                self.S[idx[s], j] += c
        if setconv:   # consumed = reactant, produced = product
            self.cons = list(self.supp)
            self.netp = list(self.prod)
        else:         # net stoichiometry
            self.cons = [sum(1 << i for i in range(self.n) if self.S[i, j] < 0) for j in range(self.m)]
            self.netp = [sum(1 << i for i in range(self.n) if self.S[i, j] > 0) for j in range(self.m)]
        self.inputs = 0
        for j in range(self.m):
            if self.supp[j] == 0:
                self.inputs |= self.prod[j]
        self.producers = [[j for j in range(self.m) if self.netp[j] >> i & 1] for i in range(self.n)]
        self.closures = 0

    def closure(self, X):
        self.closures += 1
        Y = X
        while True:
            Z = Y
            for j in range(self.m):
                if self.supp[j] & ~Z == 0:
                    Z |= self.prod[j]
            if Z == Y:
                return Y
            Y = Z

    def fired(self, C):
        return [j for j in range(self.m) if self.supp[j] & ~C == 0]

    def unproduced(self, C):
        cons = prod = 0
        for j in self.fired(C):
            cons |= self.cons[j]
            prod |= self.netp[j]
        return cons & ~prod

    def self_maintaining(self, C):
        J = self.fired(C)
        if not J:
            return True
        rows = [i for i in range(self.n) if C >> i & 1]
        A = -self.S[np.ix_(rows, J)] if rows else np.zeros((0, len(J)))
        res = linprog(np.zeros(len(J)), A_ub=A if rows else None, b_ub=np.zeros(len(rows)) if rows else None,
                      bounds=[(1, None)] * len(J), method="highs")
        return res.status == 0

    def connected(self, X):
        if X == 0:
            return True
        groups = [(self.supp[j] | self.prod[j]) & X for j in self.fired(X)]
        if self.inputs & X:
            groups.append(self.inputs & X)
        comp = X & -X
        while True:
            new = comp
            for v in groups:
                if v & new:
                    new |= v
            if new == comp:
                return comp == X
            comp = new


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def semi_organizations(N, connected, t0, budget):
    processed = set()

    def check():
        if budget and time.perf_counter() - t0 > budget:
            raise Budget

    def producer_sets(U):
        opts = []
        for s in bits(U):
            o = {N.supp[j] for j in N.producers[s]}
            if not o:
                return []
            opts.append(o)
        out = {0}
        for o in opts:
            out = {a | b for a in out for b in o}
            check()
        return out

    def above_containing(so, species):
        C = N.closure(so | species)
        if C in processed:
            return set()
        processed.add(C)
        check()
        U = N.unproduced(C)
        if not U:
            return {C}
        res = set()
        for P in producer_sets(U):
            res |= above_containing(so, species | P)
        return res

    def usable(so):
        if not connected or so == 0:
            return [1 << s for s in range(N.n) if not so >> s & 1] if not connected else [1 << s for s in range(N.n)]
        out = set()
        for j in range(N.m):
            if N.supp[j] & ~so and (N.supp[j] | N.prod[j]) & so:
                out.add(N.supp[j] & ~so)
        return out

    sys.setrecursionlimit(100000)
    start = N.closure(0)
    todo = {start}
    result = set()
    while todo:
        cur = min(todo, key=lambda x: (bin(x).count("1"), x))
        k = bin(cur).count("1")
        processed = {p for p in processed if bin(p).count("1") > k}
        for A in usable(cur):
            todo |= above_containing(cur, A)
        todo.discard(cur)
        result.add(cur)
        todo -= result
    return result


def run(path, budget=None, setconv=False):
    t0 = time.perf_counter()
    out = {}
    N = Net(path, setconv=setconv)
    out["inflow"] = bool(N.inputs)
    try:
        so_init = semi_organizations(N, True, t0, budget)
        out["t_so_init"] = time.perf_counter() - t0
        out["n_so_init"] = len(so_init)
        out["n_so_init_disconnected"] = sum(not N.connected(X) for X in so_init)
        O_init = [X for X in so_init if N.connected(X) and N.self_maintaining(X)]
        out["n_O_init"] = len(O_init)
        if N.inputs:
            Nw = Net(path, drop_inflow=True, setconv=setconv)
            so_wo = semi_organizations(Nw, True, t0, budget)
            out["t_so_wo"] = time.perf_counter() - t0
            out["n_so_wo"] = len(so_wo)
            O_wo = [X for X in so_wo if Nw.connected(X) and Nw.self_maintaining(X)]
        else:
            O_wo = list(O_init)
        out["n_O_wo"] = len(O_wo)
        orgs = set(O_init)
        for o in O_init:
            stack = [(o, 0)]
            while stack:
                U, k = stack.pop()
                if budget and time.perf_counter() - t0 > budget:
                    raise Budget
                if U not in orgs and N.closure(U) == U and N.self_maintaining(U):
                    orgs.add(U)
                for j in range(k, len(O_wo)):
                    stack.append((U | O_wo[j], j + 1))
        out["n_orgs"] = len(orgs)
        out["n_connected_orgs"] = sum(N.connected(X) for X in orgs)
        out["orgs"] = sorted(sorted(N.names[i] for i in bits(X)) for X in orgs)
        out["complete"] = True
    except Budget:
        out["complete"] = False
    out["seconds"] = time.perf_counter() - t0
    return out


def run_direct(path, budget=None, setconv=False):
    """Algorithm I without the connected basis: all semi-organizations by
    computeSemiOrganizations (Fig. 3.1-3.4), then the LP (Section 3.2)."""
    t0 = time.perf_counter()
    N = Net(path, setconv=setconv)
    out = {"mode": "direct"}
    try:
        sos = semi_organizations(N, False, t0, budget)
        out["t_sos"] = time.perf_counter() - t0
        out["n_sos"] = len(sos)
        orgs = [X for X in sos if N.self_maintaining(X)]
        out["n_orgs"] = len(orgs)
        out["n_connected_orgs"] = sum(N.connected(X) for X in orgs)
        out["orgs"] = sorted(sorted(N.names[i] for i in bits(X)) for X in orgs)
        out["complete"] = True
    except Budget:
        out["complete"] = False
    out["seconds"] = time.perf_counter() - t0
    out["closures"] = N.closures
    return out


def run_connected(path, budget=None, setconv=False):
    """Connected variant (Fig. 3.5) on the network itself, then the LP."""
    t0 = time.perf_counter()
    N = Net(path, setconv=setconv)
    out = {"mode": "connected"}
    try:
        sos = semi_organizations(N, True, t0, budget)
        out["n_csos"] = len(sos)
        out["n_corgs"] = sum(N.self_maintaining(X) for X in sos)
        out["complete"] = True
    except Budget:
        out["complete"] = False
    out["seconds"] = time.perf_counter() - t0
    return out


if __name__ == "__main__":
    path = sys.argv[1]
    budget = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else None
    f = run_direct if "--direct" in sys.argv else run
    r = f(path, budget, setconv="--setconv" in sys.argv)
    orgs = r.pop("orgs", None)
    print(r)
    if orgs is not None and len(orgs) <= 20:
        for o in orgs:
            print("  org:", len(o), o)
