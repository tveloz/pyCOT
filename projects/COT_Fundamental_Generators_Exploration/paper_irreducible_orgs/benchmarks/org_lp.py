"""
org_lp.py -- shared helpers for the organization counts of the paper:
the pipeline of main.tex (ERCs -> X^max -> Algorithm 1 -> irreducibles),
the semi-organizations generated from F by joining overlapping members
(Remark "Semi-organizations from F"), and the linear program of
self-maintenance (pyCOT check_self_maintenance), timed.
"""
import os
import sys
import time
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
REPO = os.path.normpath(os.path.join(PAPER, "..", "..", ".."))
for p in (HERE, os.path.dirname(PAPER), os.path.join(REPO, "src")):
    if p not in sys.path:
        sys.path.insert(0, p)


def popcount(m):
    return bin(m).count("1")


def load(path, name):
    from pyCOT.io.functions import read_txt
    from pyCOT.analysis.organizations.io_pyCOT import build_rndata
    rn_obj = read_txt(path)
    return rn_obj, build_rndata(rn_obj, network_id=name)


def pipeline(rn, budget_s=None):
    """ERCs, X^max, Algorithm 1, irreducibles; times in seconds."""
    from pyCOT.analysis.organizations.erc import compute_ercs
    from pyCOT.analysis.organizations.hierarchy import build_hierarchy
    from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                         max_semiorganization_species)
    from gen_v2.engine import minimal_sos_shared, irreducible_sos
    t0 = time.perf_counter()
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    g = SimpleNamespace(n=len(ercs), species_mask=[e.species_mask for e in ercs],
                        req_mask=[e.req_mask for e in ercs], prod_mask=[e.prod_mask for e in ercs],
                        descendants=hier.descendants)
    act, _ = compute_max_semiorganization(ercs)
    alive = max_semiorganization_species(ercs, act) | rn.E0_mask
    t1 = time.perf_counter()
    R = minimal_sos_shared(g, ercs, alive_mask=alive, time_budget_s=budget_s)
    t2 = time.perf_counter()
    out = SimpleNamespace(complete=R["complete"], t_ercs=t1 - t0, t_search=t2 - t1, t_irr=None,
                          n_ercs=len(ercs), n_live=len(act), close=R["close"], F=[], irr=[], elem=[])
    if not R["complete"]:
        return out
    E0 = rn.E0_mask
    I = irreducible_sos(R["sos"], R["close"], bottom=E0)
    out.t_irr = time.perf_counter() - t2
    out.F = [X for X in R["sos"] if X & ~E0]
    out.irr = [X for X in I["irreducible"] if X & ~E0]
    out.elem = [X for X in I["elementary"] if X & ~E0]
    return out


def sos_from_F(F, close, E0, cap=None, budget_s=None):
    """All semi-organizations: the smallest family containing F and closed
    under joins of members sharing a species outside E0. Returns (set,
    complete)."""
    t0 = time.perf_counter()
    S = set(F)
    frontier = list(S)
    while frontier:
        new = []
        cur = list(S)
        for X in frontier:
            for Y in cur:
                if X != Y and X & Y & ~E0 and (X & ~Y or Y & ~X):
                    Z = close(X | Y)
                    if Z not in S:
                        S.add(Z)
                        new.append(Z)
                        if cap is not None and len(S) > cap:
                            return S, False
            if budget_s is not None and time.perf_counter() - t0 > budget_s:
                return S, False
        frontier = new
    return S, True


class LP:
    """Self-maintenance of sets of species of one network, by the linear
    program of pyCOT (check_self_maintenance)."""

    def __init__(self, rn_obj, rn):
        from pyCOT.analysis.organizations.self_maintenance import check_self_maintenance
        self.check = check_self_maintenance
        self.rn_obj, self.rn = rn_obj, rn
        self.sp = {s.name: s for s in rn_obj.species()}
        self.cache = {}
        self.seconds = 0.0
        self.calls = 0

    def __call__(self, X):
        X |= self.rn.E0_mask
        if X not in self.cache:
            t = time.perf_counter()
            self.cache[X] = bool(self.check([self.sp[n] for n in self.rn.bitset_to_names(X)], self.rn_obj)[0])
            self.seconds += time.perf_counter() - t
            self.calls += 1
        return self.cache[X]

    def many(self, masks, budget_s=None):
        """{X: status}; stops when the budget is exhausted (complete False)."""
        out = {}
        t0 = time.perf_counter()
        for X in masks:
            out[X] = self(X)
            if budget_s is not None and time.perf_counter() - t0 > budget_s:
                return out, len(out) == len(masks)
        return out, True
