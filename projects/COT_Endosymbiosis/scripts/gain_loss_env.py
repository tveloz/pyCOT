"""
gain_loss_env.py -- what the merger keeps, loses and could gain from its
environment. Called by run_endosymbiosis.py after run_case(..., lp=True).

1. FATES OF THE PARTNERS' ORGANIZATIONS
   Y: an irreducible organization of the host alone (or of the symbiont
   alone). In the merger M, Y comes with Z = clos_M(Y) (Y's species beyond
   the partner's E0, renamed into M, plus E0(M)): Z may trigger reactions of
   the other side. Fates, tested in this order:
     kept_autonomous     Z triggers nothing of the other side and is an
                         organization of M
     kept_with_partner   Z triggers the other side and is an organization
     rescued             Z is not an organization, but some organization of M
                         contains Z (hence Y)
     lost                no organization of M contains Y: a function of the
                         partner that the merger forbids
     undecided           the search below hit its node cap
     not_in_M            Y uses species M lacks
   "lost" is exact. Every organization of M lies in the maximal
   semi-organization X^max(M). The forced deletions of
   Decomposition_Theorem/ecoli/ecoli_lib._reduce remove only species that
   no organization within the current set can hold: (a) species untouched by
   a maximal-support self-maintaining flux, (b) the single non-inflow reactant
   of a blocked reaction, (c) the same for a reaction producing outside the
   set. If a species of Z is removed, no organization contains Z. If the
   fixed point still has stuck reactions (blocked or escaping, two or more
   reactants), every organization misses one reactant of the first; we branch
   on the reactants outside Z. If all of them lie in Z, Z is lost on that
   branch. A fixed point with nothing stuck is an organization holding Z.

2. ENVIRONMENT SCREEN
   X: an irreducible semi-organization that is not an organization (SSM but
   not SM). By Farkas' lemma X fails exactly when a weighting z >= 0 of its
   species exists that every reaction of R_X conserves or depletes, one of
   them strictly (a depletion certificate). Supplying species s (an inflow
   column e_s) forces z_s = 0, so a supply makes X self-maintaining when it
   meets every certificate. One supply per X by the LP
       min  sum_s w_s u_s   s.t.  S_X v + u >= 0,  v >= 1,  u >= 0,
   with w_s = 1 for ENVIRONMENT-COMPATIBLE species and W_INHERITED for the
   others, so that the supply uses environmental species when it can.
   Environment-compatible: the metabolite occurs as an extracellular species
   (_e) in at least one FREE-LIVING microbial BiGG model of
   data/biochemical_databases/BiGG (some organism takes it up or secretes it),
   compartments ignored. Mammalian cell models and intracellular parasites are
   excluded (NOT_FREE_LIVING): their outside is a body fluid or a host
   cytosol. The others (carriers, cofactor pools inside cells) can only come
   from the inherited pool. The L1 supply is one supply, not necessarily the smallest in number
   of species.
   Two readings of where the supply enters:
     cytosol   the species are supplied where the deficit is (host cytosol
               or symbiont compartments): the host (or an experimenter)
               provisions them
     external  the deficit species enter as the HOST's extracellular species
               (the holobiont's medium); X' = clos_M(X + supply) must be self-
               maintaining with inflows on the supplied species only. Needs
               every deficit species to have a host extracellular form.
   For a hybrid X of M the screen records whether the supply keeps the
   dependence (some species a side takes from the partner is not supplied)
   or replaces the partner (the supply covers everything the partner gave).
   The irreducibles of the host alone and the symbiont alone are screened in
   the same way, as controls.
"""
from __future__ import annotations

import glob
import json
import os
import re
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, identity

_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
_ecoli = os.path.join(_repo, "projects", "Decomposition_Theorem", "ecoli")
if _ecoli not in sys.path:
    sys.path.insert(0, _ecoli)

from endosymbiosis_irreducibles import TAG, lp_of, triggered  # noqa: E402

W_INHERITED = 1000.0
NODE_CAP = 300
_COMP = re.compile(r"_[a-z]{1,2}\d?$")
ENV_CACHE = os.path.normpath(os.path.join(_here, "..", "outputs", "environment_compatible.json"))


# ---------------------------------------------------------------- names
# Models whose extracellular compartment is not a free-living environment:
# mammalian cells (body fluids) and intracellular parasites (their "outside"
# is a host cytosol; they list ATP, NAD, CoA, SAM as extracellular). Their
# extracellular species are what a cytosol offers -- the cytosol reading.
NOT_FREE_LIVING = {"RECON1", "Recon3D", "iAB_RBC_283", "iAT_PLT_636", "iCHOv1", "iCHOv1_DG44",
                   "iMM1415", "iAM_Pb448", "iAM_Pc455", "iAM_Pf480", "iAM_Pk459", "iAM_Pv461",
                   "iIS312_Amastigote", "iNJ661", "iEK1008"}


def environment_bases() -> set:
    """BiGG base names that occur as extracellular species in some free-living
    microbial BiGG model (NOT_FREE_LIVING excluded)."""
    if os.path.exists(ENV_CACHE):
        with open(ENV_CACHE, encoding="utf-8") as fh:
            return set(json.load(fh)["bases"])
    bases = set()
    tok = re.compile(r"(?:^|\s)([A-Za-z0-9_]+)_e(?=\s|;|$)")
    for p in glob.glob(os.path.join(_repo, "data", "biochemical_databases", "BiGG", "bigg_*.txt")):
        if os.path.basename(p)[5:-4] in NOT_FREE_LIVING:
            continue
        with open(p, encoding="utf-8") as fh:
            for ln in fh:
                if "=>" in ln and not ln.startswith("#"):
                    body = ln.split(";")[0].split(":", 1)[-1]
                    bases.update(tok.findall(body))
    os.makedirs(os.path.dirname(ENV_CACHE), exist_ok=True)
    with open(ENV_CACHE, "w", encoding="utf-8") as fh:
        json.dump({"source": "union of *_e species of data/biochemical_databases/BiGG/bigg_*.txt, "
                             "free-living microbial models only",
                   "excluded": sorted(NOT_FREE_LIVING), "bases": sorted(bases)}, fh, indent=0)
    return bases


def make_base_of(symb_aliases: dict | None):
    """species name in M (or in a partner alone) -> set of BiGG base names.
    symb_aliases: ModelSEED species -> BiGG bases, for a ModelSEED symbiont."""
    def base_of(s: str, symbiont_ns: bool = False) -> set:
        if s.endswith(TAG):
            s, symbiont_ns = s[:-len(TAG)], True
        if symbiont_ns and symb_aliases is not None:
            a = symb_aliases.get(s)
            return set(a) if a else {_COMP.sub("", s)}
        return {_COMP.sub("", s)}
    return base_of


# ---------------------------------------------------------------- LP
class SupplyLP:
    """min w.u  s.t.  S_X v + E_U u >= 0, v >= 1, u >= 0 on the full
    stoichiometric matrix of one network (sparse, built once)."""

    def __init__(self, res):
        self.res = res
        self.lp = lp_of(res)
        self.S = csr_matrix(self.lp.S)
        self.names = res.rn.species_names
        self.rd = res.rn

    def solve(self, Xfull: int, supply_rows: list[int], weights: list[float]):
        rows = [i for i in range(Xfull.bit_length()) if (Xfull >> i) & 1]
        cols = [r for r, s in enumerate(self.rd.supp_raw) if s & ~Xfull == 0]
        if not cols:
            return None
        Ssub = self.S[rows][:, cols]
        pos = {sp: k for k, sp in enumerate(rows)}
        k = len(supply_rows)
        if k:
            E = csr_matrix((np.ones(k), ([pos[s] for s in supply_rows], list(range(k)))),
                           shape=(len(rows), k))
            A = hstack([-Ssub, -E]).tocsr()
        else:
            A = -Ssub
        c = np.r_[np.zeros(len(cols)), np.asarray(weights, dtype=float)]
        bounds = [(1, None)] * len(cols) + [(0, None)] * k
        r = linprog(c, A_ub=A, b_ub=np.zeros(len(rows)), bounds=bounds, method="highs")
        if r.status != 0:
            return None
        u = r.x[len(cols):]
        return [supply_rows[i] for i in range(k) if u[i] > 1e-7]


# ---------------------------------------------------------------- 1. fates
def partner_fates(P, M, rxns_M, side, own: str, rename, org_P: dict, status_P: dict, log=print):
    """Fate of every irreducible organization of partner P in the merger M
    (module doc, sec. 1). Returns list of rows."""
    from ecoli_lib import _reduce
    S_full = lp_of(M).S
    rd = M.rn
    E0 = M.e0
    xmax = M.mask(M.live_species) | E0
    red, _ = _reduce(rd, S_full, xmax)
    known = set(M.rn.species_names)
    E0_P = P.names(0)
    rows = []

    def search(Y, Z, budget):
        if budget[0] <= 0:
            return None
        budget[0] -= 1
        Y, stuck = _reduce(rd, S_full, Y)
        if Z & ~Y:
            return False
        if not stuck:
            return True
        r = min(stuck, key=lambda r: bin(rd.supp_raw[r] & ~E0).count("1"))
        q = rd.supp_raw[r] & ~E0 & ~Z
        if not q:
            return False
        undecided = False
        for i in range(q.bit_length()):
            if (q >> i) & 1:
                out = search(Y & ~(1 << i), Z, budget)
                if out:
                    return True
                if out is None:
                    undecided = True
        return None if undecided else False

    for Y, is_org in org_P.items():
        if not is_org:
            continue
        nm = {rename(s) for s in P.names(Y) - E0_P}
        nm.discard(None)
        row = {"side": own, "n_species": len(P.names(Y) - E0_P),
               "species": " ".join(sorted(P.names(Y) - E0_P))}
        if not nm <= known:
            row["fate"] = "not_in_M"
            rows.append(row)
            continue
        Z = M.close(M.mask(nm) | E0)
        if lp_of(M)(Z & ~E0)[0]:
            row["fate"] = "kept_autonomous" if status_P.get(Y) == "autonomous" else "kept_with_partner"
        elif Z & ~red:
            row["fate"] = "lost"
        else:
            out = search(red, Z, [NODE_CAP])
            row["fate"] = {True: "rescued", False: "lost", None: "undecided"}[out]
        if row["fate"] == "lost":
            # the reactions of the partner's organization (names in M)
            row["reactions"] = " ".join(sorted(r.name for r in triggered(rxns_M, M.names(M.mask(nm) | E0))
                                               if side.get(r.name) == own))
        rows.append(row)
    return rows


# ---------------------------------------------------------------- 2. screen
def screen(res, irr_rows: dict, env: set, base_of, *, network: str, host_ext: dict | None,
           closure_net=None):
    """Supply screen over the irreducibles of one network that are not
    organizations. irr_rows: X -> dict with at least 'class' (and for the
    merger the dependence lists). host_ext: BiGG base -> name of the host's
    extracellular species in this network (external reading), or None.
    Returns list of rows."""
    L = SupplyLP(res)
    E0 = res.e0
    names = res.rn.species_names
    out = []
    for X, info in irr_rows.items():
        if info.get("organization"):
            continue
        Xfull = X | E0
        sp = [i for i in range(Xfull.bit_length()) if (Xfull >> i) & 1 and not (E0 >> i) & 1]
        is_env = {i: bool(base_of(names[i]) & env) for i in sp}
        U = L.solve(Xfull, sp, [1.0 if is_env[i] else W_INHERITED for i in sp])
        row = {"network": network, "id": info.get("id", ""), "class": info["class"],
               "n_species": len(sp)}
        if U is None:
            row["cytosol"] = "infeasible"
            out.append(row)
            continue
        U_env = [names[i] for i in U if is_env[i]]
        U_inh = [names[i] for i in U if not is_env[i]]
        row["supply_env"] = " ".join(sorted(U_env))
        row["supply_inherited"] = " ".join(sorted(U_inh))
        row["cytosol"] = "environment" if not U_inh else "needs_inherited"
        dep = (info.get("host_depends_on", "") + " " + info.get("symb_depends_on", "")).split()
        supplied_bases = set().union(*(base_of(s) for s in U_env)) if U_env else set()
        if info["class"] in ("novel", "interdependent"):
            left = [d for d in dep if not (base_of(d) & supplied_bases)]
            row["cytosol_keeps_dependence"] = bool(left) or (info["class"] == "novel" and not dep)
        # external reading: the same deficit species, entering as host _e
        if host_ext is not None and not U_inh:
            ext = []
            for s in U_env:
                hit = next((host_ext[b] for b in sorted(base_of(s)) if b in host_ext), None)
                if hit is None:
                    ext = None
                    break
                ext.append(hit)
            if ext is None:
                row["external"] = "not_importable"
            else:
                cnet = closure_net or res
                emask = cnet.mask(ext)
                Xp = cnet.close(Xfull | emask) | E0
                rows_e = [i for i in range(Xp.bit_length()) if (emask >> i) & 1]
                Ue = L.solve(Xp, rows_e, [1.0] * len(rows_e))
                row["external"] = "environment" if Ue is not None else "fails_after_closure"
                row["supply_external"] = " ".join(sorted(ext))
                if Ue is not None and info["class"] in ("novel", "interdependent"):
                    eb = set().union(*(base_of(names[i]) for i in Ue)) if Ue else set()
                    left = [d for d in dep if not (base_of(d) & eb)]
                    row["external_keeps_dependence"] = bool(left) or (info["class"] == "novel" and not dep)
        out.append(row)
    return out


def tally(groups) -> dict:
    """groups: [(rows, solo, base_of)] for the merger (solo False) and the
    partners alone (solo True). Per BiGG base metabolite and reading: hybrid
    conversions that keep the dependence, that replace the partner,
    juxtaposed and one-sided conversions, and conversions in the partners
    alone (controls)."""
    T = {}

    def add(b, reading, key):
        T.setdefault(b, {}).setdefault(reading, {}).setdefault(key, 0)
        T[b][reading][key] += 1

    for rows, solo, base_of in groups:
        for r in rows:
            for reading, field, ok in (("cytosol", "supply_env", r.get("cytosol") == "environment"),
                                       ("external", "supply_external", r.get("external") == "environment")):
                if not ok:
                    continue
                if solo:
                    key = "solo"
                elif r["class"] in ("novel", "interdependent"):
                    key = "hybrid_keeps" if r.get(f"{reading}_keeps_dependence") else "hybrid_replaces"
                elif r["class"] == "juxtaposed":
                    key = "juxtaposed"
                else:
                    key = "one_sided"
                for s in r.get(field, "").split():
                    for b in sorted(base_of(s))[:1]:
                        add(b, reading, key)
    return T
