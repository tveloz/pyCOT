"""
endosymbiosis_irreducibles.py -- endosymbiotic mergers analysed with the
irreducible semi-organizations (SOs) of the paper "Computing Irreducible
Organizations in Reaction Networks"
(projects/COT_Fundamental_Generators_Exploration/paper_irreducible_orgs).

It replaces endosymbiosis_analysis.py, which used the elementary-SO search of
the earlier engine (so_search.compute_elementary_sos) and imported helpers
from projects/COT_Fundamental_Generators_Legacy/. This module depends only on
src/pyCOT and on gen_v2/engine.py.

1. Networks and food
--------------------
A network is a list of reactions (name, lhs, rhs, comment) parsed from pyCOT's
text format. A FOOD SCENARIO partitions the food F into replenished species
F_r (one inflow reaction  => s  each) and non-replenished species F_n (no
inflow; present only in the initial state), as in Veloz & Hordijk, "The role
of food in autocatalytic sets and chemical organizations". The native inflows
of a model (reactions with empty left-hand side) are always removed first, so
the food is exactly the scenario's; outflows are kept.

The dynamics started from F can only visit subsets of W = clos(F_r u F_n).
The SOs of a network N contained in W are exactly the SOs of the network
N|W whose reactions are those of N with all reactants in W (a set X in W is
closed / semi-self-maintaining in N iff it is so in N|W, because both
networks trigger the same reactions in X). The analysis therefore runs the
engine on N|W, with inflows for F_r only. A species of F_n can be part of an
SO only if the SO regenerates it.

2. The merger
-------------
M = H  (+)  S'  (+)  I, built by merge():
  H   host reactions, unchanged, with the scenario's host food;
  S'  symbiont reactions, every species and reaction name tagged "__endo";
  I   interface reactions (curated strings, written with host names and
      tagged symbiont names).
Two modes:
  free      the symbiont keeps an environment of its own (its scenario food,
            tagged): the old construction of endosymbiosis_analysis.py.
  engulfed  the symbiont's environment IS the host cytosol. Every
            extracellular symbiont species with a host cytosolic counterpart
            (engulf_map) is renamed to that host species, so the symbiont's own
            transporters become the interface. All symbiont exchange
            reactions are removed, except (a) the inflows of
            symbiont_direct_food (e.g. light, which crosses the host), kept
            in the symbiont namespace, and (b) symbiont outflows of a species
            with a host counterpart, which become secretion into the host
            cytosol (e.g. Paracoccus' acetate outflow -> ac_c of the host).

3. What is computed
-------------------
For H alone, S alone (each in its own scenario) and M: E_0 (inflow
closure), ERCs, live ERCs (maximal SO), F (minimal SOs, Algorithm 1 =
minimal_sos_shared) and Irr (irreducible SOs, irreducible_sos), and,
optionally, the organization status (LP) of every irreducible of M.

Synergies/complementarities are NOT computed: the search reads only ERCs,
hierarchy and closure (FundamentalGraph's synergy/complementarity fields are
not used by minimal_sos_shared, ClosureSystem or minimal_producers), and the
synergy stage is the most expensive preprocessing step on genome-scale
networks. Empty placeholders are passed instead.

4. Classification of an irreducible X of M
------------------------------------------
Let R*(X) = R(X) minus R(E_0), the reactions X triggers beyond the inflow
closure, split by origin into host, symbiont and interface reactions.
  host / symbiont   R*(X) has reactions of one side only (no interface).
  hybrid            otherwise.
For a hybrid X and a side A in {host, symbiont}:
  A DEPENDS on the partner in X if some species consumed by A's reactions of
  R(X) is neither produced by A's reactions of R(X) nor in E_0: A uses a
  metabolite that only the partner (or the interface) makes.
  A has NOVEL reactions in X if some of A's reactions in R(X) fire in no SO of
  A alone, i.e. are not triggered by the maximal SO of A in its own scenario.
Classes of hybrid X:
  novel           some side has novel reactions: X runs metabolism that
                  neither partner can run alone (a new metabolic function);
  interdependent  no novel reactions, but some side depends on the partner
                  (cross-feeding of metabolites the partner can already make);
  juxtaposed      neither: X is the coexistence of two self-sufficient parts.
For one-sided X nothing beyond "host"/"symbiont" is reported: such X is an
SO of that side's network.
A novel X is moreover NOVEL_METABOLIC when one of its novel reactions has all
its species in one compartment (chemistry, not transport across a membrane):
the novel reactions of engulfment are often only the symbiont's transporters
meeting host metabolites, which n_novel_metabolic_rxn separates out.

Organizations (LP, irreducibles.SelfMaintenanceLP): lp=True tests every
irreducible of H, S and M, which gives the SM structures (the irreducible
SOs that are organizations) next to the SSM ones; lp="hybrid" only the
hybrid irreducibles of M.

Partner autonomy: an irreducible Y of H alone (or S alone) is AUTONOMOUS in M
if clos_M(Y) triggers no reaction of the other side or interface beyond E_0,
otherwise ABSORBED (the merger pulls the partner in as soon as Y is present).
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
import time
from collections import deque
from dataclasses import dataclass, field
from types import SimpleNamespace

_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
for p in (os.path.join(_repo, "src"),
          os.path.join(_repo, "projects", "COT_Fundamental_Generators_Exploration")):
    if p not in sys.path:
        sys.path.insert(0, p)

TAG = "__endo"


# ===========================================================================
# 1. Reaction lists
# ===========================================================================

@dataclass
class Rxn:
    name: str
    lhs: list            # [(coef:str, species:str)]
    rhs: list
    comment: str = ""

    @property
    def reactants(self) -> set:
        return {s for _, s in self.lhs}

    @property
    def products(self) -> set:
        return {s for _, s in self.rhs}

    def is_inflow(self) -> bool:
        return not self.lhs

    def is_outflow(self) -> bool:
        return bool(self.lhs) and not self.rhs

    def line(self) -> str:
        f = lambda ts: " + ".join(f"{c} {s}" for c, s in ts)
        out = f"{self.name}: {f(self.lhs)} => {f(self.rhs)};"
        return out + (f" {self.comment}" if self.comment else "")


_TERM = re.compile(r"^\s*(?:(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s+)?(\S+)\s*$")


def parse_line(line: str):
    line = line.strip()
    if not line or line.startswith("#") or "=>" not in line:
        return None
    body, _, comment = line.partition(";")
    name, _, eq = body.partition(":")
    lhs_s, _, rhs_s = eq.partition("=>")

    def terms(side):
        out = []
        for t in side.split("+"):
            if not t.strip():
                continue
            m = _TERM.match(t)
            if not m:
                raise ValueError(f"cannot parse term {t!r} in {line!r}")
            out.append((m.group(1) or "1", m.group(2)))
        return out
    return Rxn(name.strip(), terms(lhs_s), terms(rhs_s), comment.strip())


def read_reactions(path: str) -> list[Rxn]:
    with open(path, encoding="utf-8") as fh:
        return [r for r in (parse_line(l) for l in fh) if r is not None]


def write_reactions(rxns: list[Rxn], path: str, header: str = "") -> str:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        if header:
            fh.write("".join(f"# {h}\n" for h in header.splitlines()))
        fh.write("\n".join(r.line() for r in rxns) + "\n")
    return path


def species_of(rxns) -> set:
    return {s for r in rxns for s in r.reactants | r.products}


def closure(rxns: list[Rxn], seed: set) -> set:
    """Smallest set containing `seed` and the products of every reaction
    whose reactants it contains (inflows fire always)."""
    X = set(seed)
    missing = []
    by_sp: dict[str, list[int]] = {}
    q = deque()
    for i, r in enumerate(rxns):
        need = r.reactants - X
        missing.append(len(need))
        for s in need:
            by_sp.setdefault(s, []).append(i)
        if not need:
            q.append(i)
    while q:
        for s in rxns[q.popleft()].products:
            if s not in X:
                X.add(s)
                for j in by_sp.get(s, ()):
                    missing[j] -= 1
                    if missing[j] == 0:
                        q.append(j)
    return X


def triggered(rxns: list[Rxn], X: set) -> list[Rxn]:
    return [r for r in rxns if r.reactants <= X]


# ===========================================================================
# 2. Food scenarios
# ===========================================================================

@dataclass
class Food:
    """replenished: species with an inflow (F_r).
    nonreplenished: food present initially, without inflow (F_n).
    pool: the other species present initially (inherited cofactor pool P).
      pool=None  -> reading (A), classical COT: no restriction, every SO of the
                    network counts (as if every species could be present
                    initially). F_n then differs from absent food only in name.
      pool=list  -> reading (B), reachable: the network is restricted to
                    W = clos(F_r u F_n u P), so only SOs that the dynamics
                    started from F_r u F_n u P can visit are counted."""
    replenished: list = field(default_factory=list)
    nonreplenished: list = field(default_factory=list)
    pool: list | None = None

    @property
    def all(self) -> list:
        return list(self.replenished) + list(self.nonreplenished)


def apply_food(rxns: list[Rxn], food: Food, prefix: str = "INFLOW") -> tuple[list[Rxn], set]:
    """Native inflows removed, one inflow per replenished species added; in
    reading (B) the network is restricted to W = clos(F_r u F_n u P).
    Returns (reactions, W) (W = all species in reading (A))."""
    known = species_of(rxns)
    for s in food.all:
        if s not in known:
            raise KeyError(f"food species {s!r} does not occur in the network")
    base = [r for r in rxns if not r.is_inflow()]
    inflows = [Rxn(f"{prefix}_{i}", [], [("1", s)], f"food (replenished): {s}")
               for i, s in enumerate(food.replenished)]
    if food.pool is None:
        return inflows + base, known
    W = closure(base, set(food.all) | (set(food.pool) & known))
    return inflows + triggered(base, W), W


# ===========================================================================
# 3. Merger
# ===========================================================================

def _is_extracellular(s: str) -> bool:
    return s.endswith("_e") or s.endswith("_e0")


def merge(host: list[Rxn], symb: list[Rxn], *, interface: list[str],
          mode: str, engulf_map: dict | None = None,
          secretion_map: dict | None = None) -> tuple[list[Rxn], dict]:
    """host, symb: the partners' raw reactions. Inflows are copied (tagged on
    the symbiont side; in mode 'engulfed' symbiont inflows are dropped) and
    are replaced afterwards by the food of M (apply_food). Returns
    (reactions of M, side) with side[name] in {'host','symb','iface'}."""
    side: dict[str, str] = {}
    out: list[Rxn] = []
    for r in host:
        side[r.name] = "host"
        out.append(r)
    emap = dict(engulf_map or {}) if mode == "engulfed" else {}
    smap = dict(secretion_map or {}) if mode == "engulfed" else {}
    sp = lambda s: emap.get(s, s + TAG)
    if mode == "engulfed":
        for r in symb:
            if r.is_inflow():
                continue                              # replaced by host supply / direct food
            if r.is_outflow():
                (c, s), = r.lhs if len(r.lhs) == 1 else ((None, None),)
                if s in smap:                         # secretion into the host cytosol
                    nr = Rxn(f"SECRETE_{r.name}{TAG}", [(c, s + TAG)], [(c, smap[s])],
                             f"symbiont secretion into host: {s} -> {smap[s]}")
                    side[nr.name] = "iface"
                    out.append(nr)
                continue                              # other symbiont outflows: dropped
            nr = Rxn(r.name + TAG, [(c, sp(s)) for c, s in r.lhs],
                     [(c, sp(s)) for c, s in r.rhs], r.comment)
            side[nr.name] = "symb"
            out.append(nr)
    elif mode == "free":
        for r in symb:
            nr = Rxn(r.name + TAG, [(c, s + TAG) for c, s in r.lhs],
                     [(c, s + TAG) for c, s in r.rhs], r.comment)
            side[nr.name] = "symb"
            out.append(nr)
    else:
        raise ValueError(mode)
    for line in interface:
        r = parse_line(line)
        side[r.name] = "iface"
        out.append(r)
    names = [r.name for r in out]
    if len(names) != len(set(names)):
        dup = sorted({n for n in names if names.count(n) > 1})
        raise ValueError(f"duplicate reaction names in merger: {dup[:10]}")
    return out, side


def engulf_maps(host_species: set, symb: list[Rxn], counterpart) -> tuple[dict, dict]:
    """engulf_map: extracellular symbiont species -> host cytosolic species;
    secretion_map: symbiont species with an outflow and a host counterpart.
    counterpart(symbiont_species) -> candidate host names, best first."""
    def first(s):
        for c in counterpart(s):
            if c in host_species:
                return c
        return None
    emap, smap = {}, {}
    for s in species_of(symb):
        if _is_extracellular(s):
            c = first(s)
            if c:
                emap[s] = c
    for r in symb:
        if r.is_outflow() and len(r.lhs) == 1:
            s = r.lhs[0][1]
            if not _is_extracellular(s):
                c = first(s)
                if c:
                    smap[s] = c
    return emap, smap


def bigg_counterpart(s: str) -> list[str]:
    """BiGG symbiont species -> host cytosolic BiGG names."""
    base = re.sub(r"_[a-z]$", "", s)
    return [base + "_c"]


def modelseed_counterpart(species_tsv: str):
    """ModelSEED species (cpdNNNNN_e0) -> host BiGG cytosolic names, through
    the BiGG aliases of the species table written by
    real_data/convert_modelseed_table.py."""
    aliases = {}
    with open(species_tsv, encoding="utf-8") as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 3 and p[2]:
                aliases[p[0]] = p[2].split(",")

    def f(s):
        return [a.replace("-", "__") + "_c" for a in aliases.get(s, [])] + \
               [a + "_c" for a in aliases.get(s, [])]
    return f


# ===========================================================================
# 4. The engine
# ===========================================================================

@dataclass
class NetResult:
    label: str
    path: str
    rn_obj: object
    rn: object
    e0: int
    n_ercs: int
    n_live: int
    live_species: set
    F: set
    irr: list
    elementary: set
    lower: dict
    close: object
    complete: bool
    times: dict

    def names(self, mask: int) -> set:
        return set(self.rn.bitset_to_names(mask | self.e0))

    def mask(self, names) -> int:
        idx = self._idx()
        m = 0
        for s in names:
            if s in idx:
                m |= 1 << idx[s]
        return m

    def _idx(self):
        if not hasattr(self, "_ix"):
            self._ix = {s: i for i, s in enumerate(self.rn.species_names)}
        return self._ix


def run_engine(path: str, label: str, *, time_budget_s: float | None = 3600.0,
               log=print) -> NetResult:
    from pyCOT.io.functions import read_txt
    from pyCOT.analysis.organizations.io_pyCOT import build_rndata
    from pyCOT.analysis.organizations.erc import compute_ercs
    from pyCOT.analysis.organizations.hierarchy import build_hierarchy
    from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph
    from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                         max_semiorganization_species)
    from gen_v2.engine import minimal_sos_shared, irreducible_sos

    T = {}
    t = time.perf_counter()
    rn_obj = read_txt(path, exact_names=True)
    rn = build_rndata(rn_obj, network_id=label)
    T["read"] = time.perf_counter() - t
    t = time.perf_counter()
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    T["ercs"] = time.perf_counter() - t
    empty = SimpleNamespace(fundamental=[])        # not read by the search (module doc, sec. 3)
    g = FundamentalGraph(ercs, hier, empty, empty)
    act, _ = compute_max_semiorganization(ercs)
    am = max_semiorganization_species(ercs, act) | rn.E0_mask
    n_live = sum(1 for i in range(g.n) if not (g.species_mask[i] & ~am)
                 and g.species_mask[i] != rn.E0_mask)
    t = time.perf_counter()
    A = minimal_sos_shared(g, ercs, alive_mask=am, time_budget_s=time_budget_s)
    I = irreducible_sos(A["sos"], A["close"], bottom=rn.E0_mask)
    T["search"] = time.perf_counter() - t
    res = NetResult(label, path, rn_obj, rn, rn.E0_mask, len(ercs), n_live,
                    set(rn.bitset_to_names(am)), set(A["sos"]), list(I["irreducible"]),
                    set(I["elementary"]), dict(I["lower_cover"]), A["close"],
                    bool(A["complete"]), T)
    log(f"  [{label}] species={rn.n_species} reactions={rn.n_reactions} |E0|={bin(rn.E0_mask).count('1')} "
        f"ERCs={len(ercs)} live={n_live} |F|={len(res.F)} |Irr|={len(res.irr)} "
        f"(elementary {len(res.elementary)}) complete={res.complete} "
        f"t: ercs {T['ercs']:.1f}s, search {T['search']:.1f}s")
    return res


def lp_of(res: NetResult):
    """The self-maintenance LP of a network, built once (the stoichiometric
    matrix is shared by all calls): irreducibles.SelfMaintenanceLP, the same
    program as check_self_maintenance without one sub-network per set."""
    if getattr(res, "_lp", None) is None:
        from pyCOT.analysis.organizations.irreducibles import SelfMaintenanceLP
        res._lp = SelfMaintenanceLP(res.rn_obj, res.rn)
    return res._lp


def is_organization(res: NetResult, X: int) -> bool:
    """X: irreducible as stored by the engine (E0 bits removed)."""
    return bool(lp_of(res)(X)[0])


def is_organization_reference(res: NetResult, X: int) -> bool:
    """The slow reference (one sub-network per set), for cross-checks."""
    from pyCOT.analysis.organizations.self_maintenance import check_self_maintenance
    nm = res.names(X)
    return bool(check_self_maintenance([s for s in res.rn_obj.species() if s.name in nm],
                                       res.rn_obj)[0])


def organization_status(res: NetResult) -> dict:
    """irreducible -> is it an organization (LP)."""
    return {X: is_organization(res, X) for X in res.irr}


_COMP = re.compile(r"_([a-z]{1,2}\d?)$")


def compartment(s: str) -> str:
    m = _COMP.search(s)
    return m.group(1) if m else ""


def membrane_reactions(rxns: list[Rxn]) -> set:
    """Names of the reactions whose species lie in more than one compartment
    (transport, group translocation, membrane energetics). The others are
    'metabolic' in the sense used for novel_metabolic: chemistry inside one
    compartment."""
    return {r.name for r in rxns if len({compartment(s) for s in r.reactants | r.products}) > 1}


# ===========================================================================
# 5. Classification
# ===========================================================================

def classify_irreducibles(M: NetResult, rxns_M: list[Rxn], side: dict,
                          live_rxn_host: set, live_rxn_symb: set, *, lp: bool = False,
                          membrane: set | None = None) -> list[dict]:
    """One row per irreducible of M (module doc, sec. 4). live_rxn_host /
    live_rxn_symb: names (in M) of the reactions that fire in the maximal SO
    of the partner alone. membrane: names (in M) of the reactions spanning
    several compartments; a novel X is also novel_metabolic when some novel
    reaction is not one of them."""
    membrane = membrane or set()
    E0 = M.names(0)
    R_E0 = {r.name for r in triggered(rxns_M, E0)}
    rows = []
    for k, X in enumerate(sorted(M.irr, key=lambda m: (bin(m).count("1"), m))):
        nm = M.names(X)
        RX = triggered(rxns_M, nm)
        star = [r for r in RX if r.name not in R_E0]
        sides = {side[r.name] for r in star}
        row = {"id": f"I{k}", "n_species": len(nm - E0), "n_reactions_beyond_E0": len(star),
               "elementary": X in M.elementary,
               "n_host_rxn": sum(side[r.name] == "host" for r in star),
               "n_symb_rxn": sum(side[r.name] == "symb" for r in star),
               "n_iface_rxn": sum(side[r.name] == "iface" for r in star)}
        if sides <= {"host"}:
            row["side"], row["class"] = "host", "host"
        elif sides <= {"symb"}:
            row["side"], row["class"] = "symbiont", "symbiont"
        else:
            row["side"] = "hybrid"
            dep, novel = {}, {}
            for A, live in (("host", live_rxn_host), ("symb", live_rxn_symb)):
                RA = [r for r in RX if side[r.name] == A]
                cons = set().union(*(r.reactants for r in RA)) if RA else set()
                prod = set().union(*(r.products for r in RA)) if RA else set()
                dep[A] = sorted(cons - prod - E0)
                novel[A] = sorted(r.name for r in RA if not r.is_inflow() and r.name not in live)
            row["host_depends_on"] = " ".join(dep["host"])
            row["symb_depends_on"] = " ".join(dep["symb"])
            row["novel_host_rxn"] = " ".join(novel["host"])
            row["novel_symb_rxn"] = " ".join(novel["symb"])
            row["interface_rxn"] = " ".join(sorted(r.name for r in star if side[r.name] == "iface"))
            all_novel = novel["host"] + novel["symb"]
            row["n_novel_rxn"] = len(all_novel)
            row["n_novel_metabolic_rxn"] = sum(1 for n in all_novel if n not in membrane)
            if novel["host"] or novel["symb"]:
                row["class"] = "novel"
            elif dep["host"] or dep["symb"]:
                row["class"] = "interdependent"
            else:
                row["class"] = "juxtaposed"
        if lp is True or (lp == "hybrid" and row["side"] == "hybrid"):
            row["organization"] = is_organization(M, X)
        row["species_beyond_E0"] = " ".join(sorted(nm - E0))
        rows.append(row)
    return rows


def autonomy(P: NetResult, M: NetResult, rxns_M: list[Rxn], side: dict, own: str,
             rename, per_irr: dict | None = None) -> dict:
    """For every irreducible Y of a partner P alone: is clos_M((Y minus E0_P)
    u E0_M) still one-sided (autonomous) or does it trigger the other side
    (absorbed)?
    rename: partner species name -> name in M (None = not in M).
    per_irr, if given, receives Y -> 'autonomous' / 'absorbed' / 'not_in_M'."""
    E0 = M.names(0)
    R_E0 = {r.name for r in triggered(rxns_M, E0)}
    known = set(M.rn.species_names)
    out = {"autonomous": 0, "absorbed": 0, "not_in_M": 0}
    E0_P = P.names(0)
    for Y in P.irr:
        # only what Y adds to the partner's own E0: the partner's food is not
        # food of the merger (e.g. the symbiont's glucose medium), so carrying
        # E0_P over would trigger the other side spuriously
        nm = {rename(s) for s in P.names(Y) - E0_P}
        nm.discard(None)
        if not nm <= known:
            out["not_in_M"] += 1        # Y uses species M lacks (e.g. dropped exchanges)
            if per_irr is not None:
                per_irr[Y] = "not_in_M"
            continue
        Z = M.close(M.mask(nm) | M.e0)
        others = {side[r.name] for r in triggered(rxns_M, M.names(Z)) if r.name not in R_E0} - {own}
        verdict = "absorbed" if others else "autonomous"
        out[verdict] += 1
        if per_irr is not None:
            per_irr[Y] = verdict
    return out


# ===========================================================================
# 6. A whole case
# ===========================================================================

@dataclass
class Case:
    """host_path / symb_path: pyCOT text networks. host_food / symb_food:
    scenario of each partner ALONE. In mode 'engulfed' the merged network
    gets host_food plus symb_direct_food; in mode 'free' it gets host_food
    and symb_food (tagged). Names are the partners' own."""
    name: str
    host_path: str
    symb_path: str
    mode: str
    host_food: Food
    symb_food: Food
    interface: list = field(default_factory=list)
    symb_direct_food: list = field(default_factory=list)
    host_delete_reactions: set = field(default_factory=set)
    host_delete_compartments: tuple = ()
    counterpart: object = None            # symbiont species -> host candidates (engulfed)
    notes: str = ""


def prepare_host(case: Case) -> list[Rxn]:
    rx = read_reactions(case.host_path)
    if case.host_delete_reactions:
        missing = case.host_delete_reactions - {r.name for r in rx}
        if missing:
            raise KeyError(f"host reactions to delete not found: {sorted(missing)}")
        rx = [r for r in rx if r.name not in case.host_delete_reactions]
    if case.host_delete_compartments:
        suf = tuple(case.host_delete_compartments)
        rx = [r for r in rx if not any(s.endswith(suf) for s in r.reactants | r.products)]
    return rx


def run_case(case: Case, out_dir: str, *, lp: bool = False, budget: float = 3600.0,
             return_results: bool = False):
    """Run a case; writes log.txt, irreducibles_merged.csv, summary.json.
    Returns the summary dict, or with return_results=True a namespace with
    summary, H, S, M (NetResult), rows (classification of Irr(M)) and
    status_h / status_s (partner irreducible -> autonomous/absorbed/not_in_M)."""
    os.makedirs(out_dir, exist_ok=True)
    logf = open(os.path.join(out_dir, "log.txt"), "w", encoding="utf-8")

    def log(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    log(f"=== case {case.name}  (mode {case.mode}) ===")
    if case.notes:
        log(case.notes)
    host_raw = prepare_host(case)
    symb_raw = read_reactions(case.symb_path)

    host_alone, W_h = apply_food(host_raw, case.host_food, "INFLOW_H")
    symb_alone, W_s = apply_food(symb_raw, case.symb_food, "INFLOW_S")

    if case.mode == "engulfed":
        emap, smap = engulf_maps(species_of(host_raw), symb_raw, case.counterpart)
        log(f"engulfment: {len(emap)} extracellular symbiont species mapped to the host cytosol, "
            f"{len(smap)} symbiont outflows turned into secretion to the host")
        log("  mapped: " + ", ".join(f"{a}->{b}" for a, b in sorted(emap.items())))
        if smap:
            log("  secreted: " + ", ".join(f"{a}->{b}" for a, b in sorted(smap.items())))
        sp_map = lambda s: emap.get(s, s + TAG)
        merged_full, side = merge(host_raw, symb_raw, interface=case.interface, mode="engulfed",
                                  engulf_map=emap, secretion_map=smap)
        merged_food = Food(case.host_food.replenished + [sp_map(s) for s in case.symb_direct_food],
                           list(case.host_food.nonreplenished))
    else:
        emap, smap = {}, {}
        sp_map = lambda s: s + TAG
        merged_full, side = merge(host_raw, symb_raw, interface=case.interface, mode="free")
        merged_food = Food(case.host_food.replenished + [sp_map(s) for s in case.symb_food.replenished],
                           case.host_food.nonreplenished + [sp_map(s) for s in case.symb_food.nonreplenished])
    if case.host_food.pool is not None or case.symb_food.pool is not None:
        # reading (B): the merged cell inherits both pools
        merged_food.pool = list(case.host_food.pool or []) + [sp_map(s) for s in (case.symb_food.pool or [])]

    merged_rx, W_m = apply_food(merged_full, merged_food, "INFLOW")
    for r in merged_rx:
        if r.is_inflow():           # side of a food inflow = side of its species
            side[r.name] = "symb" if r.rhs[0][1].endswith(TAG) else "host"

    p_h = write_reactions(host_alone, os.path.join(out_dir, "host_alone.txt"),
                          f"case {case.name}: host alone, food {case.host_food}")
    p_s = write_reactions(symb_alone, os.path.join(out_dir, "symbiont_alone.txt"),
                          f"case {case.name}: symbiont alone, food {case.symb_food}")
    p_m = write_reactions(merged_rx, os.path.join(out_dir, "merged.txt"),
                          f"case {case.name}: merged ({case.mode}), food {merged_food}, "
                          f"direct symbiont food {case.symb_direct_food}")
    log(f"networks: host {len(host_alone)} rxn, symbiont {len(symb_alone)} rxn, merged {len(merged_rx)} rxn "
        f"(interface {sum(side[r.name] == 'iface' for r in merged_rx)})")

    H = run_engine(p_h, "host", time_budget_s=budget, log=log)
    S = run_engine(p_s, "symbiont", time_budget_s=budget, log=log)
    M = run_engine(p_m, "merged", time_budget_s=budget, log=log)

    live_h = {r.name for r in triggered(host_alone, H.live_species)}
    live_s = {r.name + TAG for r in triggered(symb_alone, S.live_species)}
    membrane = membrane_reactions(host_raw) | {n + TAG for n in membrane_reactions(symb_raw)} \
        | {n for n, sd in side.items() if sd == "iface"}
    t_lp = time.perf_counter()
    rows = classify_irreducibles(M, merged_rx, side, live_h, live_s, lp=lp, membrane=membrane)
    org_h = org_s = None
    if lp is True:                       # SM structures of the partners too
        org_h, org_s = organization_status(H), organization_status(S)
    t_lp = time.perf_counter() - t_lp
    if lp:
        log(f"LP: {sum(getattr(x, '_lp', None).calls for x in (H, S, M) if getattr(x, '_lp', None))} "
            f"programs in {t_lp:.1f} s")

    from collections import Counter
    cls = Counter(r["class"] for r in rows)
    status_h, status_s = {}, {}
    aut_h = autonomy(H, M, merged_rx, side, "host", lambda s: s, status_h)
    aut_s = autonomy(S, M, merged_rx, side, "symb", sp_map, status_s)

    def sz(ms, res):
        v = sorted(bin(m & ~res.e0).count("1") for m in ms)
        return {"n": len(v), "max": v[-1] if v else 0,
                "median": v[len(v) // 2] if v else 0}

    # E0 gain: species of E0(M) that are not images of E0(H) or E0(S) -- what
    # becomes reachable from the food only because of the merger
    e0_parts = set(H.names(0)) | {sp_map(s) for s in S.names(0)}
    e0_gain = sorted(M.names(0) - e0_parts)
    log(f"E0: host {bin(H.e0).count('1')}, symbiont {bin(S.e0).count('1')}, merged "
        f"{bin(M.e0).count('1')}; gained by the merger ({len(e0_gain)}): {' '.join(e0_gain[:40])}"
        + (" ..." if len(e0_gain) > 40 else ""))

    summary = {
        "case": case.name, "mode": case.mode, "E0_gain": e0_gain,
        "host_food": vars(case.host_food), "symb_food": vars(case.symb_food),
        "symb_direct_food": case.symb_direct_food, "n_interface_given": len(case.interface),
        "n_engulf_mapped": len(emap), "n_secretion": len(smap),
        "host": {"E0": bin(H.e0).count("1"), "ercs": H.n_ercs, "live": H.n_live,
                 "irr": sz(H.irr, H), "F": len(H.F), "complete": H.complete, "times": H.times},
        "symbiont": {"E0": bin(S.e0).count("1"), "ercs": S.n_ercs, "live": S.n_live,
                     "irr": sz(S.irr, S), "F": len(S.F), "complete": S.complete, "times": S.times},
        "merged": {"E0": bin(M.e0).count("1"), "ercs": M.n_ercs, "live": M.n_live,
                   "irr": sz(M.irr, M), "F": len(M.F), "complete": M.complete, "times": M.times},
        "classes": dict(cls),
        "autonomy_host_irr": aut_h, "autonomy_symb_irr": aut_s,
    }
    summary["classes_novel_metabolic"] = sum(1 for r in rows if r.get("n_novel_metabolic_rxn"))
    summary["lp_mode"] = {True: "all", "hybrid": "hybrid", False: "none"}[lp]
    if lp:
        summary["lp_seconds"] = round(t_lp, 1)
        summary["organizations"] = {c: sum(1 for r in rows if r["class"] == c and r.get("organization"))
                                    for c in cls if any("organization" in r for r in rows if r["class"] == c)}
        summary["organizations_novel_metabolic"] = sum(
            1 for r in rows if r.get("organization") and r.get("n_novel_metabolic_rxn"))
    if lp is True:
        summary["host"]["irr_organizations"] = sum(org_h.values())
        summary["symbiont"]["irr_organizations"] = sum(org_s.values())
        summary["merged"]["irr_organizations"] = sum(1 for r in rows if r.get("organization"))
        # partner organizations that stay autonomous / are absorbed in the merger
        summary["autonomy_host_org"] = dict(Counter(status_h[X] for X, o in org_h.items() if o))
        summary["autonomy_symb_org"] = dict(Counter(status_s[X] for X, o in org_s.items() if o))
    log(f"\nIrr(H)={len(H.irr)}  Irr(S)={len(S.irr)}  Irr(M)={len(M.irr)}")
    log(f"classes of Irr(M): {dict(cls)}")
    log(f"host irreducibles in M: {aut_h};  symbiont irreducibles in M: {aut_s}")
    if lp:
        log(f"organizations among Irr(M), by class: {summary['organizations']}")
    for r in rows:
        if r["class"] == "novel":
            log(f"  novel {r['id']} ({r['n_species']} sp): host-novel [{r['novel_host_rxn']}] "
                f"symb-novel [{r['novel_symb_rxn']}] host needs [{r['host_depends_on']}] "
                f"symb needs [{r['symb_depends_on']}]")

    keys = sorted({k for r in rows for k in r}, key=lambda k: (k == "species_beyond_E0", k))
    first = ["id", "side", "class", "n_species", "elementary", "organization"]
    keys = [k for k in first if k in keys] + [k for k in keys if k not in first]
    with open(os.path.join(out_dir, "irreducibles_merged.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1, default=str)
    logf.close()
    if return_results:
        return SimpleNamespace(summary=summary, H=H, S=S, M=M, rows=rows,
                               status_h=status_h, status_s=status_s, org_h=org_h, org_s=org_s,
                               host_alone=host_alone, symb_alone=symb_alone,
                               merged_rx=merged_rx, side=side, sp_map=sp_map)
    return summary
