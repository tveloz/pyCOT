"""
organizations.py -- compute_organizations: the standard pyCOT computation of
semi-organizations, organizations and their Hasse diagram.

Since 2026-12 this runs the algorithm of T. Veloz, "Computing irreducible
organizations in reaction networks" (paper_irreducible_orgs/main_bioinf.tex;
implementation and definitions in irreducibles.py):

  1. ERCs and ERC hierarchy               erc.compute_ercs, hierarchy.build_hierarchy
  2. live ERCs, maximal join X^max         irreducibles.live_ercs
  3. Min(E) for every live ERC (Alg. 1)    irreducibles.minimal_sos
  4. irreducible semi-organizations        irreducibles.irreducible_sos
  5. every semi-organization (optional)    irreducibles.enumerate_sos
  6. which are organizations (LP)          irreducibles.SelfMaintenanceLP
  7. Hasse diagram                         irreducibles.SOLattice

Semi-organizations are closed, semi-self-maintaining and (inflow-free)
connected; organizations are the self-maintaining ones (Definition "so").
Irr is the least family of semi-organizations generating all of them by
joins, so steps 1-4 are the structural content of the network and step 5,
whose output can be exponential in |Irr|, is optional (enumerate_all).

Relation to the classical (Dittrich & Speroni di Fenizio 2007) notion, in
which an organization need not be connected nor reactive: every closed,
semi-self-maintaining, reactive set is a join of semi-organizations whose
components are semi-organizations, and it is self-maintaining iff every
component is (Corollary "orgcomp"); the connected ones are what is listed
here. Non-reactive sets (species that trigger nothing) are not listed.

The previous engine (SO0/SOi exploration through fundamental synergies and
complementarities, so_search.py) is kept importable for old scripts but is
no longer used here.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

from .io_pyCOT import build_rndata
from .erc import compute_ercs
from .hierarchy import build_hierarchy
from .closure import ClosureSystem
from .irreducibles import (
    live_ercs, inflow_erc_index, minimal_sos, irreducible_sos, enumerate_sos,
    SOLattice, SelfMaintenanceLP, MinimalSOs, Irreducibles, _bits,
)


@dataclass
class SemiOrganization:
    """
    One semi-organization X.

    species_mask   : quotiented species mask (E_inflow removed), RNData index
                     space; pass it to pyCOT.analysis.decomposition.decompose.
    species_names  : the species of X, E_inflow included, sorted.
    erc_mask       : E(X), the ERCs contained in X (bit j = ercs[j]).
    order          : height in the Hasse diagram of the listed semi-
                     organizations (0 = elementary).
    in_F           : X belongs to Min(E) for some ERC E.
    is_irreducible : X_* != X (only decided for members of F; a semi-
                     organization outside F is reducible).
    is_elementary  : no semi-organization lies strictly inside X.
    lower_join     : X_* (quotiented mask) for members of F, else None.
    novelty        : ERC indices of Nov(X) (empty unless irreducible).
    is_organization: LP verdict, None when not checked.
    flux           : {reaction name: rate} witness when is_organization.
    """
    species_mask: int
    species_names: tuple
    erc_mask: int
    order: int = 0
    in_F: bool = False
    is_irreducible: bool = False
    is_elementary: bool = False
    lower_join: int | None = None
    novelty: tuple = ()
    is_organization: bool | None = None
    flux: dict | None = None

    @property
    def size(self) -> int:
        return len(self.species_names)


@dataclass
class OrganizationsResult:
    """
    Output of compute_organizations.

    semiorganizations : every semi-organization if enumerate_all (and
                        complete), otherwise the members of F (which contain
                        every irreducible); sorted by size.
    irreducibles      : the irreducible ones (always complete when
                        search_complete).
    organizations     : the self-maintaining ones among semiorganizations.
    lattice           : SOLattice (Hasse diagram) of semiorganizations.
    inflow_closure    : names of E_inflow (the bottom of the lattice; not a
                        semi-organization).
    max_semiorganization : quotiented species mask of X^max.
    live              : live ERC indices (E_inflow included if present).
    minimal, irr      : MinimalSOs and Irreducibles (raw outputs).
    search_complete   : Algorithm 1 finished within the time budget.
    enumeration_complete : every semi-organization was listed.
    rn, rn_data, ercs, hier, closure (ClosureSystem), lp (SelfMaintenanceLP)
    stats             : sizes and times (seconds).
    """
    semiorganizations: list
    irreducibles: list
    organizations: list
    lattice: SOLattice
    inflow_closure: tuple
    max_semiorganization: int
    live: list
    minimal: MinimalSOs
    irr: Irreducibles | None
    search_complete: bool
    enumeration_complete: bool
    rn: object
    rn_data: object
    ercs: list
    hier: object
    closure: ClosureSystem
    lp: SelfMaintenanceLP | None
    stats: dict = field(default_factory=dict)
    network_id: str = ""

    def by_mask(self) -> dict:
        return {so.species_mask: so for so in self.semiorganizations}

    def organization_lattice(self) -> SOLattice:
        """Hasse diagram induced on the organizations."""
        return SOLattice.from_masks([o.species_mask for o in self.organizations])

    def names(self, mask: int, *, with_inflow: bool = False) -> list[str]:
        if with_inflow:
            mask |= self.rn_data.E0_mask
        return self.rn_data.bitset_to_names(mask)


def compute_organizations(
    rn,
    *,
    network_id: str = "",
    enumerate_all: bool = True,
    verify_organizations: bool = True,
    max_sos: int | None = None,
    time_budget_s: float | None = None,
    verbose: bool = False,
    counters=None,
) -> OrganizationsResult:
    """
    Semi-organizations, irreducibles, organizations and Hasse diagram of a
    pyCOT ReactionNetwork.

    Parameters
    ----------
    rn : pyCOT ReactionNetwork (e.g. pyCOT.io.functions.read_txt)
    network_id : label carried in rn_data
    enumerate_all : list every semi-organization (overlapping joins of F).
        False: stop at F (the minimal semi-organizations of the ERCs, which
        contain Irr); use it on genome-scale networks, where the number of
        semi-organizations can be exponential in |Irr|.
    verify_organizations : decide self-maintenance (LP) of every listed
        semi-organization.
    max_sos : stop the enumeration after this many semi-organizations
        (enumeration_complete is then False).
    time_budget_s : budget for Algorithm 1 and, separately, the enumeration.
    verbose : print the stages.
    counters : optional metrics.Counters passed to compute_ercs.
    """
    T = {}
    t0 = time.perf_counter()
    rn_data = build_rndata(rn, network_id=network_id)
    ercs = compute_ercs(rn_data, counters=counters, verify=False)
    hier = build_hierarchy(ercs)
    cs = ClosureSystem(ercs, hier)
    live, xmax = live_ercs(ercs)
    T["t_ercs"] = time.perf_counter() - t0
    e0i = inflow_erc_index(ercs, rn_data)
    if verbose:
        print(f"[organizations] {network_id}: {rn_data.n_species} species, "
              f"{rn_data.n_reactions} reactions, {len(ercs)} ERCs ({len(live)} live)", flush=True)

    t = time.perf_counter()
    mins = minimal_sos(ercs, hier, live=live, rn_data=rn_data, cs=cs, time_budget_s=time_budget_s)
    T["t_search"] = time.perf_counter() - t
    t = time.perf_counter()
    irr = irreducible_sos(mins, cs) if mins.complete else None
    T["t_irr"] = time.perf_counter() - t
    if verbose:
        print(f"[organizations] Algorithm 1: |F|={len(mins.F)}"
              + (f", |Irr|={len(irr.irreducible)} ({len(irr.elementary)} elementary)" if irr else
                 " (search stopped by the time budget)"), flush=True)

    states = dict(mins.state)
    upper = None
    enum_complete = False
    t = time.perf_counter()
    if enumerate_all and mins.complete:
        states, enum_complete, upper = enumerate_sos(mins, cs, cap=max_sos,
                                                     time_budget_s=time_budget_s)
        if verbose:
            print(f"[organizations] {len(states)} semi-organizations"
                  + ("" if enum_complete else " (enumeration stopped)"), flush=True)
    T["t_enum"] = time.perf_counter() - t

    t = time.perf_counter()
    # Hasse diagram: from the joins of the enumeration (linear), or, for F
    # alone, by pairwise inclusion (quadratic in |F|)
    lattice = SOLattice.from_upper_covers(upper) if upper is not None else SOLattice.from_masks(states)
    T["t_hasse"] = time.perf_counter() - t

    lp = SelfMaintenanceLP(rn, rn_data) if verify_organizations else None
    E0 = rn_data.E0_mask
    irr_set = set(irr.irreducible) if irr else set()
    elem_set = set(irr.elementary) if irr else set()
    e0bit = 0 if e0i is None else 1 << e0i
    sos, irreducibles, orgs = [], [], []
    for X in lattice.nodes:
        P = states[X][1] & ~e0bit
        so = SemiOrganization(
            species_mask=X,
            species_names=tuple(sorted(rn_data.bitset_to_names(X | E0))),
            erc_mask=P,
            order=lattice.order_of[X],
            in_F=X in mins.F,
            is_irreducible=X in irr_set,
            is_elementary=X in elem_set,
            lower_join=irr.lower_join.get(X) if irr else None,
            novelty=tuple(_bits(irr.novelty.get(X, 0) & ~e0bit)) if irr else (),
        )
        if lp is not None:
            ok, flux = lp(X)
            so.is_organization, so.flux = ok, flux
            if ok:
                orgs.append(so)
        sos.append(so)
        if so.is_irreducible:
            irreducibles.append(so)
    T["t_lp"] = lp.seconds if lp else 0.0

    stats = {
        "n_species": rn_data.n_species, "n_reactions": rn_data.n_reactions,
        "n_ercs": len(ercs), "n_live": len(live) - (1 if e0i in live else 0),
        "n_F": len(mins.F), "n_irr": len(irr_set), "n_elem": len(elem_set),
        "n_sos": len(sos), "n_orgs": len(orgs) if lp else None,
        "n_irr_orgs": sum(1 for s in irreducibles if s.is_organization) if lp else None,
        "search_states": mins.stats["states"], "lp_calls": lp.calls if lp else 0,
        **T,
    }
    if verbose and lp:
        print(f"[organizations] {len(orgs)} organizations among {len(sos)} semi-organizations "
              f"(LP {T['t_lp']:.2f} s)", flush=True)

    return OrganizationsResult(
        semiorganizations=sos, irreducibles=irreducibles, organizations=orgs, lattice=lattice,
        inflow_closure=tuple(sorted(rn_data.bitset_to_names(E0))),
        max_semiorganization=xmax & ~E0, live=live, minimal=mins, irr=irr,
        search_complete=mins.complete, enumeration_complete=enum_complete and mins.complete,
        rn=rn, rn_data=rn_data, ercs=ercs, hier=hier, closure=cs, lp=lp, stats=stats,
        network_id=network_id,
    )
