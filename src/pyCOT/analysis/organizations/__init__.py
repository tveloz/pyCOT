"""
pyCOT.analysis.organizations -- semi-organizations and organizations of
reaction networks (Chemical Organization Theory).

Standard method (irreducibles.py, organizations.py): the algorithm of
T. Veloz, "Computing irreducible organizations in reaction networks"
(projects/COT_Fundamental_Generators_Exploration/paper_irreducible_orgs/):

  ERCs + hierarchy          erc.compute_ercs, hierarchy.build_hierarchy
  live ERCs, X^max          irreducibles.live_ercs
  Algorithm 1: Min(E)       irreducibles.minimal_sos
  irreducibles              irreducibles.irreducible_sos
  all semi-organizations    irreducibles.enumerate_sos
  organizations (LP)        irreducibles.SelfMaintenanceLP
  Hasse diagram             irreducibles.SOLattice
  everything                organizations.compute_organizations

Quick start
-----------
    from pyCOT.io.functions import read_txt
    from pyCOT.analysis.organizations import compute_organizations

    res = compute_organizations(read_txt("network.txt"))
    print(res.stats)                       # |Irr|, |SO|, organizations, times
    for so in res.organizations:
        print(so.order, so.species_names)
    hasse = res.organization_lattice()     # covers among organizations

Legacy (kept importable for old scripts, not used by compute_organizations):
so_search (SO0/SOi exploration through fundamental synergies and
complementarities), synergy, complementarity, fundamental_graph.
"""
from .cot_types import BitSet, RNData, ERCData
from .io_pyCOT import build_rndata, load_rndata
from .erc import compute_ercs
from .hierarchy import build_hierarchy, HierarchyData
from .synergy import compute_synergies_basis_first, SynergyResult
from .complementarity import compute_complementarities, CompResult
from .so_search import compute_elementary_sos, compute_so_hierarchy, ElementarySOResult, SOHierarchyResult
from .max_semiorg import compute_max_semiorganization, max_semiorganization_species
from .self_maintenance import minimize_sv, check_self_maintenance, diagnose_self_maintenance
from .irreducibles import (live_ercs, minimal_producers, minimal_sos, MinimalSOs,
                           irreducible_sos, Irreducibles, enumerate_sos, cover_relation,
                           SOLattice, SelfMaintenanceLP, is_semiorganization)
from .organizations import compute_organizations, OrganizationsResult, SemiOrganization

__all__ = [
    "BitSet", "RNData", "ERCData",
    "build_rndata", "load_rndata",
    "compute_ercs",
    "build_hierarchy", "HierarchyData",
    "compute_synergies_basis_first", "SynergyResult",
    "compute_complementarities", "CompResult",
    "compute_elementary_sos", "compute_so_hierarchy", "ElementarySOResult", "SOHierarchyResult",
    "compute_max_semiorganization", "max_semiorganization_species",
    "minimize_sv", "check_self_maintenance", "diagnose_self_maintenance",
    "live_ercs", "minimal_producers", "minimal_sos", "MinimalSOs",
    "irreducible_sos", "Irreducibles", "enumerate_sos", "cover_relation",
    "SOLattice", "SelfMaintenanceLP", "is_semiorganization",
    "compute_organizations", "OrganizationsResult", "SemiOrganization",
]
