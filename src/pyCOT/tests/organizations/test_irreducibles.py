"""
Tests of the standard organization computation (irreducibles.py,
organizations.compute_organizations), the algorithm of "Computing irreducible
organizations in reaction networks".

  1. Worked example of the paper (Supplementary Section S3): 9 minimal
     semi-organizations, 8 irreducibles (6 elementary), 15 semi-
     organizations; only {f,h,u,v} is not an organization.
  2. e_coli_core (Table 2 / README): |F| = 46, |Irr| = 28 (14 elementary),
     5 irreducible organizations.
  3. On small networks, the enumerated semi-organizations equal those of an
     exhaustive enumeration of the joins of ERCs filtered by the definition
     (closed, semi-self-maintaining, connected), and every member satisfies
     the definition checked on the reactions.
  4. The Hasse diagram: each cover is a strict inclusion with nothing in
     between; every non-minimal set has a cover.
  5. Theorem "Basis": every semi-organization is the join of the
     irreducibles it contains.
  6. The direct LP equals check_self_maintenance.

Run:  python -m pytest src/pyCOT/tests/organizations/test_irreducibles.py -q
"""
import os

import pytest

from pyCOT.io.functions import read_txt
from pyCOT.analysis.organizations import (compute_organizations, is_semiorganization,
                                          check_self_maintenance)

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
DB = os.path.join(REPO, "data", "biochemical_databases")
EXAMPLE = os.path.join(REPO, "projects", "COT_Fundamental_Generators_Exploration",
                       "paper_irreducible_orgs", "example_network.txt")
ECOLI = os.path.join(DB, "BiGG", "bigg_e_coli_core.txt")
SMALL = [EXAMPLE,
         os.path.join(DB, "biomodels_all_txt", "BIOMD0000000602.txt"),
         os.path.join(DB, "biomodels_all_txt", "BIOMD0000000109.txt"),
         os.path.join(REPO, "data", "Examples_tests", "FarmVariants", "Farm_agro_stages.txt")]


def _exhaustive_sos(rn_data, ercs):
    """All joins of ERCs (closure of unions, by saturation), filtered by the
    definition. Exponential; small networks only."""
    from pyCOT.analysis.organizations.closure import ClosureSystem
    from pyCOT.analysis.organizations.hierarchy import build_hierarchy
    cs = ClosureSystem(ercs, build_hierarchy(ercs))
    masks = {e.species_mask for e in ercs if e.min_bases}
    joins = set(masks)
    frontier = list(joins)
    while frontier:
        new = []
        for X in frontier:
            for m in masks:
                if m & ~X:
                    Z = cs.close(X | m)
                    if Z not in joins:
                        joins.add(Z)
                        new.append(Z)
        frontier = new
    return {X for X in joins if is_semiorganization(rn_data, X)}


@pytest.fixture(scope="module")
def example():
    return compute_organizations(read_txt(EXAMPLE))


def test_worked_example(example):
    r = example
    assert r.stats["n_F"] == 9
    assert r.stats["n_irr"] == 8 and r.stats["n_elem"] == 6
    assert r.stats["n_sos"] == 15
    not_org = [so.species_names for so in r.semiorganizations if not so.is_organization]
    assert not_org == [("f", "h", "u", "v")]
    assert r.inflow_closure == ("f",)


def test_ecoli_core():
    r = compute_organizations(read_txt(ECOLI), enumerate_all=False)
    assert (r.stats["n_F"], r.stats["n_irr"], r.stats["n_elem"]) == (46, 28, 14)
    assert r.stats["n_irr_orgs"] == 5


@pytest.mark.parametrize("path", SMALL, ids=os.path.basename)
def test_against_exhaustive(path):
    r = compute_organizations(read_txt(path), verify_organizations=False)
    assert r.enumeration_complete
    listed = {so.species_mask for so in r.semiorganizations}
    assert listed == _exhaustive_sos(r.rn_data, r.ercs)


@pytest.mark.parametrize("path", SMALL, ids=os.path.basename)
def test_hasse_and_basis(path):
    r = compute_organizations(read_txt(path), verify_organizations=False)
    L = r.lattice
    nodes = set(L.nodes)
    for X in L.nodes:
        for Y in L.parents_of[X]:
            assert Y != X and Y & ~X == 0
            assert not any(Z not in (X, Y) and Y & ~Z == 0 and Z & ~X == 0 for Z in nodes)
        below = [Z for Z in nodes if Z != X and Z & ~X == 0]
        assert bool(below) == bool(L.parents_of[X])
        assert (L.order_of[X] == 0) == (not below)
    irr = [so.species_mask for so in r.irreducibles]
    for X in L.nodes:                                    # Theorem "Basis" (a)
        U = 0
        for Z in irr:
            if Z & ~X == 0:
                U |= Z
        assert r.closure.close(U) == X


@pytest.mark.parametrize("path", SMALL, ids=os.path.basename)
def test_lp_matches_check_self_maintenance(path):
    rn = read_txt(path)
    r = compute_organizations(rn)
    sp = {s.name: s for s in rn.species()}
    for so in r.semiorganizations:
        ok = bool(check_self_maintenance([sp[n] for n in so.species_names], rn)[0])
        assert ok == so.is_organization, so.species_names


def test_hasse_rendering(tmp_path, example):
    """plot_hasse writes a PNG whose edges are exactly the covers (checked on
    the DOT source)."""
    pytest.importorskip("graphviz")
    from pyCOT.visualization import hasse
    try:
        hasse._ensure_dot()
    except RuntimeError:
        pytest.skip("Graphviz dot not installed")
    r = example
    masks = [o.species_mask for o in r.organizations]
    g = hasse.hasse_digraph(masks, names_of=r.rn_data.bitset_to_names, close=r.closure.close)
    edges = {tuple(line.strip().rstrip(";").split(" -> ")) for line in g.body if " -> " in line}
    OL = r.organization_lattice()
    assert edges == {(str(Y), str(X)) for X in OL.nodes for Y in OL.parents_of[X]}
    out = hasse.plot_hasse(r, str(tmp_path / "h.png"))
    assert os.path.getsize(out) > 1000
    assert len(hasse.org_irreducible(r)) >= len([s for s in r.irreducibles if s.is_organization])
