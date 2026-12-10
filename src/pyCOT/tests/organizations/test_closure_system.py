"""
Tests of pyCOT.analysis.organizations.closure.ClosureSystem against the two
reaction-level closures of the library (closure_opt and the naive
closure_oracle), on networks of different kinds and sizes.

  1. close(X) == closure_opt(X) == closure_oracle(X) for random species sets X
     (sparse and dense) and for unions of random ERCs.
  2. close_ercs(P): its S equals close(union of the ERCs of P); its P is the
     canonical generator ercs_in(S) and a down-set of the hierarchy; its
     req/prod equal req(S)/prod(S) computed from the reactions active in S.
  3. extend is incremental: extend(close_ercs(P1), P2) == close_ercs(P1 | P2).
  4. join(A, B) == close(A | B).

Run:  python -m pytest src/pyCOT/tests/organizations/test_closure_system.py -q
"""
import os
import random

import pytest

from pyCOT.io.functions import read_txt
from pyCOT.analysis.organizations.io_pyCOT import build_rndata
from pyCOT.analysis.organizations.erc import compute_ercs
from pyCOT.analysis.organizations.hierarchy import build_hierarchy
from pyCOT.analysis.organizations.closure import ClosureSystem, closure_opt
from pyCOT.analysis.organizations.closure_oracle import closure_oracle

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
DB = os.path.join(REPO, "data", "biochemical_databases")
NETWORKS = [
    os.path.join(REPO, "projects", "COT_Fundamental_Generators_Exploration", "paper_irreducible_orgs",
                 "example_network.txt"),                         # worked example of the paper (E0 = {f})
    os.path.join(DB, "biomodels_all_txt", "BIOMD0000000602.txt"),    # synergy of degree 3
    os.path.join(DB, "biomodels_interesting", "BIOMD0000000183.txt"),
    os.path.join(DB, "BiGG", "bigg_e_coli_core.txt"),
    os.path.join(DB, "BiGG", "bigg_iAB_RBC_283.txt"),
    os.path.join(REPO, "data", "synthetic", "binary_polymer", "bpm_0005.txt"),
]
N_RANDOM = 60


def _load(path):
    rn = build_rndata(read_txt(path), network_id=os.path.basename(path))
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    return rn, ercs, hier, ClosureSystem(ercs, hier)


@pytest.fixture(scope="module", params=[p for p in NETWORKS if os.path.exists(p)],
                ids=lambda p: os.path.basename(p))
def net(request):
    return _load(request.param)


def _random_species(rn, rnd, density):
    X = 0
    for s in range(rn.n_species):
        if rnd.random() < density:
            X |= 1 << s
    return X & ~rn.E0_mask


def _random_ercs(n, rnd, k):
    P = 0
    for i in rnd.sample(range(n), min(k, n)):
        P |= 1 << i
    return P


def _req_prod_from_reactions(rn, S):
    supp = prod = 0
    for s, p in zip(rn.supp_q, rn.prod_q):
        if s & ~S == 0:
            supp |= s
            prod |= p
    return supp & ~prod, prod


def test_close_equals_reaction_level_closures(net):
    rn, ercs, hier, cs = net
    rnd = random.Random(1)
    inv = list(rn.species_to_reactions)
    sets = [0] + [_random_species(rn, rnd, d) for d in (0.01, 0.05, 0.2) for _ in range(N_RANDOM // 3)]
    for _ in range(N_RANDOM // 3):
        P = _random_ercs(len(ercs), rnd, rnd.randint(1, 4))
        U = 0
        for i in range(len(ercs)):
            if P >> i & 1:
                U |= ercs[i].species_mask
        sets.append(U & ~rn.E0_mask)
    for X in sets:
        c = cs.close(X)
        assert c == closure_opt(rn.supp_q, rn.prod_q, X, inv)
        assert c == closure_oracle(rn.supp_q, rn.prod_q, X)


def test_close_ercs_coordinates(net):
    rn, ercs, hier, cs = net
    rnd = random.Random(2)
    e0 = [i for i, e in enumerate(ercs) if not e.min_bases]       # the E0 ERC, if any
    for _ in range(N_RANDOM):
        P0 = _random_ercs(len(ercs), rnd, rnd.randint(1, 4)) & ~sum(1 << i for i in e0)
        S, P, rho, pr = cs.close_ercs(P0)
        U = 0
        for i in range(len(ercs)):
            if P0 >> i & 1:
                U |= ercs[i].species_mask
        assert S == cs.close(U)
        assert P == cs.ercs_in(S)                                  # canonical generator
        for i in range(len(ercs)):                                  # a down-set
            if P >> i & 1:
                assert all(P >> j & 1 for j in hier.descendants[i])
        req, prod = _req_prod_from_reactions(rn, S)
        assert ClosureSystem.req((S, P, rho, pr)) == req
        assert ClosureSystem.prod((S, P, rho, pr)) & ~rn.E0_mask == prod


def test_extend_is_incremental(net):
    rn, ercs, hier, cs = net
    rnd = random.Random(3)
    for _ in range(N_RANDOM):
        P1 = _random_ercs(len(ercs), rnd, rnd.randint(1, 3))
        P2 = _random_ercs(len(ercs), rnd, rnd.randint(1, 3))
        assert cs.extend(cs.close_ercs(P1), P2) == cs.close_ercs(P1 | P2)


def test_join(net):
    rn, ercs, hier, cs = net
    rnd = random.Random(4)
    for _ in range(N_RANDOM):
        A = cs.close_ercs(_random_ercs(len(ercs), rnd, 2))[0]
        B = cs.close_ercs(_random_ercs(len(ercs), rnd, 2))[0]
        assert cs.join(A, B) == cs.close(A | B)
        assert cs.join(A, B) == cs.close_ercs(cs.ercs_in(A) | cs.ercs_in(B))[0]
