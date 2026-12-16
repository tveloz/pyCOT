"""
Tests of pyCOT.analysis.cognitive_domain.

  1. RN0 of the Cognitive Domain draft: the closed cognitive cone has exactly
     5 elementary modes; the draft's v1..v5 lie in the domain but have rank 4.
  2. Double description == brute-force extreme-ray enumeration on random
     small matrices.
  3. Proposition A on random matrices: overproducible and conserved species
     are complementary.
  4. Proposition B on random organizations: d is controllable iff y^T d >= 0
     for every conservation law (dual LP oracle).
  5. A conserved moiety (E + EA): loss of E is uncontrollable with a
     certificate, reshuffling E -> EA is controllable, and the organization
     cannot dissolve itself (Proposition C).
  6. Bounded capacity: recovery time = 1 / tolerance; tolerance monotone in kappa.
  7. Attribution of losses.

Run:  python -m pytest src/pyCOT/tests/cognitive_domain -q
"""
import itertools

import numpy as np
import pytest
from scipy.optimize import linprog

from pyCOT.io.functions import read_txt
from pyCOT.analysis.cognitive_domain import (
    ProcessSpace, process_space, classify_process, domain_witness, repertoire,
    conservation_laws, elementary_modes, cognitive_control, tolerance, recovery_time,
    capacity_profile, transition, attribute)

S_RN0 = np.array([[1, -1, 0, -1, 0],
                  [0, 1, -1, 1, 0],
                  [0, 0, 1, -1, -1]], float)
RN0 = ProcessSpace(S_RN0, ("l", "s1", "s2"), ("r1", "r2", "r3", "r4", "r5"))


def brute_force_rays(S):
    """Extreme rays of {v >= 0, S v >= 0} by enumerating n-1 tight constraints."""
    m, n = S.shape
    A = np.vstack([np.eye(n), S])
    rays = []
    for rows in itertools.combinations(range(A.shape[0]), n - 1):
        M = A[list(rows)]
        if np.linalg.matrix_rank(M) < n - 1:
            continue
        r = np.linalg.svd(M)[2][-1]
        for c in (r, -r):
            if np.all(A @ c >= -1e-9):
                c = c / np.abs(c).max()
                if not any(np.allclose(c, q, atol=1e-7) for q in rays):
                    rays.append(c)
    return rays


def same_rays(R1, R2):
    n1 = [r / np.abs(r).max() for r in R1]
    n2 = [r / np.abs(r).max() for r in R2]
    return len(n1) == len(n2) and all(any(np.allclose(a, b, atol=1e-7) for b in n2) for a in n1)


# 1 ──────────────────────────────────────────────────────────────────────────
def test_rn0_elementary_modes():
    E = elementary_modes(RN0)
    expected = [[1, 0, 0, 0, 0], [1, 0, 1, 1, 0], [1, 1, 0, 0, 0],
                [1, 1, 1, 0, 0], [1, 1, 1, 0, 1]]
    assert sorted(E.astype(int).tolist()) == sorted(expected)
    draft = np.array([[2, 1, 2, 1, 1], [3, 1, 2, 1, 1], [3, 2, 2, 1, 1],
                      [3, 2, 3, 1, 1], [4, 3, 3, 1, 1]], float)
    assert np.linalg.matrix_rank(draft) == 4
    assert all(classify_process(RN0, v).in_cognitive_domain for v in draft)
    assert domain_witness(RN0) is not None


# 2 ──────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("seed", range(12))
def test_double_description_matches_brute_force(seed):
    rng = np.random.default_rng(seed)
    m, n = rng.integers(2, 4), rng.integers(3, 7)
    S = rng.integers(-2, 3, size=(m, n)).astype(float)
    sp = ProcessSpace(S, tuple(f"x{i}" for i in range(m)), tuple(f"r{j}" for j in range(n)))
    assert same_rays(list(elementary_modes(sp)), brute_force_rays(S))


# 3 ──────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("seed", range(20))
def test_proposition_A_complementarity(seed):
    rng = np.random.default_rng(100 + seed)
    m, n = rng.integers(3, 8), rng.integers(3, 10)
    S = rng.integers(-2, 3, size=(m, n)).astype(float)
    sp = ProcessSpace(S, tuple(f"x{i}" for i in range(m)), tuple(f"r{j}" for j in range(n)))
    with _no_warning():
        rep = repertoire(sp)
    assert set(rep.overproducible) | set(rep.conserved) == set(sp.species)
    assert not set(rep.overproducible) & set(rep.conserved)
    # certificate and witness are genuine
    assert np.all(S.T @ rep.certificate <= 1e-7)
    assert np.all(S @ rep.witness >= -1e-7)
    for law in conservation_laws(sp):
        y = sp.species_vector({s: float(c) for s, c in law.coefficients.items()})
        assert np.all(S.T @ y <= 1e-7) and set(law.support) <= set(rep.conserved)


class _no_warning:
    def __enter__(self):
        import warnings
        self._cm = warnings.catch_warnings()
        self._cm.__enter__()
        warnings.simplefilter("error", RuntimeWarning)

    def __exit__(self, *a):
        return self._cm.__exit__(*a)


# 4 ──────────────────────────────────────────────────────────────────────────
def random_organization(rng, m, n):
    """Random S that is self-maintaining (some v > 0 with S v >= 0)."""
    for _ in range(200):
        S = rng.integers(-2, 3, size=(m, n)).astype(float)
        sp = ProcessSpace(S, tuple(f"x{i}" for i in range(m)), tuple(f"r{j}" for j in range(n)))
        if domain_witness(sp) is not None:
            return sp
    pytest.skip("no organization found")


@pytest.mark.parametrize("seed", range(15))
def test_proposition_B_controllability(seed):
    rng = np.random.default_rng(200 + seed)
    sp = random_organization(rng, int(rng.integers(3, 7)), int(rng.integers(4, 10)))
    m, n = sp.S.shape
    for _ in range(25):
        d = rng.normal(size=m) * (rng.random(m) < 0.6)
        res = cognitive_control(sp, d)
        # oracle: min y^T d over {y >= 0, y^T S <= 0, sum y = 1}
        o = linprog(d, A_ub=sp.S.T, b_ub=np.zeros(n), A_eq=np.ones((1, m)), b_eq=[1.0],
                    bounds=[(0, None)] * m, method="highs")
        dual_ok = (not o.success) or o.fun >= -1e-9
        assert res.controllable == dual_ok
        if res.controllable:
            assert np.all(res.response >= 1 - 1e-7)
            assert np.all(sp.S @ res.response + d >= -1e-6)
        else:
            assert res.erosion < 0 and np.all(sp.S.T @ res.certificate <= 1e-7)


# 5 ──────────────────────────────────────────────────────────────────────────
MOIETY_NET = """R1: => a;
R2: a+E => EA;
R3: EA => E+p;
R4: p => ;
"""


@pytest.fixture
def moiety(tmp_path):
    f = tmp_path / "moiety.txt"
    f.write_text(MOIETY_NET)
    rn = read_txt(str(f))
    return process_space(rn, ["a", "E", "EA", "p"])


def test_conserved_moiety(moiety):
    assert domain_witness(moiety) is not None
    rep = repertoire(moiety)
    assert set(rep.conserved) == {"E", "EA"} and set(rep.overproducible) == {"a", "p"}
    laws = conservation_laws(moiety)
    assert len(laws) == 1 and set(laws[0].support) == {"E", "EA"}
    loss = cognitive_control(moiety, {"E": -1.0})
    assert not loss.controllable and loss.erosion < 0
    assert cognitive_control(moiety, {"E": -1.0, "EA": 1.0}).controllable
    assert cognitive_control(moiety, {"p": -5.0, "a": -3.0}).controllable
    # Proposition C: X cannot dispose of its moiety by its own action
    t = transition(moiety, ["a"])
    assert not t.feasible and t.obstruction is not None
    assert transition(moiety, ["a", "E", "EA"]).feasible        # it can drop p


# 6 ──────────────────────────────────────────────────────────────────────────
def test_bounded_capacity_rn0():
    lam = tolerance(RN0, {"s1": -1.0}, kappa=2.0)
    assert 0 < lam < np.inf
    assert recovery_time(RN0, {"s1": 1.0}, kappa=2.0) == pytest.approx(1 / lam)
    assert tolerance(RN0, {"s1": -1.0}, kappa=4.0) >= lam - 1e-9
    prof = capacity_profile(RN0, kappa=2.0)
    assert all(v > 0 for v in prof.values())
    assert transition(RN0, ["l"]).feasible                       # RN0 can dissolve itself


# 8 ──────────────────────────────────────────────────────────────────────────
from pyCOT.analysis.cognitive_domain import cognitive_cone, response_polyhedron


def canon(R):
    return sorted(tuple(np.round(r / np.abs(r).max(), 9)) for r in R)


def test_cone_rn0_constructive_equals_direct():
    a, b = cognitive_cone(RN0, "constructive"), cognitive_cone(RN0, "direct")
    assert canon(a.rays) == canon(b.rays) == canon(elementary_modes(RN0))
    assert a.is_organization and int(a.stationary.sum()) == 2
    assert in_cd(a.interior_point())
    V, M = response_polyhedron(RN0, {"s1": -1.0})
    assert V.tolist() == [[1.0, 1.0, 0.0, 0.0, 0.0]]
    assert canon(M) == canon(a.rays)              # recession cone = cognitive cone


def in_cd(v):
    return classify_process(RN0, v).in_cognitive_domain


@pytest.mark.parametrize("seed", range(40))
def test_cone_constructive_equals_direct_random(seed):
    rng = np.random.default_rng(300 + seed)
    m, n = int(rng.integers(2, 7)), int(rng.integers(3, 10))
    S = rng.integers(-2, 3, size=(m, n)).astype(float)
    sp = ProcessSpace(S, tuple(f"x{i}" for i in range(m)), tuple(f"r{j}" for j in range(n)))
    a, b = cognitive_cone(sp, "constructive"), cognitive_cone(sp, "direct")
    assert canon(a.rays) == canon(b.rays)
    assert a.is_organization == (domain_witness(sp) is not None)
    if a.rays.size:
        assert np.all(S @ a.rays.T >= 0)


def test_cone_moiety_block(moiety):
    c = cognitive_cone(moiety)
    assert len(c.blocks) == 1 and set(c.blocks[0].species) == {"E", "EA"}
    assert c.blocks[0].covers and c.is_organization
    assert canon(c.rays) == canon(cognitive_cone(moiety, "direct").rays)


# 7 ──────────────────────────────────────────────────────────────────────────
def test_attribution():
    v = np.array([2, 1, 2, 1, 1.0])                               # stationary
    assert attribute(RN0, v).label == "maintained"
    assert attribute(RN0, v, {"s2": -1.0}).label == "undergone"
    w = np.array([3, 1, 3, 1, 3.0])                               # drains s1, s2
    a = attribute(RN0, w)
    assert a.label == "enacted" and set(a.enacted) == {"s1", "s2"}


# 9 ──────────────────────────────────────────────────────────────────────────
# Farm (paper case study 1): constructive == direct cone on every organization,
# and the face property: the modes of a sub-organization are modes of every
# organization that contains it.
import os
_FARM = os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "data",
                     "Examples_tests", "FarmVariants", "Farm_agro_stages.txt")


@pytest.fixture(scope="module")
def farm_cones():
    from pyCOT.analysis.organizations import compute_organizations
    from pyCOT.analysis.cognitive_domain import process_space_of
    rn = read_txt(os.path.normpath(_FARM))
    res = compute_organizations(rn, verify_organizations=True)
    out = {}
    for o in res.semiorganizations:
        if o.is_organization:
            sp = process_space_of(res, o)
            out[frozenset(o.species_names)] = (sp, cognitive_cone(sp))
    return out


def test_farm_constructive_equals_direct(farm_cones):
    assert len(farm_cones) == 8
    for sp, c in farm_cones.values():
        assert canon(c.rays) == canon(cognitive_cone(sp, "direct").rays)
    assert max(c.n_rays for _, c in farm_cones.values()) == 918


def test_farm_face_property(farm_cones):
    pairs = 0
    for Y, (spy, cy) in farm_cones.items():
        for X, (spx, cx) in farm_cones.items():
            if Y < X:
                pairs += 1
                modes_x = set(canon(cx.rays))
                for r in cy.rays:
                    full = np.zeros(spx.n_reactions)
                    for j, rx in enumerate(spy.reactions):
                        full[spx.reactions.index(rx)] = r[j]
                    assert tuple(np.round(full / np.abs(full).max(), 9)) in modes_x
    assert pairs == 15
