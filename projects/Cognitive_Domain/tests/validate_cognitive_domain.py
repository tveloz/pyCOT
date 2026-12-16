"""
validate_cognitive_domain.py — oracle checks of pyCOT.analysis.cognitive_domain
on real networks, and a per-organization summary (cognitive domain, precarious
core, destinations of the organization's own action).

Checks, for every semi-organization X of each network:
  [W] domain_witness(X) exists  <=>  compute_organizations says X is an organization
For every organization X:
  [F] repertoire(X).overproducible == F of the Decomposition engine
  [A] every conservation law has y^T S = 0 (organization form of Prop. A), and
      the laws cover exactly X \\ F
  [B] Prop. B on random challenges: cognitive_control verdict == dual oracle
  [C] every feasible destination Y contains all catalysts and meets every law
      support (Prop. C); every infeasible one has a verified Farkas obstruction

Run:  python projects/Cognitive_Domain/tests/validate_cognitive_domain.py [networks...]
"""
from __future__ import annotations
import os, sys, time
import warnings
_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
sys.path.insert(0, os.path.join(_repo, "src"))
sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
warnings.filterwarnings("ignore", category=DeprecationWarning)

import numpy as np
from scipy.optimize import linprog

from pyCOT.io.functions import read_txt
from pyCOT.analysis.organizations import compute_organizations
from pyCOT.analysis.decomposition import build_full_stoich, decompose_hierarchy
from pyCOT.analysis.cognitive_domain import (process_space, domain_witness, repertoire,
                                             conservation_laws, cognitive_control,
                                             destinations)

N_RANDOM_D = 40
TOL = 1e-7


def find(name):
    if os.path.isfile(name):
        return name
    for dp, _, fs in os.walk(os.path.join(_repo, "data")):
        for f in fs:
            if f in (name + ".txt", "bigg_" + name + ".txt"):
                return os.path.join(dp, f)
    raise FileNotFoundError(name)


def run(net):
    t0 = time.time()
    rn = read_txt(find(net))
    res = compute_organizations(rn, verify_organizations=True)
    names = [s.name for s in rn.species()]
    S_full = build_full_stoich(rn)
    dec = decompose_hierarchy(res.lattice, res.rn_data, S_full)
    rng = np.random.default_rng(0)
    fails = {"W": 0, "F": 0, "A": 0, "B": 0, "C": 0}
    n_b = n_dest = 0
    rows = []
    for so in res.semiorganizations:
        sp = process_space(rn, so.species_names)
        has_w = domain_witness(sp) is not None
        if has_w != bool(so.is_organization):
            fails["W"] += 1
            print(f"  [W] mismatch on SO of size {so.size}: witness={has_w} org={so.is_organization}")
        if not so.is_organization:
            continue
        # [F]
        rep = repertoire(sp)
        r = dec[so.species_mask]
        F_dec = {names[i] for i in range(len(names)) if (r.F_mask >> i) & 1}
        if set(rep.overproducible) != F_dec:
            fails["F"] += 1
            print(f"  [F] mismatch: only cd {set(rep.overproducible) - F_dec}, "
                  f"only decomposition {F_dec - set(rep.overproducible)}")
        # [A]
        laws = conservation_laws(sp)
        covered = set()
        for law in laws:
            y = sp.species_vector({s: float(c) for s, c in law.coefficients.items()})
            if np.abs(sp.S.T @ y).max(initial=0) > TOL * max(1, y.max()):
                fails["A"] += 1
            covered |= set(law.support)
        if covered != set(rep.conserved):
            fails["A"] += 1
        # [B]
        m, n = sp.S.shape
        for _ in range(N_RANDOM_D):
            mask = rng.random(m) < 0.3
            d = rng.normal(size=m) * mask
            res_b = cognitive_control(sp, d)
            o = linprog(d, A_eq=np.vstack([sp.S.T, np.ones((1, m))]),
                        b_eq=np.concatenate([np.zeros(n), [1.0]]),
                        bounds=[(0, None)] * m, method="highs")
            oracle = (not o.success) or o.fun >= -1e-9
            n_b += 1
            fails["B"] += res_b.controllable != oracle
        # [C]
        catalysts = {s for i, s in enumerate(sp.species) if not np.any(sp.S[i])}
        dests = destinations(res, so)
        n_dest += len(dests)
        feas = []
        for dst in dests:
            Y = set(dst.target)
            if dst.result.feasible:
                feas.append(dst)
                ok = catalysts <= Y and all(set(l.support) & Y for l in laws)
            else:
                g = sp.species_vector(dst.result.obstruction or {})
                ok = (dst.result.obstruction is not None
                      and np.all(sp.S.T @ g <= 1e-6)
                      and any(g[i] < 0 for i in sp.idx(set(sp.species) - Y)))
            fails["C"] += not ok
        dissolve = [d for d in dests if d.kind == "dissolution"]
        rows.append((len(sp.species), len(sp.reactions), len(rep.overproducible),
                     len(rep.conserved), len(laws), len(catalysts),
                     f"{len(feas)}/{len(dests)}",
                     "yes" if dissolve and dissolve[0].result.feasible else "no"))
    print(f"\n{net}: {len(res.semiorganizations)} SOs, {len(res.organizations)} organizations "
          f"({time.time() - t0:.1f}s)")
    print(f"  [W] witness vs is_organization mismatches : {fails['W']}")
    print(f"  [F] repertoire vs decomposition F         : {fails['F']}")
    print(f"  [A] conservation-law failures             : {fails['A']}")
    print(f"  [B] Prop. B mismatches                    : {fails['B']} / {n_b}")
    print(f"  [C] Prop. C / obstruction failures        : {fails['C']} / {n_dest}")
    print("  |X|  |R_X|  |F|  |X\\F|  laws  catalysts  destinations  self-dissolution")
    for row in sorted(rows):
        print("  {:>3}  {:>5}  {:>3}  {:>5}  {:>4}  {:>9}  {:>12}  {:>16}".format(*row))
    return sum(fails.values())


if __name__ == "__main__":
    nets = sys.argv[1:] or ["e_coli_core", "BIOMD0000000183"]
    total = sum(run(n) for n in nets)
    print("\nALL CHECKS PASSED" if total == 0 else f"\n{total} FAILURES")
