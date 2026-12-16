"""
analyze_agro_stages.py — Deep-dive report on data/Examples_tests/FarmVariants/Farm_agro_stages.txt,
the four-stage farm design (pure agro / +cows / +chickens / full) built with
scripts/analyze_farm_dependencies.py's sibling tooling (decomp/dependency.py,
decomp/witness.py).

HOW TO RUN
----------
  python projects/Decomposition_Theorem/scripts/analyze_agro_stages.py
"""
from __future__ import annotations

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
for _p in (os.path.join(_repo, "src"),):
    if _p not in sys.path:
        sys.path.insert(0, _p)

for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")

from pyCOT.io.functions      import read_txt
from pyCOT.analysis.organizations import compute_organizations

from pyCOT.analysis.decomposition import (
    build_full_stoich, so_domain,
    decompose_hierarchy,
    build_dependency_dag, explain_circuit_failure,
    compute_witness,
)

NETWORK = "data/Examples_tests/FarmVariants/Farm_agro_stages.txt"
MAX_SOS        = None   # stop listing semi-organizations after this many (None = all)

net_path = os.path.join(_repo, NETWORK)
NET_ID = os.path.splitext(os.path.basename(NETWORK))[0]

SEP = "=" * 78
print(SEP)
print(f"Agro-stages deep dive — {NET_ID}")
print(SEP)

rn_pycot = read_txt(net_path)
_org = compute_organizations(rn_pycot, network_id=NET_ID, verify_organizations=False,
                             max_sos=MAX_SOS)
rn_data, so_lattice = _org.rn_data, _org.lattice   # Hasse diagram of all semi-organizations

S_full = build_full_stoich(rn_pycot)
results = decompose_hierarchy(so_lattice, rn_data, S_full, verbose=False)
print(f"{len(results)} semi-organizations total\n")

nodes_sorted = sorted(results.keys(), key=lambda sp: bin(sp).count('1'))

for sp in nodes_sorted:
    r = results[sp]
    names = sorted(rn_data.bitset_to_names(sp))
    print(SEP)
    print(f"|X|={bin(sp).count('1')}  is_organization={r.is_organization}")
    print(f"  species: {names}")
    print(f"  E (catalysts):  {rn_data.bitset_to_names(r.E_mask)}")
    print(f"  F (overprod.):  {rn_data.bitset_to_names(r.F_mask)}")

    for i, c in enumerate(r.circuits):
        print(f"  D{i+1}: {rn_data.bitset_to_names(c.species_mask)}  "
              f"self_maintaining={c.is_self_maintaining}")
        if not c.is_self_maintaining:
            domain = so_domain(sp, rn_data, S_full)
            print(explain_circuit_failure(c, domain, rn_data))

    if r.circuits:
        dag = build_dependency_dag(r, rn_data)
        print("  dependency structure:")
        print(dag.summary(rn_data))

    if r.is_organization:
        domain = so_domain(sp, rn_data, S_full)
        w = compute_witness(domain, r.F_mask)
        if w is not None:
            print(w.report(rn_data))
    print()
