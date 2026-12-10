"""
gen_v2 -- code of the paper "Computing Irreducible Organizations in Reaction
Networks" (../paper_irreducible_orgs/main.tex).

  engine.py    Algorithm 1 (minimal_sos_shared), the irreducibles
               (irreducible_sos), types of joins (JoinTyper, join_lattice),
               and the reference searches used as cross-checks.
  networks.py  discover_networks: the network corpus under
               data/biochemical_databases/.

The earlier exploration engine of this package (explore(), checkpoints,
old-vs-new comparisons, run/visualization scripts) is in
projects/COT_Fundamental_Generators_Legacy/gen_v2/.
"""
