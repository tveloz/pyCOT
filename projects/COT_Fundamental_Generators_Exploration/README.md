# Computing Irreducible Organizations in Reaction Networks

This folder contains only the code and data of the paper
`paper_irreducible_orgs/main.tex` (build in `paper_irreducible_orgs/`:
`pdflatex main.tex`, `bibtex main`, two more `pdflatex` passes → `main.pdf`).
Everything else that used to live here (cot_gen, scripts, conjectures, oracles,
tests, outputs, the earlier gen_v2 engine and its tools, and the scripts of
earlier versions of the paper) was removed from this folder; the last commit
that contains it is `4c93c58`.

## Try it yourself

From `paper_irreducible_orgs/` (needs the pyCOT requirements; `pyvis` for the HTML views):

```
python analyze_example.py                      # worked example of Section 2.7, full trace
python analyze_example.py NET.txt --quick      # any size: ERCs -> Algorithm 1 -> irreducibles
```

Networks with at most 60 reactions get the full step-by-step trace by default
(ERCs, Min(E), irreducibles, typed joins, whole lattice with LP organization
status); larger ones get `--quick`, which never builds the lattice. Options:

| option | effect |
|---|---|
| `--orgs` | linear program on every irreducible: which are organizations |
| `--html-irr FILE` | interactive Hasse diagram of the irreducibles (squares elementary; green/orange organization or not, with `--orgs`; hover shows novel ERCs and species) |
| `--html-erc FILE` | interactive ERC hierarchy; novel ERCs of the irreducibles in green, dead ERCs dark |
| `--synergies` | add fundamental synergies/complementarities to `--html-erc` (slow on large networks) |
| `--list N` | irreducibles printed in the table (0 = all) |
| `--budget S` | time limit for Algorithm 1 |

Networks of the corpus are in `data/biochemical_databases/` (e.g.
`BiGG/bigg_e_coli_core.txt`, 141 reactions, 28 irreducibles, well under a
second; `BiGG/bigg_iML1515.txt`, 3,375 reactions, 556 irreducibles, under a
minute, almost all of it spent computing the ERCs).

## Where the paper's objects are computed

| paper | code |
|---|---|
| ERCs, hierarchy, minimal producers, closure inputs | pyCOT library: `src/pyCOT/analysis/organizations/` (`erc.py`, `hierarchy.py`, `complementarity.py`, `fundamental_graph.py`) |
| maximal join X^max, live ERCs (Proposition "Computing X^max") | `src/pyCOT/analysis/organizations/max_semiorg.py` |
| Algorithm 1 (Min(E) for every live ERC) | `gen_v2/engine.py`: `minimal_sos_shared` |
| incremental closure (Proposition "Incremental completion") | `gen_v2/engine.py`: `IncrementalCloser` |
| irreducibles from F (Corollary, Lemma "Lower joins from F") | `gen_v2/engine.py`: `irreducible_sos` |
| types of joins, semi-organizations from F (Section 2.6) | `gen_v2/engine.py`: `JoinTyper`, `join_lattice` |
| self-maintenance (linear program) | `src/pyCOT/analysis/organizations/self_maintenance.py` |
| brute-force reference (Section 3.2) | `paper_irreducible_orgs/bruteforce.py` |
| network corpus | `gen_v2/networks.py`: `discover_networks` (files in `data/biochemical_databases/`) |

`gen_v2/engine.py` also contains reference searches used only as cross-checks
(`minimal_sos_per_erc_reference`, `minimal_sos_lifted`,
`explore_requirement_directed`); its docstring says which check uses which.

## Scripts (all in `paper_irreducible_orgs/`) and what they produce

| script | produces |
|---|---|
| `analyze_example.py` | Section 2.7 (network `example_network.txt`); any other network (see above) |
| `bruteforce.py`, `corpus_bruteforce.py` → `bruteforce_results.csv`; `bruteforce_analysis.py` | Section 3.2: `bruteforce_numbers.tex`, `tab_bruteforce.tex` |
| `corpus_scaling.py` → `scaling_results.csv`; `scaling_analysis.py`, `single_algorithm_outputs.py` | Section 3.3: `scaling_numbers.tex`, `single_numbers.tex`, `tab_scaling_single.tex`, `figures/scaling_*.png` |
| `preprocessing_numbers.py` | `preprocessing_numbers.tex` (times of ERCs and synergies) |
| `largest_network_profile.py` | `largest_numbers.tex` (Recon3D paragraph) |
| `bpm_generate.py` (database), `corpus_scaling.py bpm` → `scaling_bpm.csv`, `bpm_walltimeout_rerun.py` → `scaling_bpm_walltimeout*.csv`; `bpm_analysis.py` | Section 3.5: `bpm_numbers.tex`, `figures/bpm_vs_metabolic.png` |
| `benchmarks/centler_constructive.py`, `centler_validate.py`, `compare_centler.py`, `ecoli_genome_check.py`; `centler_analysis.py` | Section 3.4 (comparison with the constructive algorithm of Centler et al. 2008): `centler_numbers.tex`, `tab_centler.tex` |
| `benchmarks/` (other scripts) | comparisons with other tools, pruning variants and the closed-medium stress test (see `benchmarks/README.md`) |

`scaling_analysis.py` and `bpm_analysis.py` also write a few tables and figures
that the current paper no longer uses (hierarchical-exploration comparison);
they are regenerated on every run and can be ignored.
