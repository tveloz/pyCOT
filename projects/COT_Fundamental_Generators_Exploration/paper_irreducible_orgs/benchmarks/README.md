# Benchmarks: is the algorithm fast because of the networks, and how does it compare?

Three questions, three experiments. All scripts are standalone and documented in their docstrings.

| script | question | output |
|---|---|---|
| `inflow_profile.py` | Are the genome-scale networks easy because their media are open, so that most species are absorbed into the inflow closure E0? | `inflow_profile.csv` |
| `closed_medium.py` | Does the algorithm still scale when every inflow reaction is removed (E0 = {}, the hardest structural setting)? Uses the paper's own worker `corpus_scaling.process` unchanged. | `closed_medium_results.csv`, `closed_medium.log` |
| `published_dorg_comparison.py` + `sbml_to_txt_dorg.py` | How does the algorithm do on the BioModels networks for which Peter et al. (Sci. Rep. 2023) published results of their organization enumerator (`results/biomodels.csv` of their repository)? The SBML files are converted with *their* SBML reader, so both tools see the same reactions. | `published_dorg_comparison.csv`; the 31 converted networks are in `dorg_networks/` |
| `org_dorg.py` + `dorg_numbers.py` | Which of the irreducibles of those 31 networks are organizations, and the macros and Table S4 of the paper. | `org_dorg.csv`, `../dorg_numbers.tex`, `../tab_dorg.tex` |
| `compare_centler.py` + `centler_constructive.py` | Staged timing comparison with the constructive algorithm of Centler et al. (2008), Section 3.3. Both of its procedures are timed: *direct* (all semi-organizations) and *basis* (connected semi-organizations of the network and of the network without inflow); the faster one per network is the competitor. | `compare_centler.csv`, `compare_centler_stages.csv`, `compare_centler.log` (`*_basisonly.csv`: the earlier run, basis procedure only) |
| `ecoli_genome_check.py` | The same on central_ecoli, e_coli_core, iAF1260 and iML1515. | `ecoli_genome_check.csv`, `.log` |
| `org_centler.py` | Organizations (LPs) among our irreducibles and among the connected semi-organizations of Centler et al. (Table 2). | `org_centler.csv` |
| `audit_centler/` | Is the reimplementation faithful? A literal implementation of the thesis pseudocode (net stoichiometry, global `processedSets`, basis of connected organizations) reproduces the published counts on the networks of the 2008 supplement. See `audit_centler/AUDIT.md`. | `validate_table31.json`, `direct_stage1.csv` |
| `dorg_harness.py` | Their enumerator run on our machine, on our genome-scale corpus, exactly as their database script runs it (inflows replaced by self-replication, their ERCs, one MILP with a 50,000-solution pool and a 300 s limit). | `dorg_results.csv`, `dorg_run.log` |

## External code

* dorganalysis: `git clone https://github.com/WoitkeL/dorganalysis` (commit 674cb5d, 2023-10-03). Not modified.
* It needs Gurobi. The pip licence (`pip install gurobipy`) is limited to 2,000 variables and 2,000 constraints; their MILP has two variables per reaction, so every genome-scale network exceeds it and is recorded as `gurobi_size_limit`. With a full (free academic) Gurobi licence the same command runs the complete comparison.
* Environment used: a venv with `gurobipy regex graphviz python-libsbml`.

## Commands (paths as used here)

```
python benchmarks/inflow_profile.py
python benchmarks/closed_medium.py                       # resumable
<venv>/python benchmarks/sbml_to_txt_dorg.py --dorg <dorganalysis/code> --sbml-dir <xml dir> --out-dir <txt dir> <IDs>
python benchmarks/published_dorg_comparison.py <dorganalysis/results/biomodels.csv> benchmarks/dorg_networks
python benchmarks/org_dorg.py                            # default folder: benchmarks/dorg_networks
python benchmarks/dorg_numbers.py
<venv>/python benchmarks/dorg_harness.py --dorg <dorganalysis/code> --out benchmarks/dorg_results.csv --wall 1800 <network .txt files>
```

## Caveats

* The objects differ. dorganalysis enumerates **all** organizations (as sets of reactions, after replacing every inflow `-> x` by `x -> 2x`); our algorithm computes the **basis** (irreducible semi-organizations), from which the rest is generated. The comparison is between two ways of obtaining the organizational structure, not between two implementations of the same output.
* Their published times were measured on their hardware with a full Gurobi licence; `their_sor_step_s` = their `Timer_ERC` + `Timer_LP` (the steps up to the organizations); `time_complete` also includes their distributed-organization and compartment analyses.
* All our timings are on one laptop (i7-1185G7, 32 GB); runs were made while other benchmarks were running, so they are upper bounds.
