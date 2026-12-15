# Computing irreducible organizations in reaction networks

Code and data of the article *Computing irreducible organizations in reaction
networks* (T. Veloz). The algorithm computes the irreducible
semi-organizations of a reaction network, the least family from which every
semi-organization is obtained by joins, and decides by linear programming which
of them are organizations (Chemical Organization Theory).

* Article: `paper_irreducible_orgs/main_bioinf.tex` (main text) and
  `paper_irreducible_orgs/supp_bioinf.tex` (Supplementary Material);
  `paper_irreducible_orgs/old_versions/main.tex` is an earlier, longer version
  (archived; not part of the submission).
* Section numbers below refer to `main_bioinf.tex` (1--4) and
  `supp_bioinf.tex` (S1--S6).

## 1. Installation

Requirements: Python >= 3.11 and the packages of the pyCOT library (numpy,
scipy, pandas, matplotlib, networkx, bitarray, rustworkx; pyvis for the optional
HTML views). The algorithm itself is pure Python; no compiler or commercial
solver is needed (linear programs are solved with SciPy).

```
git clone https://github.com/tveloz/pyCOT.git
cd pyCOT
python -m venv .venv
.venv\Scripts\activate            # Windows;  source .venv/bin/activate on Linux/macOS
pip install -e .
pip install -r projects/COT_Fundamental_Generators_Exploration/requirements.txt
```

`pip install -e .` installs pyCOT and its dependencies from `pyproject.toml`;
`requirements.txt` pins the exact versions with which the paper was computed
(Python 3.14.2, numpy 2.3.5, scipy 1.16.3, pandas 2.3.3, matplotlib 3.10.7,
networkx 3.6, bitarray 3.8.0, rustworkx 0.17.1). These steps were tested in a
fresh virtual environment (Windows 11, Python 3.14.2), followed by the two runs
of Section 2.

## 2. Quick start on the test datasets

All commands are run from `projects/COT_Fundamental_Generators_Exploration/paper_irreducible_orgs/`.

### Input

A reaction network in pyCOT's text format, one reaction per line:

```
R1: => f;                      inflow reaction (no reactants)
R2: a + f => 2 a;              reactants => products, optional coefficients
R4: m + a => a;
R3: a => ;                     outflow reaction (no products)
```

A line is `name: reactants => products;`; species names are free text without
`+`, `;` or `=>`. SBML files are converted with
`data_tools/biomodels_sbml_to_txt.py` (Section 4).

### Test dataset 1: the worked example (15 reactions; Supplementary Section S3)

```
python analyze_example.py                  # reads example_network.txt
```

Output (under a second): the 11 ERCs with their required and produced species;
the maximal semi-organization (16 species besides the inflow closure `{f}`;
the ERC `{a,m}` is dead); the minimal semi-organizations `Min(E)` of every
live ERC; the 8 irreducible semi-organizations (6 elementary) with their lower
join (`J`) and novelty; the reducible minimal semi-organization
`{a,e,p,q,s,t,w}`; the types of the joins; and the whole lattice of
semi-organizations with the organization status of each (`ORG=True/False`).
The lattice lists 16 sets: the 15 semi-organizations of Supplementary Figure S2
and the inflow closure `{f}`, which the implementation keeps as the bottom
element. Only `{h,u,v}` is not an organization. The last lines summarize:

```
ERCs: 11 (live in the maximal SO: 10; E_inflow is present), maximal SO: 17 species
minimal SOs: 9 | irreducible: 8 (elementary 6)
```

### Test dataset 2: *E. coli* core metabolism (BiGG e_coli_core, 141 reactions; Table 2)

```
python analyze_example.py ../../../data/biochemical_databases/BiGG/bigg_e_coli_core.txt --quick --orgs
```

Output (about one second): a summary and one row per irreducible
semi-organization: its index `k`, its number of species, whether it is
elementary, whether it is an organization (`--orgs`), and its novel ERCs and
species. Expected summary:

```
ERCs: 49 (live in the maximal SO: 43; E_inflow is present), maximal SO: 68 species
minimal SOs: 46 | irreducible: 28 (elementary 14) | organizations among them: 5
```

### Your own network

```
python analyze_example.py NET.txt --quick --orgs [--html-irr irr.html] [--html-erc erc.html]
```

Networks with at most 60 reactions get the full trace by default; larger ones
should use `--quick`, which never builds the lattice. Options:

| option | effect |
|---|---|
| `--orgs` | linear program on every irreducible: which are organizations |
| `--html-irr FILE` | interactive Hasse diagram of the irreducibles (squares elementary; green/orange organization or not, with `--orgs`; hover shows novel ERCs and species) |
| `--html-erc FILE` | interactive ERC hierarchy; novel ERCs of the irreducibles in green, dead ERCs dark |
| `--synergies` | add fundamental synergies/complementarities to `--html-erc` (slow on large networks) |
| `--list N` | irreducibles printed in the table (0 = all) |
| `--budget S` | time limit for Algorithm 1 |

From Python, `paper_irreducible_orgs/benchmarks/org_lp.py` wraps the whole
computation: `load(path, name)` reads a network, `pipeline(rn)` computes the
ERCs, the live ERCs, Algorithm 1 and the irreducibles (`.irr`, `.elem`, `.F`,
times), and `LP(rn_obj, rn).many(masks)` decides self-maintenance.

## 3. Where the paper's objects are computed

| paper | code |
|---|---|
| ERCs, hierarchy, minimal producers | pyCOT library: `src/pyCOT/analysis/organizations/` (`erc.py`, `hierarchy.py`, `complementarity.py`) |
| maximal join X^max, live ERCs (Proposition 2) | `src/pyCOT/analysis/organizations/max_semiorg.py` |
| Algorithm 1 (Min(E) for every live ERC) | `gen_v2/engine.py`: `minimal_sos_shared` |
| irreducibles from F (Corollary 1, Lemma 4) | `gen_v2/engine.py`: `irreducible_sos` |
| self-maintenance (linear program) | `src/pyCOT/analysis/organizations/self_maintenance.py` |
| brute-force reference (Section 3.2) | `paper_irreducible_orgs/bruteforce.py` |
| constructive algorithm of Centler et al. 2008, direct and basis procedures (Section 3.3) | `paper_irreducible_orgs/benchmarks/centler_constructive.py`; literal implementation and its validation against the published counts in `paper_irreducible_orgs/benchmarks/audit_centler/` (see `AUDIT.md` there) |
| network corpus | `gen_v2/networks.py`: `discover_networks` (files in `data/biochemical_databases/`) |

`gen_v2/engine.py` also contains reference searches used only as cross-checks;
its docstring says which check uses which. The implementation also runs the
inflow closure as a seed; this adds one state, and the member E_inflow to the
reported F, on every network.

## 4. Data

Every network analysed in the paper is in this repository, in pyCOT's text
format, together with the SBML files from which the BioModels networks were
converted; a tagged release of the repository fixes the version of all of them.

| corpus (paper) | networks | folder (in `data/biochemical_databases/` unless stated) | source | conversion |
|---|---|---|---|---|
| (i) correctness, Section 3.2, Table 1 | the 657 curated BioModels networks with 5 to 80 reactions | `BioMD_*/` (copies of `biomodels_all_txt/`, grouped by subject) | BioModels, curated branch (https://www.ebi.ac.uk/biomodels/); SBML files `BIOMD*.xml` in `biomodels_all/` (downloaded in 2023) | `data_tools/biomodels_sbml_to_txt.py` |
| (ii) comparison with Centler et al. 2008, Section 3.3, Table 2 | 16 networks with 81 to 250 reactions (stage 1); the networks of corpus (iii) with 251 to 1,000 reactions (stages 2 and 3, where the comparison is decided); iAF1260, iML1515 | as in (i); `BiGG/`; `biomodels_interesting/central_ecoli.*` | BioModels as in (i); BiGG Models (http://bigg.ucsd.edu, API v2, downloaded in August 2026); `central_ecoli.xml` is byte-identical to `benchmark-networks/networks/central_ecoli.xml` of the Supplementary Material of Centler et al. 2008 ("Central E. coli": the central sugar metabolism of E. coli with gene regulation, Puchałka & Kierzek 2004, Biophys. J. 86:1357, without sugar inflow) | as in (i); `projects/Generative_Structure_Orgs/scripts/bigg_to_pycot.py` |
| (iii) genome scale, Section 3.5, Table 3, Figures 1--2 | networks with at least 300 reactions: the BiGG reconstructions, BIOMD0000000183, and BMID000000141754 (the full network, `BMID000000141754_url.txt`, and a truncated copy with its first 1,089 reactions, `BMID000000141754_url_half.txt`) | `BiGG/`, `biomodels_interesting/` | BiGG Models as in (ii); BioModels (BMID000000141754: non-curated branch, `BMID000000141754_url.xml`) | `bigg_to_pycot.py`; BIOMD0000000183 as in (i); BMID000000141754 with an earlier pyCOT SBML reader (commented code in `pyCOT/file_manipulation.py`, commit 3a264df), which writes a reversible reaction as a forward and a backward (`_b`) reaction |
| comparison with Peter et al. 2023, Section 3.4, Table S4 | the 31 BioModels networks with at least 150 reactions of their published results | `projects/COT_Fundamental_Generators_Exploration/paper_irreducible_orgs/benchmarks/dorg_networks/` | BioModels SBML; their results table `results/biomodels.csv` of https://github.com/WoitkeL/dorganalysis (commit 674cb5d, 2023-10-03) | `benchmarks/sbml_to_txt_dorg.py`, which uses *their* SBML reader so that both tools see the same reactions |

Conversion rules.

* BioModels (`data_tools/biomodels_sbml_to_txt.py`): species are written
  `id (name)`; reactions in SBML order; reversible reactions are kept as one
  forward reaction; modifiers (catalysts, regulators) are added to both sides,
  so that a reaction needs its modifiers and does not consume them;
  coefficients are written as integers (fractional ones are truncated, which
  affects only the linear programs of the few networks that have them).
  `python data_tools/biomodels_sbml_to_txt.py --check` reconverts the 888 SBML
  files of `biomodels_all/` that have a text version and confirms that the
  result is identical, byte for byte, to the files in the repository.
* BiGG (`bigg_to_pycot.py`): BiGG JSON models; a reaction with lower bound < 0
  < upper bound becomes a forward and a reverse reaction; exchange reactions
  become inflow or outflow reactions; coefficients are written explicitly.
* Peter et al. comparison (`sbml_to_txt_dorg.py`): their reader
  (`reactionnetwork.SBML_to_RN` of dorganalysis): reactants and products,
  modifiers ignored, a reverse reaction for every reversible one.

No dataset has ground-truth annotations: correctness is established by
comparison with an exhaustive brute-force enumeration (Section 3.2) on every
network of corpus (i).

## 5. Reproducing the paper

The scripts are in `paper_irreducible_orgs/`; each writes the numbers it
produces as LaTeX macros or tables, which the article reads. Run them from that
folder. Times depend on the machine (the paper's: Intel Core i7-1185G7, 32 GB,
one core); counts do not.

| script | produces |
|---|---|
| `analyze_example.py` | Supplementary Section S3 (network `example_network.txt`) |
| `bruteforce.py`, `corpus_bruteforce.py` → `bruteforce_results.csv`; `benchmarks/correct_unbounded.py` (networks rerun without time limit); `bruteforce_analysis.py` | Section 3.2: `bruteforce_numbers.tex` |
| `benchmarks/org_lp.py` (helpers), `org_corpus.py` → `org_corpus.csv`, `org_725.py` → `org_725.csv` | organizations and LP times of Section 3.2 |
| `benchmarks/centler_constructive.py`, `centler_validate.py`, `compare_centler.py`, `ecoli_genome_check.py`, `org_centler.py`, `check_init_irr.py`; `centler_analysis.py` | Section 3.3, Table 2: `centler_numbers.tex` |
| `benchmarks/audit_centler/centler_faithful.py`, `validate_table31.py` | Supplementary Section S4, Table S3: the literal implementation reproduces the published counts |
| `benchmarks/sbml_to_txt_dorg.py`, `published_dorg_comparison.py` → `published_dorg_comparison.csv`, `org_dorg.py` → `org_dorg.csv`, `dorg_numbers.py` | Section 3.4, Supplementary Section S6, Table S4: `dorg_numbers.tex`, `tab_dorg.tex` |
| `corpus_scaling.py` → `scaling_results.csv`; `scaling_analysis.py`, `single_algorithm_outputs.py`, `preprocessing_numbers.py`, `largest_network_profile.py` | Section 3.5, Figure 1: `scaling_numbers.tex`, `single_numbers.tex`, `preprocessing_numbers.tex`, `largest_numbers.tex`, `figures/scaling_*.png` |
| `benchmarks/org_scaling.py` → `org_scaling.csv`, `benchmarks/minprod_classes.py` → `minprod_classes.csv` | organizations of Section 3.5; Figure 2 |
| `benchmarks/two_bases_ops.py`, `two_bases_detail.py`, `fig_two_bases.py` | Supplementary Section S5, Figure S3 |
| `revision_numbers.py` | `revision_numbers.tex`, `tab_correct.tex` (Table 1), `tab_centler_stages.tex` (Table 2), `tab_scaling.tex` (Table 3), `figures/topology_B3.png` (Figure 2) |

The corpus scripts are resumable and run one process per network; the
brute-force reference needs up to 94 minutes on the largest network of corpus
(i). The scripts of `benchmarks/` not listed above are documented in
`benchmarks/README.md`. Some analysis scripts also write tables and figures of
earlier versions of the paper (`tab_bruteforce.tex`, `tab_centler.tex`,
`tab_scaling_single.tex`, `tab_orgs_scaling.tex`); they are regenerated on every
run and are not used.

Build the article (in `paper_irreducible_orgs/`):

```
pdflatex supp_bioinf && pdflatex main_bioinf && bibtex main_bioinf && bibtex supp_bioinf
pdflatex main_bioinf && pdflatex main_bioinf && pdflatex supp_bioinf && pdflatex supp_bioinf
```

`main_bioinf.tex` uses the OUP class `oup-authoring-template` (CTAN).
