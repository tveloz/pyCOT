# Semantic Information in Reaction Networks: Kantian Wholes, Viability, and Affordances

Code, data and simulation outputs of the article by Tomas Veloz and Olha Sobetska (submitted to *Entropy*).
Everything in the paper's figures and tables can be regenerated from this folder.

## Contents

```
data/modular/         the reaction networks (pyCOT text format)
scripts/modular/      simulations, estimators, tables and figures
outputs/modular/      simulation outputs used in the paper (JSON lines, one record per job)
paper/                LaTeX source (MDPI class in paper/Definitions/) and figures
requirements.txt      Python packages
```

The networks of the paper and their files:

| paper | file | note |
|---|---|---|
| mod_AB | `mod_v1.txt` | two modules A, B with resources R_a, R_b |
| mod_AB^{cue,rm} | `mod_cue2.txt` | cue inflows Q_a, Q_b with the removal reactions (rate `q2` > 0) |
| mod_AB^{cue} | `mod_cue2.txt` with `q2 = 0` | the removal reactions are absent |
| mod_ABC^{path} | `mod_abc.txt` | couplings A-B and B-C |
| mod_ABC^{complete} | `mod_abc_tri.txt` | couplings A-B, B-C and A-C |

Settings in the scripts and in the paper: `slow1` = slow coupling, `c1`...`c6` = I...VI (Table 3); `rvar|r` =
module B r times faster; `chain_k`, `tri_k` = mod_ABC^{path}, mod_ABC^{complete} with coupling decay kappa = k.
The rate constants of every setting are listed in Appendix A of the paper.

## Requirements

Python 3 with numpy, scipy and matplotlib (tested with Python 3.14.2, numpy 2.3.5, scipy 1.16.3, matplotlib 3.10.7; the code uses no syntax newer than Python 3.10) (`pip install -r requirements.txt`). The scripts do not need
the pyCOT package itself. `run_all.sh` needs a bash shell (on Windows, Git Bash).

## 1. Regenerate the tables and figures from the included outputs (about one minute)

```bash
cd scripts/modular
python lattices.py                 # lattices of organizations of the five networks (Section 5.1)
python make_tables.py --check      # Tables 2 and 3 and the statistics of Section 5.6; compares every cell with the paper
python make_modular_figures.py     # Figures 1-5, written to paper/figures/
```

## 2. Rerun all simulations (about 2.5 hours on 8 cores)

```bash
mv outputs/modular outputs/modular_included    # keep the included outputs for comparison
bash scripts/modular/run_all.sh
```

`run_all.sh` runs the steps below in order, writes a log per step to `outputs/modular/logs/`, and ends with
`make_tables.py --check`, which reports whether the recomputed tables agree with the paper. Every job appends its
result to the output file as soon as it finishes and is skipped if its key is already there, so an interrupted run
continues where it stopped. The random numbers of every job are seeded from its parameters, so the results do not
depend on the order or the number of workers: a run from empty outputs reproduced every value of the included
outputs, every cell of Tables 2-3 and every pixel of Figures 1-5.

| step | script | output (`outputs/modular/`) | used in |
|---|---|---|---|
| lattices | `lattices.py` | printed | Section 5.1 |
| 1 | `step1_affordance.py` | `step1.jsonl` | Table 3 (mod_AB, slow coupling, I-VI) |
| 2 | `step2_timescales.py` | `step2_calib.jsonl`, `step2_scan.jsonl`, `step2_kw.jsonl` | Table 3 (r = 0.25 ... 4) |
| 3a | `step3a_cue.py` | `step3a_scan.jsonl`, `step3a_kw.jsonl` | Table 3, Figure 4 (cue networks) |
| 3a controls | `step3a_controls.py` | `step3a_noise.jsonl`, `step3a_lam.jsonl` | Figure 4 |
| 3b | `step3b_modules.py` | `step3b_calib.jsonl`, `step3b_scan.jsonl`, `step3b_kw.jsonl` | Table 3 (mod_ABC) |
| occupancy | `occupancy.py` | `occupancy.jsonl` | Figure 2 |
| identity | `identity_timescale.py` | `identity_timescale.jsonl` | Table 2 |
| 7 | `step7_affordances.py` | `step7_affordances.jsonl` | Table 3, Figure 5 |
| 7b | `step7b_bits.py` | `step7b_bits.jsonl` | Delta V_h and S in Tables 2-3, Figure 5 |
| phase check | `check_phase_info.py` | `phase_info.jsonl` | Section 5.2 (uniformity and separation of the phase) |
| tables | `make_tables.py --check` | printed | Tables 2-3, Section 5.6 |
| figures | `make_modular_figures.py` | `paper/figures/*.png`, `fig_cache.json` | Figures 1-5 |

Steps 2, 3a and 3b first calibrate the decay at which a module alone dies and scan the coupling constants, then
select the settings reported in the paper from the scan (functions `select()`), so they must run in this order.

Shared modules: `modsim.py` (network parser and mass-action integrator, RK4 with dt = 0.02), `affordance.py`
(inflow regimes, establishment, scrambling and targeted scrambling), `explore.py` (two-module experiments),
`jobs.py` (resumable parallel job runner), `figstyle.py` (plot style).

## Compiling the paper

```bash
cd paper
pdflatex main_entropy.tex && pdflatex main_entropy.tex
```
