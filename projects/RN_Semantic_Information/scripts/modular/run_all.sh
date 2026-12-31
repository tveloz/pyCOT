#!/bin/bash
# Reproduces every simulation output used in the paper, then its tables and figures.
# Run from anywhere:  bash scripts/modular/run_all.sh
# Each step appends its results to outputs/modular/*.jsonl and skips jobs already present there,
# so an interrupted run continues where it stopped. To recompute from scratch, empty outputs/modular/ first.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${PYTHON:-python}
L=../../outputs/modular/logs; mkdir -p "$L"
run() { local n=$1; shift; echo "$(date +%T) START $n"; "$PY" "$@" > "$L/$n.log" 2>&1; echo "$(date +%T) END $n"; }
run lattices       lattices.py              # lattices of organizations of the five networks (Section 5.1)
run step1          step1_affordance.py      # mod_AB, settings slow coupling and I-VI
run step2          step2_timescales.py      # mod_AB with module B r times faster (calibration, scan, selection)
run step3a         step3a_cue.py            # cue networks mod_AB^{cue,rm}, mod_AB^cue (scan, selection)
run step3a_ctrl    step3a_controls.py       # cue: noise on the cue inflows, lead of the cue (Figure 4)
run step3b         step3b_modules.py        # mod_ABC^path, mod_ABC^complete (calibration, scan, selection)
run occupancy      occupancy.py             # occupation ratio (Figure 2)
run identity       identity_timescale.py    # identity timescale (Table 2)
run step7          step7_affordances.py     # viability-critical affordances (Table 3, Figure 5)
run step7b         step7b_bits.py           # Delta V_h and S in bits (Tables 2-3, Figure 5)
run phase_info     check_phase_info.py      # uniformity and separation of the phase (Section 5.2)
run tables         make_tables.py --check   # Tables 2-3, compared cell by cell with the paper
run figures        make_modular_figures.py  # Figures 1-5 -> paper/figures/
cat "$L/lattices.log" "$L/tables.log"
echo "$(date +%T) DONE"
