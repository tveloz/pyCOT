"""fba_check.py -- stoichiometric growth feasibility, independent of COT:
does some v >= 0 with S v >= 0 (no species net consumed; inflows free) and
v_biomass = 1 exist?  Compared with 'grows' (biomass reaction inside the
largest maximal organization) of the sweep records.

    python fba_check.py [--media ...] [--models ...]
"""
import argparse, json, os, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ecoli_lib import load_model, reaction_descriptions, build_full_stoich
from pyCOT.analysis.organizations.io_pyCOT import build_rndata
from analyze_model import biomass_reaction
from run_sweep import ALL, MEDIA

def feasible(rn, model):
    rd = build_rndata(rn, network_id=model)
    bi, _ = biomass_reaction(rd, reaction_descriptions(model))
    S = csr_matrix(build_full_stoich(rn))
    n = S.shape[1]
    bounds = [(0, None)] * n
    bounds[bi] = (1, 1)
    res = linprog(np.zeros(n), A_ub=-S, b_ub=np.zeros(S.shape[0]), bounds=bounds, method="highs")
    return res.status == 0

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--media", nargs="+", default=MEDIA)
    ap.add_argument("--models", nargs="+", default=ALL)
    a = ap.parse_args()
    out = os.path.join(HERE, "outputs", "fba_check.jsonl")
    done = set()
    if os.path.exists(out):
        done = {(r["model"], r["medium"]) for r in map(json.loads, open(out))}
    with open(out, "a") as fh:
        for med in a.media:
            for m in a.models:
                if (m, med) in done:
                    continue
                rn, _, _ = load_model(m, med)
                ok = feasible(rn, m)
                fh.write(json.dumps({"model": m, "medium": med, "lp_growth": ok}) + "\n"); fh.flush()
                print(m, med, ok, flush=True)
