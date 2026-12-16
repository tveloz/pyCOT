"""blocked_biomass.py -- which biomass reactants cannot be net produced
(no v >= 0 with S v >= 0 and (S v)_s >= 1) on a medium: the auxotrophies.

    python blocked_biomass.py <model> <medium> [...]
"""
import json, os, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ecoli_lib import load_model, reaction_descriptions, build_full_stoich
from pyCOT.analysis.organizations.io_pyCOT import build_rndata
from analyze_model import biomass_reaction

def blocked(model, medium):
    rn, used, missing = load_model(model, None if medium == "default" else medium)
    rd = build_rndata(rn, network_id=model)
    bi, _ = biomass_reaction(rd, reaction_descriptions(model))
    S = build_full_stoich(rn)
    Sc = csr_matrix(S)
    n = S.shape[1]
    out = []
    for s in rd.bitset_to_names(rd.supp_raw[bi]):
        i = rd.species_index_of(s) if hasattr(rd, "species_index_of") else dict(rd.species_index)[s]
        b = np.zeros(S.shape[0]); b[i] = -1.0
        res = linprog(np.zeros(n), A_ub=-Sc, b_ub=b, bounds=[(0, 1e4)] * n, method="highs")
        if res.status != 0:
            out.append(s)
    return out, missing

if __name__ == "__main__":
    model = sys.argv[1]
    res = {}
    for med in sys.argv[2:]:
        b, missing = blocked(model, med)
        res[med] = {"blocked": b, "medium_missing": missing}
        print(model, med, "blocked:", b, "| medium species not exchanged:", missing, flush=True)
    path = os.path.join(HERE, "outputs", "blocked", f"{model}.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    old = json.load(open(path)) if os.path.exists(path) else {}
    old.update(res); json.dump(old, open(path, "w"), indent=1)
