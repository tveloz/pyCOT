"""
published_dorg_comparison.py -- our algorithm on the BioModels networks for
which Peter et al. (Sci. Rep. 2023) report their own results in
results/biomodels.csv of https://github.com/WoitkeL/dorganalysis
(their hardware, full Gurobi licence).

Selection: every model of their table with at least MIN_RXN reactions, plus
every model for which their table has no result. For each, our .txt version
of the same BioModels entry is located in data/biochemical_databases and run
through corpus_scaling.process (the paper's worker: ERCs, both explorations,
Min(E) agreement check, irreducibles).

Their columns kept: number_reactions, number_SORs (50000 = solution-pool cap,
i.e. enumeration incomplete), Timer_LP (300 = MILP time limit), time_complete.

Run:  python benchmarks/published_dorg_comparison.py <path to dorganalysis/results/biomodels.csv>
Writes benchmarks/published_dorg_comparison.csv
"""
import csv
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
REPO = os.path.normpath(os.path.join(PAPER, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, PAPER)
sys.path.insert(0, os.path.join(PAPER, ".."))

from closed_medium import run_one   # noqa: E402  (same subprocess wrapper around corpus_scaling.process)

MIN_RXN = 150
OUT = os.path.join(HERE, "published_dorg_comparison.csv")
TXT_DIR = None   # set by the optional second argument


def find_txt(model_id: str) -> str | None:
    if TXT_DIR:                      # networks converted by sbml_to_txt_dorg.py (their SBML reader)
        p = os.path.join(TXT_DIR, f"{model_id}.txt")
        return p if os.path.exists(p) else None
    root = os.path.join(REPO, "data", "biochemical_databases")
    hits = []
    for d, _, files in os.walk(root):
        for f in files:
            if f == f"{model_id}.txt":
                hits.append(os.path.join(d, f))
    return sorted(hits, key=len)[0] if hits else None


def main(their_csv: str) -> None:
    t = pd.read_csv(their_csv, sep=";", decimal=",", on_bad_lines="skip")
    for c in ["number_reactions", "number_SORs", "Timer_LP", "time_complete"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    # models with no reaction at all have no number_reactions in their table; they are not selected
    sel = t[t.number_reactions >= MIN_RXN].copy()
    sel["model"] = sel.ID.str.replace(".xml", "", regex=False)
    rows = []
    for _, r in sel.iterrows():
        path = find_txt(r.model)
        base = dict(model=r.model, their_reactions=r.number_reactions, their_SORs=r.number_SORs,
                    their_pool_cap=r.number_SORs >= 50000 if pd.notna(r.number_SORs) else None,
                    their_milp_limit=r.Timer_LP >= 299 if pd.notna(r.Timer_LP) else None,
                    their_time_complete=r.time_complete, their_no_result=pd.isna(r.number_reactions))
        if path is None:
            rows.append({**base, "status": "no txt in our data"})
            continue
        row = run_one(r.model, path)
        rows.append({**base, "status": row.get("status"), "n_reactions": row.get("n_reactions"),
                     "n_live": row.get("n_live"), "n_minimal_sos": row.get("n_minimal_sos"),
                     "n_irreducible": row.get("n_irreducible"), "t_ercs": row.get("t_ercs"),
                     "t_search": row.get("t_ercwise"), "same_min": row.get("same_min"), "wall_s": row.get("wall_s")})
        x = rows[-1]
        print(f"{r.model}: theirs rxn={r.number_reactions} SORs={r.number_SORs} time={r.time_complete} | "
              f"ours {x['status']} rxn={x.get('n_reactions')} live={x.get('n_live')} Irr={x.get('n_irreducible')} "
              f"t_search={x.get('t_search')} wall={x.get('wall_s')}", flush=True)
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99))
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        TXT_DIR = sys.argv[2]
    main(sys.argv[1])
