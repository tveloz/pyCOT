"""
org_dorg.py -- organization status of the irreducible semi-organizations of
the BioModels networks of published_dorg_comparison.csv (the networks with at
least 150 reactions of the results table of Peter et al., Sci. Rep. 2023):
the pipeline of main.tex plus one linear program per irreducible, timed, as in
org_scaling.py. One process per network, wall limit WALL_S.

Run:  python benchmarks/org_dorg.py [folder of the .txt networks written by sbml_to_txt_dorg.py]
      (default: benchmarks/dorg_networks/, the 31 converted networks of the paper)
Writes benchmarks/org_dorg.csv
"""
import csv
import multiprocessing as mp
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from org_scaling import child                                                    # noqa: E402

WALL_S = 1800
OUT = os.path.join(HERE, "org_dorg.csv")
FIELDS = ["network", "status", "n_reactions", "n_live", "t_ercs", "t_search", "t_irr", "n_irr", "n_elem",
          "n_irr_org", "n_elem_org", "t_lp_irr", "lp_calls"]


def main(txt_dir):
    rows = list(csv.DictReader(open(os.path.join(HERE, "published_dorg_comparison.csv"), encoding="utf-8")))
    names = [r["model"] for r in rows if r["status"] == "ok"]
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    ctx = mp.get_context("spawn")
    for i, name in enumerate(names):
        path = os.path.join(txt_dir, f"{name}.txt")
        q = ctx.Queue()
        p = ctx.Process(target=child, args=(name, path, q))
        p.start()
        try:
            row = q.get(timeout=WALL_S)
        except Exception:                                                        # noqa: BLE001
            row = dict(network=name, status=f"timeout {WALL_S}s")
        p.join(5)
        if p.is_alive():
            p.kill()
        with open(OUT, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
        print(f"[{i + 1}/{len(names)}] {name}: {row.get('status')} irr={row.get('n_irr')} "
              f"org={row.get('n_irr_org')} t_ercs={row.get('t_ercs')} t_lp={row.get('t_lp_irr')}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "dorg_networks"))
