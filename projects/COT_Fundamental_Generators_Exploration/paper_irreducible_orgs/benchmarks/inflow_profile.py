"""
inflow_profile.py -- how much of each genome-scale network is absorbed by the
inflow closure E0 (the species produced from the inflow reactions alone).

Question it answers: are the networks of corpus (ii) easy for the algorithm
because their media are open (large E0, few ERCs outside it), or not?

For every network of scaling_results.csv: number of inflow reactions
(lines "Rk:  => ..."), |E0|, |E0| / number of species, and the columns of
scaling_results.csv needed to relate this to the cost of the search.

Writes benchmarks/inflow_profile.csv and prints a summary.
Run:  python benchmarks/inflow_profile.py
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
REPO = os.path.normpath(os.path.join(PAPER, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(PAPER, ".."))

from pyCOT.io.functions import read_txt                      # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata  # noqa: E402
from gen_v2.networks import discover_networks          # noqa: E402

INFLOW = re.compile(r"^[^:]+:\s*=>")


def main() -> None:
    res = {r["network"]: r for r in csv.DictReader(open(os.path.join(PAPER, "scaling_results.csv"), encoding="utf-8"))}
    paths = {n: p for n, p, _ in discover_networks(300, 10**7)}
    rows = []
    for name, r in res.items():
        path = paths[name]
        n_in = sum(1 for line in open(path, encoding="utf-8") if INFLOW.match(line))
        rn = build_rndata(read_txt(path), network_id=name)
        e0 = bin(rn.E0_mask).count("1")
        rows.append(dict(network=name, n_reactions=rn.n_reactions, n_species=rn.n_species,
                         n_inflow=n_in, E0=e0, E0_frac=round(e0 / rn.n_species, 3),
                         n_live=r["n_live"], n_irreducible=r["n_irreducible"],
                         t_ercwise=r["t_ercwise"], states_ercwise=r["states_ercwise"], status=r["status"]))
        print(f"{name:28s} rxn={rn.n_reactions:6d} sp={rn.n_species:5d} inflow={n_in:5d} "
              f"|E0|={e0:5d} ({e0 / rn.n_species:5.1%}) live={r['n_live']}", flush=True)
    out = os.path.join(HERE, "inflow_profile.csv")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    import pandas as pd
    d = pd.DataFrame(rows)
    d["E0_frac"] = d.E0_frac.astype(float)
    print("\n|E0|/species: median %.3f, IQR [%.3f, %.3f], max %.3f" %
          (d.E0_frac.median(), d.E0_frac.quantile(.25), d.E0_frac.quantile(.75), d.E0_frac.max()))
    print("networks with |E0| > 50% of species:", (d.E0_frac > .5).sum(), "of", len(d))
    ok = d[d.status == "ok"].copy()
    for c in ["n_live", "t_ercwise", "states_ercwise"]:
        ok[c] = ok[c].astype(float)
    print("Spearman rho(E0_frac, n_live) = %.2f, (E0_frac, states) = %.2f, (E0_frac, time) = %.2f" % (
        ok.E0_frac.corr(ok.n_live, method="spearman"), ok.E0_frac.corr(ok.states_ercwise, method="spearman"),
        ok.E0_frac.corr(ok.t_ercwise, method="spearman")))
    print("wrote", out)


if __name__ == "__main__":
    main()
