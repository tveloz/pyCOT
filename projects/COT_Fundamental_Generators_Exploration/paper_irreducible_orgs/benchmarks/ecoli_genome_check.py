"""
ecoli_genome_check.py -- our irreducibles against the basis of Centler et al.
(compare_centler.run_network, budget 300 s) on the E. coli networks of the
corpus: central_ecoli (their own 2008 benchmark), e_coli_core, and the
genome-scale reconstructions iAF1260 and iML1515.
Writes benchmarks/ecoli_genome_check.csv.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_centler as cc                                                    # noqa: E402

NETS = ["central_ecoli", "e_coli_core", "iAF1260", "iML1515"]

if __name__ == "__main__":
    from gen_v2.networks import discover_networks
    G = {n: p for n, p, _ in discover_networks(1, 10**7)}
    out = os.path.join(HERE, "ecoli_genome_check.csv")
    with open(out, "w", newline="", encoding="utf-8") as f:
        csv.DictWriter(f, fieldnames=cc.FIELDS).writeheader()
    for name in NETS:
        row = cc.run_network(-1, name, G[name])
        with open(out, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=cc.FIELDS).writerow(row)
        print({k: row.get(k) for k in ("network", "n_reactions", "n_E0", "n_live", "t_ours", "n_irr",
                                       "centler_init_complete", "t_centler_init", "n_centler_init",
                                       "centler_complete", "t_centler", "n_centler_basis",
                                       "irr_in_centler")}, flush=True)
