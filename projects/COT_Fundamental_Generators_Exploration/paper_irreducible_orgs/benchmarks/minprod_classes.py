"""
minprod_classes.py -- for every genome-scale network of the scaling corpus
(scaling_results.csv, status ok, at least 128 live ERCs): the species
required by some live ERC, classified by their number of live minimal
producers |minprod(s) & Live| (engine.requirement_or_degrees, the quantity
that sets the branching factor of Algorithm 1): exactly 1, exactly 2, 3 or
more (0 is impossible for species required by live ERCs, and is counted
apart as a check).  Checks the mean against minprod_mean of
scaling_results.csv.  No timing is reported, so networks run in parallel.
Writes benchmarks/minprod_classes.csv (resumable).
"""
import csv
import multiprocessing as mp
import os
import sys
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402

OUT = os.path.join(HERE, "minprod_classes.csv")
FIELDS = ["network", "n_live", "n_req", "n0", "n1", "n2", "n3plus", "mean", "mean_ref"]
WORKERS = 3


def work(args):
    name, path, mean_ref = args
    from pyCOT.analysis.organizations.erc import compute_ercs
    from pyCOT.analysis.organizations.hierarchy import build_hierarchy
    from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                         max_semiorganization_species)
    from gen_v2.engine import requirement_or_degrees
    _, rn = org_lp.load(path, name)
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    g = SimpleNamespace(n=len(ercs), species_mask=[e.species_mask for e in ercs],
                        req_mask=[e.req_mask for e in ercs], prod_mask=[e.prod_mask for e in ercs],
                        descendants=hier.descendants)
    act, _ = compute_max_semiorganization(ercs)
    alive = max_semiorganization_species(ercs, act) | rn.E0_mask
    deg = list(requirement_or_degrees(g, alive).values())
    pos = [d for d in deg if d > 0]
    return dict(network=name, n_live=len(act), n_req=len(pos), n0=sum(1 for d in deg if d == 0),
                n1=sum(1 for d in pos if d == 1), n2=sum(1 for d in pos if d == 2),
                n3plus=sum(1 for d in pos if d >= 3),
                mean=round(sum(pos) / len(pos), 3) if pos else 0, mean_ref=mean_ref)


def main():
    from gen_v2.networks import discover_networks
    G = {n: p for n, p, _ in discover_networks(1, 10**7)}
    rows = [r for r in csv.DictReader(open(os.path.join(org_lp.PAPER, "scaling_results.csv"), encoding="utf-8"))
            if r["status"] == "ok" and int(r["n_live"]) >= 128]
    done = set()
    if os.path.exists(OUT):
        done = {r["network"] for r in csv.DictReader(open(OUT, encoding="utf-8"))}
    else:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    todo = [(r["network"], G[r["network"]], r["minprod_mean"]) for r in rows if r["network"] not in done]
    with mp.get_context("spawn").Pool(WORKERS) as pool:
        for row in pool.imap_unordered(work, todo):
            with open(OUT, "a", newline="", encoding="utf-8") as f:
                csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
            print(row, flush=True)


if __name__ == "__main__":
    main()
