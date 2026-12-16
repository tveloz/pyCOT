"""
seeds.py -- what must a cell inherit to restart its metabolism on a medium?

clos(medium) is tiny in a genome-scale model (iML1515 on M9 glucose: 69
species): almost every biomass component is overproducible in the growth
organization but not reachable from the medium alone.  A seed is a set Z with
biomass reactants contained in clos(medium + Z).  We take the biomass
reactants themselves as the candidate pool (what a daughter cell inherits) and
compute minimal seeds by greedy deletion in many random orders; the species
present in every minimal seed found are the obligate seed (a minimal seed
must contain at least one species of each autocatalytic core that the medium
cannot ignite).

    python seeds.py <model> <medium> [--orders 200]
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ecoli_lib import load_model, reaction_descriptions        # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata  # noqa: E402
from analyze_model import biomass_reaction                       # noqa: E402

pc = lambda m: bin(m).count("1")


def make_closure(rd):
    rx = list(zip(rd.supp_raw, rd.prod_raw))

    def clos(Y):
        while True:
            Z = Y
            for s, p in rx:
                if s & ~Z == 0:
                    Z |= p
            if Z == Y:
                return Y
            Y = Z
    return clos


def minimal_seeds(rd, target, pool, orders, rng):
    clos = make_closure(rd)
    E0 = rd.E0_mask
    bits = [1 << i for i in range(pool.bit_length()) if (pool >> i) & 1]
    assert clos(E0 | pool) & target == target, "pool does not ignite the target"
    seeds = Counter()
    for _ in range(orders):
        rng.shuffle(bits)
        Z = pool
        for b in bits:
            if clos(E0 | (Z & ~b)) & target == target:
                Z &= ~b
        seeds[Z] += 1
    return seeds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("medium")
    ap.add_argument("--orders", type=int, default=200)
    ap.add_argument("--with-carriers", action="store_true",
                    help="add the species of the self-maintaining circuits of the largest "
                         "maximal organization (outputs/records) to the candidate pool")
    a = ap.parse_args()
    rn, _, _ = load_model(a.model, None if a.medium == "default" else a.medium)
    rd = build_rndata(rn, network_id=a.model)
    desc = reaction_descriptions(a.model)
    bi, bname = biomass_reaction(rd, desc)
    target = rd.supp_raw[bi] & ~rd.E0_mask
    clos = make_closure(rd)
    out = {"model": a.model, "medium": a.medium, "biomass": bname,
           "n_target": pc(target), "n_inflow_closure": pc(rd.E0_mask)}
    if clos(rd.E0_mask | target) & target != target:
        out["error"] = "biomass reactants do not close"
    pool = target
    if a.with_carriers:
        recp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "records",
                            f"{a.model}__{a.medium}.json")
        g = json.load(open(recp))["greatest"]
        names = [n for c in g["circuits"] if c["self_maintaining"] for n in c["species"]]
        pool |= rd.names_to_bitset(names) & ~rd.E0_mask
        out["carrier_pool"] = len(names)
    seeds = minimal_seeds(rd, target, pool, a.orders, random.Random(1))
    allseed = 0
    common = ~0
    for z in seeds:
        allseed |= z
        common &= z
    freq = Counter()
    for z, k in seeds.items():
        for n in rd.bitset_to_names(z):
            freq[n] += k
    out.update({
        "n_distinct_minimal_seeds": len(seeds),
        "seed_sizes": sorted(Counter(pc(z) for z in seeds.elements()).items()),
        "obligate": sorted(rd.bitset_to_names(common & allseed)),
        "species_frequency": {n: round(k / a.orders, 3) for n, k in freq.most_common()},
        "seeds": [sorted(rd.bitset_to_names(z)) for z, _ in seeds.most_common(10)],
        # the closure of the medium plus each single obligate species
        "single_ignition": {n: pc(clos(rd.E0_mask | rd.names_to_bitset([n])))
                            for n in sorted(rd.bitset_to_names(target))},
    })
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "seeds",
                        f"{a.model}__{a.medium}{'__carriers' if a.with_carriers else ''}.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(out, open(path, "w"), indent=1)
    print(f"{a.model} {a.medium}: clos(medium)={out['n_inflow_closure']}, biomass reactants outside it "
          f"{out['n_target']}; {out['n_distinct_minimal_seeds']} minimal seeds, sizes {out['seed_sizes']}")
    print("  obligate:", out["obligate"])
    print("  most frequent:", list(out["species_frequency"].items())[:15])
    print("  examples:", out["seeds"][:3])
    big = sorted(out["single_ignition"].items(), key=lambda kv: -kv[1])[:10]
    print("  largest single ignitions:", big)


if __name__ == "__main__":
    main()
