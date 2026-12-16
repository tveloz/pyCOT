"""media_orgs.py -- the largest organization O*(medium) of one model on every
medium, with its species and reactions, for medium-to-medium comparison.

O* is computed from the whole species set (closed), which contains every
organization, by ecoli_lib.maximal_organizations(largest_only=True).

    python media_orgs.py <model> [media ...]
writes outputs/media/<model>.json  {medium: {species: [...], reactions: [...], ...}}
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ecoli_lib import (MEDIA, load_model, build_full_stoich, maximal_organizations,
                       fast_decompose, reaction_descriptions)
from pyCOT.analysis.organizations.io_pyCOT import build_rndata
from analyze_model import biomass_reaction, carrier_labels

model = sys.argv[1]
media = sys.argv[2:] or list(MEDIA)
desc = reaction_descriptions(model)
path = os.path.join(HERE, "outputs", "media", f"{model}.json")
os.makedirs(os.path.dirname(path), exist_ok=True)
res = json.load(open(path)) if os.path.exists(path) else {}
for med in media:
    t = time.perf_counter()
    rn, used, missing = load_model(model, med)
    rd = build_rndata(rn, network_id=model)
    S = build_full_stoich(rn)
    allsp = (1 << rd.n_species) - 1
    found, complete, nodes = maximal_organizations(rd, S, allsp & ~rd.E0_mask, largest_only=True,
                                                   max_nodes=5000)
    bi, _ = biomass_reaction(rd, desc)
    rec = {"complete": complete, "nodes": nodes, "n_largest": len(found), "medium_used": used}
    if found:
        O = found[0] | rd.E0_mask
        d = fast_decompose(rd, S, found[0])
        R = [r for r, s in enumerate(rd.supp_raw) if s & ~O == 0]
        rec.update({"size": bin(O).count("1"), "species": sorted(rd.bitset_to_names(O)),
                    "reactions": [rd.reaction_names[r] for r in R],
                    "reaction_ids": sorted({desc.get(rd.reaction_names[r], "").split(":")[0].replace(" (reverse)", "")
                                            for r in R}),
                    "grows": bi in R, "F": bin(d.F).count("1"),
                    "circuits": [{"size": c.size(), "sm": bool(c.is_self_maintaining),
                                  "labels": carrier_labels(rd.bitset_to_names(c.species_mask)),
                                  "species": sorted(rd.bitset_to_names(c.species_mask))}
                                 for c in sorted(d.circuits, key=lambda c: -c.size())]})
    res[med] = rec
    json.dump(res, open(path, "w"), indent=1)
    print(model, med, rec.get("size"), "grows", rec.get("grows"), "reactions", len(rec.get("reactions", [])),
          "exact", complete, f"{time.perf_counter() - t:.0f}s", flush=True)
