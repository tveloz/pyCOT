"""
analyze_model.py -- one E. coli reconstruction on one medium.

    python analyze_model.py <model> <medium|default> [--out DIR]

Record (JSON, outputs/records/<model>__<medium>.json):
  * lattice statistics: ERCs, live ERCs, |F| (minimal SOs), |Irr|, elementary;
  * E_inflow = clos(medium);
  * the maximal closed self-maintaining sets within X^max and the maximal
    organizations (their connected components), exact by
    ecoli_lib.maximal_connected_organizations; the largest set O* is
    decomposed into catalysts E, overproducible F and self-maintaining
    fragile circuits; whether the biomass reaction lies in R_{O*};
  * growth semi-organizations: Min(E_bio), the minimal semi-organizations
    containing the ERC of the biomass reaction, each decomposed into
    catalysts E, overproducible F and fragile circuits (organization iff every
    circuit is self-maintaining);
  * the biomass reactants classified by their role in O* (or, without O*, in
    the smallest growth SO):
      medium        in clos(medium): made from the medium alone
      autocatalytic overproducible but not in clos(medium): grows once seeded
      carrier       in a fragile circuit: a conserved pool, not synthesized
      catalyst      zero net effect in every reaction;
  * the maximal semi-organization X^max decomposed: self-maintaining circuits
    and failing circuits (pools drained and not refilled on this medium).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ecoli_lib import (load_model, fast_decompose, build_full_stoich,   # noqa: E402
                       reaction_descriptions, maximal_connected_organizations, components,
                       maximal_organizations)
from pyCOT.analysis.organizations import compute_organizations           # noqa: E402
from pyCOT.analysis.organizations.irreducibles import minimal_sos        # noqa: E402

pc = lambda m: bin(m).count("1")
MAX_GROWTH_DECOMPOSED = 5
# node cap for listing every maximal closed self-maintaining set (0: only the
# largest, which is always exact by branch and bound)
ENUM_NODES = int(os.environ.get("ECOLI_ENUM_NODES", "0"))

CARRIER_TAGS = [  # (label, regex on a species name)
    ("ACP", r"ACP_c$"), ("thioredoxin", r"^trd(ox|rd)_c$"), ("glutaredoxin", r"^grx(ox|rd)_c$"),
    ("flavodoxin", r"^flx(r|so)_c$"), ("Fe-S scaffold", r"^(isc|suf)"), ("tRNA", r"trna"),
    ("adenylate", r"^(atp|adp|amp)_c$"), ("NAD", r"^nadh?_c$"), ("NADP", r"^nadph?_c$"),
    ("CoA", r"^coa_c$"), ("FAD", r"^fadh?2?_c$"), ("ubiquinone", r"^q8h?2?_c$"),
    ("menaquinone", r"^mqn8_c$|^mql8_c$"), ("folate", r"thf_c$"), ("glutathione", r"^gth(rd|ox)_c$"),
    ("guanylate", r"^(gtp|gdp|gmp)_c$"), ("uridylate", r"^(utp|udp|ump)_c$"),
    ("cytidylate", r"^(ctp|cdp|cmp)_c$"), ("SAM", r"^(amet|ahcys)_c$"),
    ("lipoyl", r"lpl|lipo"), ("molybdopterin", r"^moa|^moad|mpt"),
]


def carrier_labels(names):
    out = []
    for lab, rx in CARRIER_TAGS:
        if any(re.search(rx, n) for n in names):
            out.append(lab)
    return out


def circuit_record(c, rd):
    names = sorted(rd.bitset_to_names(c.species_mask))
    return {"size": c.size(), "self_maintaining": bool(c.is_self_maintaining),
            "labels": carrier_labels(names), "species": names,
            "n_reactions": len(c.reaction_ids)}


def decomposition_record(d, rd, full=True):
    rec = {"size": pc(d.X), "n_RX": d.n_RX, "E": pc(d.E), "F": pc(d.F),
           "F_not_inflow": pc(d.F & ~rd.E0_mask), "is_organization": bool(d.is_org),
           "n_circuits": len(d.circuits),
           "n_sm_circuits": sum(c.is_self_maintaining for c in d.circuits),
           "n_failing_circuits": sum(not c.is_self_maintaining for c in d.circuits),
           "failing_species": sum(c.size() for c in d.circuits if not c.is_self_maintaining),
           "seconds": round(d.seconds, 2)}
    if full:
        rec["catalysts"] = sorted(rd.bitset_to_names(d.E))
        rec["circuits"] = [circuit_record(c, rd) for c in
                           sorted(d.circuits, key=lambda c: (-c.size(), c.species_mask))]
    return rec


def classify(sp_mask, d, rd):
    """role of each species of sp_mask in the decomposition d."""
    out = {}
    circ = {}
    for k, c in enumerate(sorted(d.circuits, key=lambda c: (-c.size(), c.species_mask))):
        for n in rd.bitset_to_names(c.species_mask):
            circ[n] = (k, c.is_self_maintaining)
    for n in rd.bitset_to_names(sp_mask):
        i = rd.species_index_dict[n] if hasattr(rd, "species_index_dict") else dict(rd.species_index)[n]
        bit = 1 << i
        if rd.E0_mask & bit:
            out[n] = "medium"
        elif d.E & bit:
            out[n] = "catalyst"
        elif d.F & bit:
            out[n] = "autocatalytic"
        elif n in circ:
            out[n] = f"carrier{'' if circ[n][1] else '-failing'}#{circ[n][0]}"
        else:
            out[n] = "absent"
    return out


def _role_counts(roles):
    return {k: sum(1 for v in roles.values() if v.split("#")[0] == k)
            for k in ("medium", "autocatalytic", "carrier", "carrier-failing", "catalyst", "absent")}


def biomass_reaction(rn_data, desc):
    cands = [(name, desc.get(name, "")) for name in rn_data.reaction_names
             if desc.get(name, "").upper().startswith("BIOMASS")]
    if not cands:
        return None, None
    core = [c for c in cands if "core" in c[1].lower()]
    name, d = (core or cands)[0]
    return rn_data.reaction_names.index(name), d.split(":")[0]


def analyze(model, medium, out_dir):
    t0 = time.perf_counter()
    rn, used, missing = load_model(model, None if medium == "default" else medium)
    desc = reaction_descriptions(model)
    r = compute_organizations(rn, network_id=model, enumerate_all=False,
                              verify_organizations=False)
    rd = r.rn_data
    S = build_full_stoich(rn)
    rec = {"model": model, "medium": medium, "medium_used": used, "medium_missing": missing,
           "stats": {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.stats.items()},
           "n_inflow_closure": pc(rd.E0_mask), "inflow_closure": sorted(rd.bitset_to_names(rd.E0_mask)),
           "n_xmax": pc(r.max_semiorganization)}

    bi, bname = biomass_reaction(rd, desc)
    rec["biomass"] = bname
    supp = rd.supp_raw[bi] if bi is not None else 0
    if bi is not None:
        rec["biomass_reactants"] = pc(supp)
        rec["biomass_in_inflow_closure"] = (supp & ~rd.E0_mask) == 0

    # ---------------- maximal self-maintaining closed sets / organizations
    # exact largest maximal closed self-maintaining set(s) (branch and bound),
    # then all maximal ones with a node cap (counts are lower bounds if capped)
    largest, lcomplete, lnodes = maximal_organizations(rd, S, r.max_semiorganization,
                                                       largest_only=True, max_nodes=5000)
    if ENUM_NODES:
        orgs, sm_sets, complete, nodes = maximal_connected_organizations(
            rd, S, r.max_semiorganization, max_nodes=ENUM_NODES)
    else:   # largest only
        sm_sets, complete, nodes = list(largest), False, 0
        orgs = [c for m in largest for c in components(rd, m)]
    sm_sets = sorted(set(sm_sets) | set(largest), key=lambda m: -pc(m))
    if largest:
        sm_sets = sorted(largest, key=lambda m: -pc(m)) + [m for m in sm_sets if m not in largest]
    rec["greatest"] = {"exists": bool(sm_sets), "n_maximal_sm_sets": len(sm_sets),
                       "sm_set_sizes": [pc(m | rd.E0_mask) for m in sm_sets],
                       "n_largest": len(largest), "largest_complete": lcomplete, "largest_nodes": lnodes,
                       "n_maximal_orgs": len(orgs),
                       "maximal_org_sizes": sorted((pc(m | rd.E0_mask) for m in orgs), reverse=True),
                       "search_complete": complete, "search_nodes": nodes}
    if sm_sets:
        O = sm_sets[0]
        d = fast_decompose(rd, S, O)
        rec["greatest"].update(decomposition_record(d, rd))
        rec["greatest"]["species"] = sorted(rd.bitset_to_names(O | rd.E0_mask))
        rec["greatest"]["components"] = sorted((pc(c) for c in components(rd, O)), reverse=True)
        rec["greatest"]["removed_from_xmax"] = sorted(rd.bitset_to_names(r.max_semiorganization & ~O))
        if len(sm_sets) > 1:
            inter = sm_sets[0]
            for m in sm_sets[1:]:
                inter &= m
            rec["greatest"]["varying_species"] = sorted(rd.bitset_to_names(
                (sm_sets[0] | sm_sets[1]) & ~inter))[:60]
        if bi is not None:
            rec["greatest"]["grows"] = (supp & ~(O | rd.E0_mask)) == 0
            roles = classify(supp, d, rd)
            rec["greatest"]["biomass_roles"] = roles
            rec["greatest"]["role_counts"] = _role_counts(roles)

    # ---------------- minimal growth semi-organizations
    if bi is not None:
        erc_bio = next((e.erc_id for e in r.ercs if bi in e.reaction_indices), None)
        rec["biomass_erc_live"] = erc_bio in set(r.live)
        if rec["biomass_erc_live"]:
            mins = minimal_sos(r.ercs, r.hier, live=r.live, seeds=[erc_bio], rn_data=rd, cs=r.closure)
            growth = sorted(mins.minimal[erc_bio], key=lambda m: (pc(m), m))
            rec["n_growth_sos"] = len(growth)
            rec["growth_sizes"] = [pc(m | rd.E0_mask) for m in growth]
            gr = []
            for G in growth[:MAX_GROWTH_DECOMPOSED]:
                d = fast_decompose(rd, S, G)
                gg = decomposition_record(d, rd)
                roles = classify(supp, d, rd)
                gg["biomass_roles"] = roles
                gg["role_counts"] = _role_counts(roles)
                gr.append(gg)
            rec["growth"] = gr
            inter, union = ~0, 0
            for G in growth:
                inter &= G
                union |= G
            rec["growth_core_size"] = pc(inter & r.max_semiorganization)
            rec["growth_union_size"] = pc(union)

    # ---------------- maximal semi-organization
    d = fast_decompose(rd, S, r.max_semiorganization)
    xm = decomposition_record(d, rd)
    # keep failing circuits short: labels and first species only
    for c in xm["circuits"]:
        if not c["self_maintaining"]:
            c["species"] = c["species"][:12]
    rec["xmax"] = xm
    rec["seconds"] = round(time.perf_counter() - t0, 1)
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{model}__{medium}.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(rec, f, indent=1)
    return rec


def summary_line(rec):
    s = rec["stats"]
    line = (f"{rec['model']:16} {rec['medium']:14} live {s['n_live']:5} F {s['n_F']:5} Irr {s['n_irr']:4} "
            f"elem {s['n_elem']:4} | E_in {rec['n_inflow_closure']:4} Xmax {rec['n_xmax']:5}")
    g = rec["greatest"]
    if g["exists"]:
        rc = g.get("role_counts", {})
        line += (f" | O* {g['size']:5} F {g['F']:5} circ {g['n_circuits']:3} grows {str(g.get('grows')):5}"
                 f" bio med/auto/carr {rc.get('medium')}/{rc.get('autocatalytic')}/{rc.get('carrier')}")
        line += (f" | largest exact {g['largest_complete']} ({g['largest_nodes']} nodes) maxSM "
                 f"{g['n_maximal_sm_sets']}{'' if g['search_complete'] else '+'}")
    else:
        line += " | no organization"
    if rec.get("growth"):
        line += f" | minGrowthSO {rec['n_growth_sos']} org {rec['growth'][0]['is_organization']}"
    line += f" ({rec['seconds']} s)"
    return line


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("media", nargs="+")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                  "outputs", "records"))
    a = ap.parse_args()
    for med in a.media:
        rec = analyze(a.model, med, a.out)
        print(summary_line(rec), flush=True)
