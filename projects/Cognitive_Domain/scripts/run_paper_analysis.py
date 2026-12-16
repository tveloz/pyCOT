"""
run_paper_analysis.py — every number, table and data file of the paper
"The Cognitive Domain of a Chemical Organization".

Sections
  farm   : Farm_agro_stages (toy model): organizations, exact cognitive cones,
           perturbation classes, capacity (tolerance, recovery time, Pareto),
           interaction between organizations, water supply.
  ecoli  : e_coli_core: organizations, conserved cores, exact cones of the
           small organizations, perturbation classes, environmental changes
           (removal of each inflow).

Outputs: projects/Cognitive_Domain/paper/generated/{farm,ecoli}.json

HOW TO RUN
  python projects/Cognitive_Domain/scripts/run_paper_analysis.py [farm] [ecoli]
"""
from __future__ import annotations
import os, sys, json, time, tempfile, warnings
_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
sys.path.insert(0, os.path.join(_repo, "src"))
sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
warnings.filterwarnings("ignore")

import numpy as np

from pyCOT.io.functions import read_txt
from pyCOT.analysis.organizations import compute_organizations
from pyCOT.analysis.cognitive_domain import (
    ProcessSpace, process_space, process_space_of, domain_witness, repertoire,
    conservation_laws, cognitive_control, tolerance, recovery_time, pareto_slice,
    cognitive_cone, response_polyhedron)

OUT = os.path.join(_repo, "projects", "Cognitive_Domain", "paper", "generated")
os.makedirs(OUT, exist_ok=True)
FARM = os.path.join(_repo, "data", "Examples_tests", "FarmVariants", "Farm_agro_stages.txt")
ECOLI = os.path.join(_repo, "data", "biochemical_databases", "BiGG", "bigg_e_coli_core.txt")
KAPPA = 1.0          # common rate bound of the capacity analysis (farm)


def law_str(law):
    return " + ".join(("" if c == 1 else f"{c}\\,") + s for s, c in law.coefficients.items())


def drop_reactions(sp: ProcessSpace, names) -> ProcessSpace:
    keep = [j for j, r in enumerate(sp.reactions) if r not in set(names)]
    return ProcessSpace(sp.S[:, keep], sp.species, tuple(sp.reactions[j] for j in keep))


# ══════════════════════════════════════════════════════════════════════════════
def farm_label(species):
    s = set(species)
    parts = []
    if "grain" in s: parts.append("Cr")
    if "grass" in s: parts.append("Pa")
    if "cows" in s: parts.append("Ca")
    if "chickens" in s: parts.append("Po")
    return "+".join(parts) if parts else "W"


def run_farm():
    print("=" * 70, "\nFARM (Farm_agro_stages)\n" + "=" * 70)
    rn = read_txt(FARM)
    res = compute_organizations(rn, verify_organizations=True)
    out = {"species": [s.name for s in rn.species()],
           "reactions": {r.name(): str(r) for r in rn.reactions()},
           "food": list(res.inflow_closure), "n_so": len(res.semiorganizations),
           "orgs": [], "sos": []}
    spaces = {}
    for so in res.semiorganizations:
        sp = process_space_of(res, so)
        t = time.perf_counter()
        cone = cognitive_cone(sp)
        dt = time.perf_counter() - t
        laws = conservation_laws(sp)
        rec = {"label": farm_label(so.species_names), "species": sorted(so.species_names),
               "n_species": sp.n_species, "n_reactions": sp.n_reactions,
               "F": sorted(cone.F), "E": sorted(cone.catalysts),
               "conserved": sorted(cone.conserved), "laws": [law_str(l) for l in laws],
               "blocks": [{"species": list(b.species), "covers": b.covers,
                           "local_modes": int(b.rays.shape[0])} for b in cone.blocks],
               "n_modes": cone.n_rays, "n_stationary": int(cone.stationary.sum()),
               "is_organization": bool(so.is_organization), "t_cone_s": dt}
        (out["orgs"] if so.is_organization else out["sos"]).append(rec)
        if so.is_organization:
            spaces[rec["label"]] = (sp, cone, so)
        print(f"  {'ORG' if so.is_organization else 'so '} {rec['label']:10s} {cone.summary()}  "
              f"laws={rec['laws']}")
    # lattice (organizations only, by inclusion)
    orgs = out["orgs"]
    covers = []
    for a in orgs:
        for b in orgs:
            if set(a["species"]) < set(b["species"]) and not any(
                    set(a["species"]) < set(c["species"]) < set(b["species"]) for c in orgs):
                covers.append([a["label"], b["label"]])
    out["org_covers"] = covers

    # ── full farm: perturbation classes, capacity ───────────────────────────
    full = max(spaces, key=lambda k: spaces[k][0].n_species)
    sp, cone, so = spaces[full]
    out["full_label"] = full
    rows = []
    for s in sp.species:
        loss = cognitive_control(sp, {s: -1.0})
        lam = tolerance(sp, {s: -1.0}, kappa=KAPPA)
        rows.append({"species": s, "controllable": loss.controllable,
                     "certificate": None if loss.controllable else
                     {sp.species[i]: round(float(x), 6) for i, x in enumerate(loss.certificate) if x > 1e-9},
                     "tolerance": None if np.isnan(lam) else lam,
                     "recovery_time": None if not lam > 0 else 1.0 / lam})
    out["full_perturbations"] = rows
    # reshuffle inside the poultry moiety, and erosion of it
    out["full_moiety"] = {
        "rest": cognitive_control(sp, {"chickens": -1.0, "chickens_resting": 1.0}).controllable,
        "erosion": cognitive_control(sp, {"chickens": -1.0}).controllable}
    # minimal responses to the loss of grain, money, infrastructure
    mr = {}
    for s in ("grain", "money", "infr", "worms"):
        V, M = response_polyhedron(sp, {s: -1.0})
        costs = V.sum(axis=1)
        best = V[int(np.argmin(costs))]
        mr[s] = {"n_minimal_responses": int(V.shape[0]),
                 "cheapest": {sp.reactions[j]: round(float(x), 4) for j, x in enumerate(best) if x > 1e-12},
                 "cheapest_total_flux": float(costs.min())}
        print(f"  minimal responses to loss of {s}: {V.shape[0]}; cheapest {mr[s]['cheapest']}")
    out["minimal_responses"] = mr
    # Pareto frontier between two outputs, and water supply
    pts = pareto_slice(sp, "grain", "milk", kappa=KAPPA, n_angles=41)
    out["pareto_grain_milk"] = pts.tolist()
    water = []
    j_w = sp.reactions.index("R1")
    for kw in (0.25, 0.5, 1, 2, 4, 8, 16):
        kap = np.full(sp.n_reactions, KAPPA); kap[j_w] = kw
        water.append({"kappa_water": kw,
                      "grain": tolerance(sp, {"grain": -1.0}, kappa=kap),
                      "milk": tolerance(sp, {"milk": -1.0}, kappa=kap),
                      "money": tolerance(sp, {"money": -1.0}, kappa=kap)})
    out["water_supply"] = water
    # tolerance profile of every organization (same species set across orgs)
    prof = {}
    for lab, (spx, _c, _s) in spaces.items():
        prof[lab] = {s: tolerance(spx, {s: -1.0}, kappa=KAPPA) for s in spx.species}
    out["tolerance_by_org"] = prof

    # ── interaction: crops (Cr) and pasture-cattle (Pa+Ca) ───────────────────
    a, b = spaces["Cr"][2], spaces["Pa+Ca"][2]
    union = sorted(set(a.species_names) | set(b.species_names))
    join = [x for x in out["sos"] + out["orgs"] if set(x["species"]) == set(union)]
    sp_a, sp_b = spaces["Cr"][0], spaces["Pa+Ca"][0]
    sp_u = process_space(rn, union)
    new_r = [r for r in sp_u.reactions if r not in set(sp_a.reactions) | set(sp_b.reactions)]
    # the encounter reactions acting on Pa+Ca
    S_full = np.asarray(rn.stoichiometry_matrix(), float)
    names_full = list(rn.stoichiometry_matrix().species)
    rx_full = list(rn.stoichiometry_matrix().reactions)
    inter = {}
    for r in new_r:
        col = S_full[:, rx_full.index(r)]
        d = {s: float(col[names_full.index(s)]) for s in sp_b.species if col[names_full.index(s)] != 0}
        cb = cognitive_control(sp_b, d)
        target = spaces["Pa+Ca+Po"][0]
        ct = cognitive_control(target, {s: x for s, x in d.items() if s in target.species})
        inter[r] = {"reaction": str(rn.get_reaction(r)) if hasattr(rn, "get_reaction") else r,
                    "effect_on_PaCa": d, "controllable_by_PaCa": cb.controllable,
                    "certificate": None if cb.controllable else
                    {sp_b.species[i]: round(float(x), 6) for i, x in enumerate(cb.certificate) if x > 1e-9},
                    "controllable_by_PaCaPo": ct.controllable}
    out["interaction"] = {"A": "Cr", "B": "Pa+Ca", "union": union,
                          "union_is_organization": bool(join and join[0]["is_organization"]),
                          "encounter_reactions": new_r, "effects": inter,
                          "union_blocks": join[0]["blocks"] if join else None}
    print("  interaction:", json.dumps(out["interaction"], indent=1)[:1500])
    json.dump(out, open(os.path.join(OUT, "farm.json"), "w"), indent=1, default=float)
    return out


# ══════════════════════════════════════════════════════════════════════════════
INFLOWS = {"glc__D_e": "R80_rev", "o2_e": "R92_rev", "nh4_e": "R90_rev", "pi_e": "R94_rev",
           "co2_e": "R74_rev", "h2o_e": "R86_rev", "h_e": "R84_rev"}


def without_inflow(path, rid):
    lines = open(path, encoding="utf-8").read().splitlines()
    keep = [l for l in lines if not l.strip().startswith(rid + ":")]
    assert len(keep) == len(lines) - 1, rid
    f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8")
    f.write("\n".join(keep) + "\n"); f.close()
    return f.name


def run_ecoli(max_cone_reactions=47):
    print("=" * 70, "\nE. COLI CORE\n" + "=" * 70)
    rn = read_txt(ECOLI)
    res = compute_organizations(rn, verify_organizations=True)
    orgs = sorted(res.organizations, key=lambda o: (o.size, o.species_names))
    out = {"n_species": len(rn.species()), "n_reactions": len(rn.reactions()),
           "n_so": len(res.semiorganizations), "food": list(res.inflow_closure), "orgs": []}
    for k, so in enumerate(orgs, 1):
        sp = process_space_of(res, so)
        rep = repertoire(sp)
        laws = conservation_laws(sp)
        rec = {"label": f"O{k}", "species": sorted(so.species_names), "n_species": sp.n_species,
               "n_reactions": sp.n_reactions, "n_F": len(rep.overproducible),
               "conserved": sorted(rep.conserved), "laws": [law_str(l) for l in laws]}
        if sp.n_reactions <= max_cone_reactions:
            t = time.perf_counter()
            c = cognitive_cone(sp)
            rec.update(n_modes=c.n_rays, n_stationary=int(c.stationary.sum()),
                       t_cone_s=time.perf_counter() - t,
                       blocks=[{"species": list(b.species), "covers": b.covers,
                                "local_modes": int(b.rays.shape[0])} for b in c.blocks])
        out["orgs"].append(rec)
        print(f"  O{k}: |X|={sp.n_species} |R|={sp.n_reactions} |F|={rec['n_F']} "
              f"modes={rec.get('n_modes')} laws={rec['laws']}")
    # covers among organizations
    covers = []
    for a in out["orgs"]:
        for b in out["orgs"]:
            A, B = set(a["species"]), set(b["species"])
            if A < B and not any(A < set(c["species"]) < B for c in out["orgs"]):
                covers.append([a["label"], b["label"]])
    out["org_covers"] = covers
    # extra species of each organization relative to its lower covers
    for o in out["orgs"]:
        lows = [set(x["species"]) for x in out["orgs"] if [x["label"], o["label"]] in covers]
        base = set().union(*lows) if lows else set(out["food"])
        o["new_species"] = sorted(set(o["species"]) - base)

    # ── perturbation classes on the maximal organization ────────────────────
    top = orgs[-1]
    sp = process_space_of(res, top)
    tests = {}
    for law in conservation_laws(sp):
        sup = list(law.support)
        s0 = sup[0]
        tests[f"loss of {s0}"] = cognitive_control(sp, {s0: -1.0}).controllable
        if len(sup) > 1:
            c0, c1 = law.coefficients[sup[0]], law.coefficients[sup[1]]
            d = {sup[0]: -1.0, sup[1]: float(c0) / float(c1)}
            tests[f"{sup[0]} -> {sup[1]}"] = cognitive_control(sp, d).controllable
    rep = repertoire(sp)
    F = list(rep.overproducible)
    tests["loss of every F species at once"] = cognitive_control(sp, {s: -1.0 for s in F}).controllable
    out["top_tests"] = tests
    print("  perturbation tests:", tests)

    # ── environmental change: remove each inflow ────────────────────────────
    env = {}
    for food, rid in INFLOWS.items():
        path = without_inflow(ECOLI, rid)
        rn2 = read_txt(path)
        res2 = compute_organizations(rn2, verify_organizations=True)
        orgs2 = [set(o.species_names) for o in res2.organizations]
        row = {}
        for o in out["orgs"]:
            X = set(o["species"])
            inside = [Y for Y in orgs2 if Y <= X]
            best = max(inside, key=len) if inside else set()
            row[o["label"]] = {"persists": X in orgs2, "largest_remaining": len(best),
                               "lost": sorted(X - best)}
        env[food] = {"n_orgs_after": len(orgs2), "by_org": row}
        os.unlink(path)
        print(f"  without {food}: {len(orgs2)} organizations; top persists="
              f"{row[out['orgs'][-1]['label']]['persists']}, keeps "
              f"{row[out['orgs'][-1]['label']]['largest_remaining']} species")
    out["environment"] = env
    json.dump(out, open(os.path.join(OUT, "ecoli.json"), "w"), indent=1, default=float)
    return out


if __name__ == "__main__":
    which = sys.argv[1:] or ["farm", "ecoli"]
    if "farm" in which:
        run_farm()
    if "ecoli" in which:
        run_ecoli()
