"""
run_endosymbiosis.py -- compare the organizational structure of a host, a
symbiont and their merger (engulfment), for chosen host / symbiont / food
combinations.

HOW TO USE
  1. In RUNS below, uncomment the (host, symbiont, scenario) lines you want and
     comment the others. Any organism of ORGANISMS can be host or symbiont.
  2. Run from this folder:
         python run_endosymbiosis.py                 the RUNS block
         python run_endosymbiosis.py --set sweep     the similarity sweep (SWEEP)
         python run_endosymbiosis.py --set all       both
     options
         --lp          test with the LP which irreducibles of the host, the
                       symbiont and the merger are organizations; gives the SM
                       structures next to the SSM ones (structures_SM.png)
         --lp-hybrid   the LP on the hybrid irreducibles of the merger only
                       (no SM structures)
         --worker k/n  run only every n-th combination starting at k (k = 1..n),
                       to share a set among n processes
         --skip-done   skip combinations whose summary.json already has the
                       requested LP mode
     A run without LP overwrites the LP columns of an earlier run of the same
     combination.
  3. Results go to ../outputs/runs/<host>__<symbiont>__<scenario>/ :
         structures_SSM.png   the three Hasse diagrams (host, symbiont, merger)
                              of the irreducible semi-organizations
         structures_SM.png    the same restricted to organizations (with --lp)
         composition.png      counts (SSM and SM), classes, sizes
         {host,symbiont,merged}_{SSM,SM}.html   interactive versions (hover)
         irreducibles_merged.csv, summary.json, log.txt
     and a line per run is appended to ../outputs/runs/overview.csv.
     complementarity_index.py collects the summaries into the similarity plot.

WHAT IS COMPUTED (details in endosymbiosis_irreducibles.py)
  For the host alone, the symbiont alone and the merger, the irreducible
  semi-organizations (Irr) above E0, the closure of the food. In the merger
  the symbiont is engulfed: its extracellular species become the host's
  cytosolic species, so its transporters connect it to the host cytosol; only
  the "direct" food of the scenario (O2, light) reaches it from outside.
  Each irreducible of the merger is classed as
    host / symbiont      uses reactions of one side only
    juxtaposed           both sides, neither needs the other
    interdependent       a side consumes species that only the other produces
    novel                contains reactions that were NOT live in the partner
                         alone (they fire only thanks to the other side);
                         novel_metabolic if one of them is chemistry inside one
                         compartment (not only transport)
  "novel" and "interdependent" are the candidates for emergent metabolic
  functions.

  Similarity of host and symbiont (summary.json, "similarity"): Jaccard index
  of their metabolites, compartments ignored (ModelSEED species through their
  BiGG aliases), over all metabolites of the models (jaccard_all) and over
  the metabolites of the maximal semi-organization of each partner alone in
  its medium (jaccard_live, the metabolism that can run).

THE SWEEP
  Two hosts, a eukaryote (S. cerevisiae iMM904) and an archaeon (M. barkeri
  iAF692), each with the same 16 symbionts, from the host itself and a
  congeneric model to bacteria, an archaeon, a eukaryotic alga and a
  parasite. These leave a gap in similarity (Jaccard 0.4-0.7); a third host,
  E. coli iML1515, with graded relatives (other E. coli strain, Shigella,
  Klebsiella, Yersinia, Salmonella, Pseudomonas, ...) covers it. Everybody lives in one STANDARD medium (minerals, several carbon
  and energy sources, O2, light), alone and as host, so the pair is the only
  thing that changes along the sweep.

The food scenarios of RUNS are PROVISIONAL (chosen by us to be biochemically
plausible); replace them by Daniela's.
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
import time

sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
from endosymbiosis_irreducibles import (Case, Food, run_case, read_reactions, species_of,
                                        bigg_counterpart, modelseed_counterpart, TAG as TAG_)
from endosymbiosis_figures import write_all

# =============================================================================
# 1. WHAT TO RUN -- comment / uncomment
# =============================================================================
RUNS = [
    #  host                      symbiont                   scenario
    # --- mitochondrion-like: archaeal host, alpha-proteobacterial symbiont
    ("M_acetivorans_iVS941",   "P_denitrificans_Pd1222", "methanol_acetate"),
    # ("M_acetivorans_iVS941", "P_denitrificans_Pd1222", "CO_only"),
    # ("M_barkeri_iAF692",     "P_denitrificans_Pd1222", "methanogenic_rich"),
    # ("M_barkeri_iAF692",     "P_denitrificans_Pd1222", "H2_syntrophy"),
    # ("M_barkeri_iAF692",     "P_denitrificans_Pd1222", "anoxic_H2_CO2"),
    # ("S_solfataricus_iTU515", "P_denitrificans_Pd1222", "..."),   # model not available yet
    # --- chloroplast-like: algal host (chloroplast removed), cyanobacterial symbiont
    # ("C_reinhardtii_iRC1080", "Synechocystis_iJN678",  "mixotrophic"),
    # ("C_reinhardtii_iRC1080", "Synechocystis_iJN678",  "photoautotrophic"),
    # ("C_reinhardtii_iRC1080", "Synechocystis_iJN678",  "N_pulse"),
    # --- crossed combinations
    # ("M_barkeri_iAF692",     "Synechocystis_iJN678",   "methanogenic_rich"),
    ("M_acetivorans_iVS941", "Synechocystis_iJN678",   "methanol_acetate"),
    # ("C_reinhardtii_iRC1080", "P_denitrificans_Pd1222", "mixotrophic"),
]

SWEEP_SYMBIONTS = ["Synechocystis_iJN678", "E_coli_iML1515", "P_putida_iJN746", "B_subtilis_iYO844",
                   "M_tuberculosis_iNJ661", "G_metallireducens_iAF987", "C_ljungdahlii_iHN637",
                   "L_lactis_iNF517", "H_pylori_iIT341", "T_maritima_iLJ478",
                   "P_denitrificans_Pd1222", "C_reinhardtii_iRC1080_full", "P_falciparum_iAM_Pf480"]
# E. coli host: graded relatives, to cover intermediate similarity (Jaccard of
# all metabolites with iML1515 in brackets), the gap left by the two hosts above
ECOLI_SERIES = ["E_coli_iML1515",            # 1.00
                "E_coli_iEC1372_W3110",      # 0.85  another E. coli strain
                "S_flexneri_iSFV_1184",      # 0.84
                "K_pneumoniae_iYL1228",      # 0.74
                "Y_pestis_iPC815",           # 0.71
                "S_enterica_STM_v1_0",       # 0.71
                "S_enterica_iYS1720",        # 0.58
                "P_putida_iJN1463",          # 0.46
                "P_putida_iJN746",           # 0.37
                "B_subtilis_iYO844",         # 0.35
                "Synechocystis_iJN678",      # 0.34
                "S_cerevisiae_iMM904",       # 0.29
                "M_barkeri_iAF692"]          # 0.25
SWEEP = ([("S_cerevisiae_iMM904", s, "standard") for s in
          ["S_cerevisiae_iMM904", "S_cerevisiae_iND750", "M_barkeri_iAF692"] + SWEEP_SYMBIONTS]
         + [("M_barkeri_iAF692", s, "standard") for s in
            ["M_barkeri_iAF692", "M_acetivorans_iVS941", "S_cerevisiae_iMM904"] + SWEEP_SYMBIONTS]
         + [("E_coli_iML1515", s, "standard") for s in ECOLI_SERIES])

TIME_BUDGET_S = 3600      # per network, for the search of minimal SOs

# =============================================================================
# 2. ORGANISMS (any of them can be host or symbiont)
#    ns: species namespace, "bigg" or "modelseed".
#    medium: the organism's own medium when it is a symbiont in a scenario that
#    does not fix one (RUNS); the sweep uses STANDARD for everybody.
# =============================================================================
REPO = os.path.normpath(os.path.join(_here, "..", "..", ".."))
BIGG = os.path.join(REPO, "data", "biochemical_databases", "BiGG")
MSEED = os.path.join(REPO, "data", "ModelSEED")
ARCHAEA = os.path.join(REPO, "data", "Archaea")
PD_SPECIES = os.path.join(MSEED, "paracoccus_Pd1222_species.tsv")

PD_MEDIUM = ["cpd00001_e0", "cpd00067_e0", "cpd00013_e0", "cpd00009_e0", "cpd00048_e0",
             "cpd00254_e0", "cpd10516_e0", "cpd00149_e0", "cpd00034_e0", "cpd00030_e0",
             "cpd00058_e0", "cpd00205_e0", "cpd00063_e0", "cpd00099_e0", "cpd00971_e0",
             #  H2O, H+, NH3, Pi, sulfate, Mg, Fe3+, Co, Zn, Mn, Cu, K, Ca, Cl, Na+
             "cpd00027_e0", "cpd00007_e0", "cpd00011_e0"]            # glucose, O2, CO2
SY_MEDIUM = ["h2o_e", "h_e", "pi_e", "so4_e", "mg2_e", "na1_e", "fe2_e", "fe3_e", "k_e",
             "ca2_e", "mn2_e", "zn2_e", "cu2_e", "cobalt2_e", "mobd_e", "ni2_e",
             "co2_e", "no3_e", "o2_e", "photon_e"]

# one medium for everybody in the sweep: minerals, N, S, the vitamins the
# methanogens need, several carbon and energy sources, O2 and light
STANDARD = ["h2o_e", "h_e", "pi_e", "so4_e", "so3_e", "h2s_e", "nh4_e", "no3_e",
            "k_e", "na1_e", "mg2_e", "ca2_e", "mn2_e", "zn2_e", "cu2_e", "cobalt2_e", "mobd_e",
            "ni2_e", "cl_e", "fe2_e", "fe3_e", "4abz_e", "nac_e",
            "glc__D_e", "ac_e", "meoh_e", "h2_e", "co2_e", "o2_e", "photon_e"]


def _bigg(label, file, **kw):
    return dict(label=label, path=os.path.join(BIGG, file), ns="bigg", **kw)


ORGANISMS = {
    # archaea
    "M_barkeri_iAF692": _bigg("M. barkeri iAF692", "bigg_iAF692.txt"),
    "M_acetivorans_iVS941": dict(label="M. acetivorans iVS941", path=os.path.join(ARCHAEA, "iVS941.txt"),
                                 ns="bigg"),
    # eukaryotes
    "S_cerevisiae_iMM904": _bigg("S. cerevisiae iMM904", "bigg_iMM904.txt"),
    "S_cerevisiae_iND750": _bigg("S. cerevisiae iND750", "bigg_iND750.txt"),
    "C_reinhardtii_iRC1080": _bigg("C. reinhardtii iRC1080 (no chloroplast)", "bigg_iRC1080.txt",
                                   delete_compartments=("_h", "_u")),   # stroma, thylakoid lumen
    "C_reinhardtii_iRC1080_full": _bigg("C. reinhardtii iRC1080", "bigg_iRC1080.txt"),
    "P_falciparum_iAM_Pf480": _bigg("P. falciparum iAM_Pf480", "bigg_iAM_Pf480.txt"),
    # bacteria
    "Synechocystis_iJN678": _bigg("Synechocystis iJN678", "bigg_iJN678.txt", medium=SY_MEDIUM),
    "E_coli_iML1515": _bigg("E. coli iML1515", "bigg_iML1515.txt"),
    "E_coli_iEC1372_W3110": _bigg("E. coli W3110 iEC1372_W3110", "bigg_iEC1372_W3110.txt"),
    "S_flexneri_iSFV_1184": _bigg("S. flexneri iSFV_1184", "bigg_iSFV_1184.txt"),
    "K_pneumoniae_iYL1228": _bigg("K. pneumoniae iYL1228", "bigg_iYL1228.txt"),
    "Y_pestis_iPC815": _bigg("Y. pestis iPC815", "bigg_iPC815.txt"),
    "S_enterica_STM_v1_0": _bigg("S. enterica STM_v1_0", "bigg_STM_v1_0.txt"),
    "S_enterica_iYS1720": _bigg("S. enterica iYS1720", "bigg_iYS1720.txt"),
    "P_putida_iJN1463": _bigg("P. putida iJN1463", "bigg_iJN1463.txt"),
    "P_putida_iJN746": _bigg("P. putida iJN746", "bigg_iJN746.txt"),
    "B_subtilis_iYO844": _bigg("B. subtilis iYO844", "bigg_iYO844.txt"),
    "M_tuberculosis_iNJ661": _bigg("M. tuberculosis iNJ661", "bigg_iNJ661.txt"),
    "G_metallireducens_iAF987": _bigg("G. metallireducens iAF987", "bigg_iAF987.txt"),
    "C_ljungdahlii_iHN637": _bigg("C. ljungdahlii iHN637", "bigg_iHN637.txt"),
    "L_lactis_iNF517": _bigg("L. lactis iNF517", "bigg_iNF517.txt"),
    "H_pylori_iIT341": _bigg("H. pylori iIT341", "bigg_iIT341.txt"),
    "T_maritima_iLJ478": _bigg("T. maritima iLJ478", "bigg_iLJ478.txt"),
    "P_denitrificans_Pd1222": dict(label="P. denitrificans Pd1222",
                                   path=os.path.join(MSEED, "paracoccus_Pd1222.txt"), ns="modelseed",
                                   medium=PD_MEDIUM),
}
DIRECT = {"O2": "o2_e", "light": "photon_e"}       # BiGG names; ModelSEED through the aliases


# ---------------------------------------------------------------- namespaces
_ALIASES: dict = {}


def modelseed_aliases() -> dict:
    """ModelSEED species -> set of BiGG base names (species table)."""
    if not _ALIASES:
        with open(PD_SPECIES, encoding="utf-8") as fh:
            next(fh)
            for ln in fh:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2]:
                    _ALIASES[p[0]] = {a.replace("-", "__") for a in p[2].split(",")} | set(p[2].split(","))
    return _ALIASES


def to_namespace(org: dict, bigg_names: list[str], species: set) -> list[str]:
    """BiGG extracellular names -> the organism's names, kept if it has them."""
    if org["ns"] == "bigg":
        return [s for s in bigg_names if s in species]
    al = modelseed_aliases()
    out = []
    for s in bigg_names:
        base = s[:-2]
        hit = sorted(c for c in species if c.endswith("_e0") and base in al.get(c, ()))
        if hit:
            out.append(hit[0])
    return out


def counterpart_of(org: dict):
    return modelseed_counterpart(PD_SPECIES) if org["ns"] == "modelseed" else bigg_counterpart


_COMP = re.compile(r"_[a-z]{1,2}\d?$")


def metabolite_keys(org: dict, names) -> list[frozenset]:
    """One key per metabolite, compartments ignored: a set of BiGG base names
    (one name for BiGG species, the aliases for ModelSEED ones)."""
    al = modelseed_aliases() if org["ns"] == "modelseed" else {}
    keys = set()
    for s in names:
        if org["ns"] == "modelseed":
            a = al.get(s)
            keys.add(frozenset(a) if a else frozenset({_COMP.sub("", s)}))
        else:
            keys.add(frozenset({_COMP.sub("", s)}))
    return list(keys)


def jaccard(A: list[frozenset], B: list[frozenset]) -> dict:
    """Jaccard index of two metabolite sets; a key of A matches B when one of
    its names is a name of B (aliases make keys sets of names)."""
    namesB = set().union(*B) if B else set()
    namesA = set().union(*A) if A else set()
    inter_a = sum(1 for k in A if k & namesB)
    inter_b = sum(1 for k in B if k & namesA)
    inter = min(inter_a, inter_b)
    union = len(A) + len(B) - inter
    return {"jaccard": round(inter / union, 4) if union else 0.0, "shared": inter,
            "n_host": len(A), "n_symbiont": len(B)}


# =============================================================================
# 3. FOOD SCENARIOS (host medium; what reaches the symbiont directly)
#    replenished: with inflow. nonreplenished: initial amount only.
#    Species a host does not have are dropped with a note.
#    symbiont_medium: "own" (ORGANISMS[...]["medium"], else STANDARD) or a list
#    of BiGG names (translated to the symbiont's namespace).
# =============================================================================
METHANOGEN_BASE = ["h2o_e", "h_e", "nh4_e", "pi_e", "h2s_e", "na1_e", "ni2_e", "cobalt2_e",
                   "fe2_e", "4abz_e", "nac_e", "so3_e"]
ALGA_BASE = ["h2o_e", "h_e", "pi_e", "so4_e", "mg2_e", "na1_e", "fe2_e", "fe3_e"]

SCENARIOS = {
    "methanogenic_rich": dict(replenished=METHANOGEN_BASE + ["co2_e", "h2_e", "meoh_e", "ac_e"],
                              direct=["O2"]),
    "methanol_acetate": dict(replenished=METHANOGEN_BASE + ["co2_e", "meoh_e", "ac_e"], direct=["O2"]),
    "CO_only": dict(replenished=METHANOGEN_BASE + ["co_e"], direct=["O2"]),
    "H2_syntrophy": dict(replenished=METHANOGEN_BASE + ["co2_e"], nonreplenished=["h2_e", "ac_e"],
                         direct=["O2"]),
    "anoxic_H2_CO2": dict(replenished=METHANOGEN_BASE + ["co2_e", "h2_e"], direct=[]),
    "mixotrophic": dict(replenished=ALGA_BASE + ["co2_e", "o2_e", "nh4_e", "no3_e", "ac_e"],
                        direct=["light"]),
    "photoautotrophic": dict(replenished=ALGA_BASE + ["co2_e", "o2_e", "nh4_e", "no3_e"],
                             direct=["light"]),
    "N_pulse": dict(replenished=ALGA_BASE + ["co2_e", "o2_e"], nonreplenished=["nh4_e", "no3_e"],
                    direct=["light"]),
    "standard": dict(replenished=STANDARD, direct=["O2", "light"], symbiont_medium=STANDARD),
}


# =============================================================================
# 4. Running
# =============================================================================
def build_case(host_key, symb_key, scen_key) -> Case:
    h, s, sc = ORGANISMS[host_key], ORGANISMS[symb_key], SCENARIOS[scen_key]
    if h["ns"] != "bigg":
        raise ValueError(f"host {host_key}: only BiGG-named hosts (the symbiont is mapped onto them)")
    host_species = species_of(read_reactions(h["path"]))
    symb_species = species_of(read_reactions(s["path"]))
    keep = lambda L: [x for x in L if x in host_species]
    dropped = [x for x in sc.get("replenished", []) + sc.get("nonreplenished", []) if x not in host_species]
    if dropped:
        print(f"  note: {h['label']} has no {', '.join(dropped)}: dropped from the scenario")
    sm = sc.get("symbiont_medium", "own")
    if sm == "own":
        symb_medium = s.get("medium") or to_namespace(s, STANDARD, symb_species)
    else:
        symb_medium = to_namespace(s, sm, symb_species)
    direct = to_namespace(s, [DIRECT[t] for t in sc.get("direct", [])], symb_species)
    return Case(name=f"{host_key}__{symb_key}__{scen_key}", mode="engulfed",
                host_path=h["path"], symb_path=s["path"],
                host_food=Food(keep(sc.get("replenished", [])), keep(sc.get("nonreplenished", []))),
                symb_food=Food(list(symb_medium)), symb_direct_food=direct,
                host_delete_compartments=h.get("delete_compartments", ()),
                counterpart=counterpart_of(s),
                notes=f"host {h['label']}, symbiont {s['label']}, scenario {scen_key}")


def similarity(R, host_key, symb_key) -> dict:
    h, s = ORGANISMS[host_key], ORGANISMS[symb_key]
    all_h = metabolite_keys(h, species_of(R.host_alone))
    all_s = metabolite_keys(s, species_of(R.symb_alone))
    live_h = metabolite_keys(h, R.H.live_species)
    live_s = metabolite_keys(s, R.S.live_species)
    return {"all": jaccard(all_h, all_s), "live": jaccard(live_h, live_s)}


def fates_and_environment(R, host_key, symb_key, out_dir) -> dict:
    """gain_loss_env on one run: partner_fates.csv, env_screen.csv,
    env_species.csv; returns the entries for summary.json."""
    from collections import Counter
    from endosymbiosis_figures import _row_index
    from gain_loss_env import partner_fates, screen, tally, environment_bases, make_base_of
    t0 = time.time()
    s_org = ORGANISMS[symb_key]
    aliases = modelseed_aliases() if s_org["ns"] == "modelseed" else None
    base_of = make_base_of(aliases)
    base_s = lambda x: base_of(x, True)            # species of the symbiont alone
    env = environment_bases()

    fates = (partner_fates(R.H, R.M, R.merged_rx, R.side, "host", lambda x: x, R.org_h, R.status_h)
             + partner_fates(R.S, R.M, R.merged_rx, R.side, "symb", R.sp_map, R.org_s, R.status_s))
    _write_csv(os.path.join(out_dir, "partner_fates.csv"), fates)

    rows_m = _row_index(R)
    host_ext_M = {b: x for x in R.M.rn.species_names if not x.endswith(TAG_) and x.endswith("_e")
                  for b in base_of(x)}
    host_ext_H = {b: x for x in R.H.rn.species_names if x.endswith("_e") for b in base_of(x)}
    symb_ext_S = {b: x for x in R.S.rn.species_names if x.endswith(("_e", "_e0")) for b in base_s(x)}
    irr_H = {X: {"id": f"H{k}", "class": "host", "organization": R.org_h[X]} for k, X in enumerate(R.H.irr)}
    irr_S = {X: {"id": f"S{k}", "class": "symbiont", "organization": R.org_s[X]} for k, X in enumerate(R.S.irr)}
    sc_M = screen(R.M, rows_m, env, base_of, network="merger", host_ext=host_ext_M)
    sc_H = screen(R.H, irr_H, env, base_of, network="host_alone", host_ext=host_ext_H)
    sc_S = screen(R.S, irr_S, env, base_s, network="symbiont_alone", host_ext=symb_ext_S)
    _write_csv(os.path.join(out_dir, "env_screen.csv"), sc_M + sc_H + sc_S)

    T = tally([(sc_M, False, base_of), (sc_H, True, base_of), (sc_S, True, base_s)])
    keys = ("hybrid_keeps", "hybrid_replaces", "juxtaposed", "one_sided", "solo")
    flat = [{"metabolite": b, "reading": rd, **{k: d.get(k, 0) for k in keys}}
            for b, per in T.items() for rd, d in per.items()]
    flat.sort(key=lambda r: (r["reading"], -r["hybrid_keeps"], r["solo"]))
    _write_csv(os.path.join(out_dir, "env_species.csv"), flat)

    def counts(rows, reading):
        return dict(Counter(f"{r['class']}:{r.get(reading, '-')}" for r in rows))
    out = {"fates_host": dict(Counter(r["fate"] for r in fates if r["side"] == "host")),
           "fates_symb": dict(Counter(r["fate"] for r in fates if r["side"] == "symb")),
           "env_screen": {net: {"cytosol": counts(rows, "cytosol"), "external": counts(rows, "external")}
                          for net, rows in (("merger", sc_M), ("host_alone", sc_H), ("symbiont_alone", sc_S))},
           "env_top": {rd: [r["metabolite"] for r in flat if r["reading"] == rd and r["hybrid_keeps"] > 0][:15]
                       for rd in ("cytosol", "external")},
           "fates_env_minutes": round((time.time() - t0) / 60, 2)}
    print(f"  fates: host {out['fates_host']}  symbiont {out['fates_symb']}  "
          f"({out['fates_env_minutes']} min with the screen)")
    return out


def _write_csv(path, rows):
    if not rows:
        open(path, "w").close()
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def parse_args(argv):
    opt = {"set": "cases", "lp": False, "worker": (1, 1), "skip_done": False}
    if "--lp" in argv:
        opt["lp"] = True
    elif "--lp-hybrid" in argv:
        opt["lp"] = "hybrid"
    if "--skip-done" in argv:
        opt["skip_done"] = True
    for i, a in enumerate(argv):
        if a == "--set":
            opt["set"] = argv[i + 1]
        if a == "--worker":
            k, n = argv[i + 1].split("/")
            opt["worker"] = (int(k), int(n))
    return opt


def main():
    opt = parse_args(sys.argv[1:])
    lp = opt["lp"]
    combos = {"cases": RUNS, "sweep": SWEEP, "all": RUNS + SWEEP}[opt["set"]]
    k, n = opt["worker"]
    combos = combos[k - 1::n]
    out_root = os.path.normpath(os.path.join(_here, "..", "outputs", "runs"))
    os.makedirs(out_root, exist_ok=True)
    if not combos:
        print("nothing to run (RUNS empty, or no combination for this worker)")
        return
    want_mode = {True: "all", "hybrid": "hybrid", False: "none"}[lp]
    for host_key, symb_key, scen_key in combos:
        name = f"{host_key}__{symb_key}__{scen_key}"
        out_dir = os.path.join(out_root, name)
        sj = os.path.join(out_dir, "summary.json")
        if opt["skip_done"] and os.path.exists(sj):
            with open(sj, encoding="utf-8") as fh:
                prev = json.load(fh)
                if prev.get("lp_mode") == want_mode and (lp is not True or "fates_host" in prev):
                    print(f">>> {name}: done earlier, skipped")
                    continue
        t0 = time.time()
        case = build_case(host_key, symb_key, scen_key)
        R = run_case(case, out_dir, lp=lp, budget=TIME_BUDGET_S, return_results=True)
        labels = (ORGANISMS[host_key]["label"], ORGANISMS[symb_key]["label"])
        figs = write_all(R, labels, out_dir)
        s = R.summary
        s["pair"] = {"host": host_key, "symbiont": symb_key, "scenario": scen_key,
                     "host_label": labels[0], "symbiont_label": labels[1]}
        s["similarity"] = similarity(R, host_key, symb_key)
        if lp is True:
            s.update(fates_and_environment(R, host_key, symb_key, out_dir))
        s["minutes"] = round((time.time() - t0) / 60, 1)
        with open(sj, "w", encoding="utf-8") as fh:
            json.dump(s, fh, indent=1, default=str)
        row = {"host": host_key, "symbiont": symb_key, "scenario": scen_key,
               "jaccard_all": s["similarity"]["all"]["jaccard"],
               "jaccard_live": s["similarity"]["live"]["jaccard"],
               "irr_host": s["host"]["irr"]["n"], "irr_symbiont": s["symbiont"]["irr"]["n"],
               "irr_merged": s["merged"]["irr"]["n"],
               **{f"merged_{c}": s["classes"].get(c, 0) for c in
                  ("host", "symbiont", "juxtaposed", "interdependent", "novel")},
               "merged_novel_metabolic": s.get("classes_novel_metabolic", 0),
               "lp_mode": s["lp_mode"],
               "org_host": s["host"].get("irr_organizations", ""),
               "org_symbiont": s["symbiont"].get("irr_organizations", ""),
               "org_merged": s["merged"].get("irr_organizations", ""),
               **{f"org_merged_{c}": (s.get("organizations") or {}).get(c, "") for c in
                  ("host", "symbiont", "juxtaposed", "interdependent", "novel")},
               "org_merged_novel_metabolic": s.get("organizations_novel_metabolic", ""),
               "host_irr_absorbed": s["autonomy_host_irr"]["absorbed"],
               "symb_irr_absorbed": s["autonomy_symb_irr"]["absorbed"],
               "complete": s["host"]["complete"] and s["symbiont"]["complete"] and s["merged"]["complete"],
               "minutes": s["minutes"]}
        ov = os.path.join(out_root, "overview.csv")
        new = not os.path.exists(ov)
        with open(ov, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(row))
            if new:
                w.writeheader()
            w.writerow(row)
        print(f"\n>>> {name}: done in {s['minutes']} min; pictures: "
              + ", ".join(os.path.basename(p) for p in figs.values()) + f"\n    in {out_dir}\n")


if __name__ == "__main__":
    main()
