"""
cases.py -- the endosymbiotic mergers and food scenarios analysed with
endosymbiosis_irreducibles.py.

FOR COMPARING HOST / SYMBIONT / FOOD COMBINATIONS, WITH PICTURES, USE
run_endosymbiosis.py; this file keeps the validation cases and the first
batch of genome-scale cases.

Run:  python cases.py                 list the cases
      python cases.py CASE [--lp]     run one case (outputs/irreducibles/CASE/)
      python cases.py all [--lp]

Validation cases (reproduce the constructions of the earlier version of the
project, now with irreducible SOs):
  toy              toy_model/ (glycolysis host, respiring symbiont, Fe-S cluster)
  mito_ecoli       e_coli_core without oxidative phosphorylation (host) +
                   e_coli_core (symbiont), interface pyruvate/ATP

Cases suggested by the co-author (alpha-proteobacterial symbiont, archaeal
host; cyanobacterial symbiont, algal host):
  mito_*           host Methanosarcina barkeri iAF692 (BiGG) or, in
                   mito_acet_*, M. acetivorans iVS941 (data/Archaea/), symbiont
                   Paracoccus denitrificans Pd1222 (Bordel et al. 2024,
                   data/ModelSEED/), engulfed
  chloro_*         host Chlamydomonas reinhardtii iRC1080 with the chloroplast
                   (compartments _h stroma, _u thylakoid lumen) removed,
                   symbiont Synechocystis iJN678, engulfed

THE FOOD SCENARIOS OF THE mito_* AND chloro_* CASES ARE PROVISIONAL: they are
chosen to exercise the replenished / non-replenished distinction on
biochemically plausible media, and are meant to be replaced by the
scenarios of the co-author.
"""
from __future__ import annotations

import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
from endosymbiosis_irreducibles import (Case, Food, run_case, bigg_counterpart,
                                        modelseed_counterpart)

PROJ = os.path.normpath(os.path.join(_here, ".."))
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
BIGG = os.path.join(REPO, "data", "biochemical_databases", "BiGG")
MSEED = os.path.join(REPO, "data", "ModelSEED")

# ---------------------------------------------------------------- validation
TOY = Case(
    name="toy", mode="free",
    host_path=os.path.join(PROJ, "toy_model", "host_alone.txt"),
    symb_path=os.path.join(PROJ, "toy_model", "symbiont_alone.txt"),
    host_food=Food(["glc_h", "adp_h", "pi_h", "nad_h"]),
    symb_food=Food(["glc_s", "o2_s", "adp_s", "pi_s", "nad_s", "fe_s", "s_s"]),
    interface=["XPORT_PYR: 1 pyr_h => 1 pyr_s__endo;",
               "XPORT_ATP: 1 atp_s__endo => 1 atp_h;",
               "XPORT_FES: 1 fescluster_s__endo => 1 fescluster_h;"],
    notes="toy model of the PNAS draft (toy_model/merged.txt is the same merger)")

CORE_FOOD = ["co2_e", "glc__D_e", "h2o_e", "h_e", "nh4_e", "o2_e", "pi_e"]
MITO_ECOLI = Case(
    name="mito_ecoli", mode="free",
    host_path=os.path.join(BIGG, "bigg_e_coli_core.txt"),
    symb_path=os.path.join(BIGG, "bigg_e_coli_core.txt"),
    host_delete_reactions={"R34_fwd", "R35_rev", "R50", "R134"},   # ATPS4r fwd/rev, CYTBD, NADH16
    host_food=Food(CORE_FOOD), symb_food=Food(CORE_FOOD),
    interface=["XPORT_PYR: 1 pyr_c => 1 pyr_c__endo;",
               "XPORT_ATP: 1 atp_c__endo => 1 atp_c;"],
    notes="real_data/build_mitochondrial_case.py of the PNAS draft")

# ---------------------------------------------- Methanosarcina + Paracoccus
# Water, protons, N, P, S and the metals of the methanogen's own medium are
# always replenished. Carbon/energy and electron acceptors vary.
MB_BASE = ["h2o_e", "h_e", "nh4_e", "pi_e", "h2s_e", "na1_e", "ni2_e", "cobalt2_e", "fe2_e"]
PD_BASE = ["cpd00001_e0", "cpd00067_e0", "cpd00013_e0", "cpd00009_e0", "cpd00048_e0",
           "cpd00254_e0", "cpd10516_e0", "cpd00149_e0", "cpd00034_e0", "cpd00030_e0",
           "cpd00058_e0", "cpd00205_e0", "cpd00063_e0", "cpd00099_e0", "cpd00971_e0"]
#            H2O, H+, NH3, Pi, sulfate, Mg, Fe3+, Co, Zn, Mn, Cu, K, Ca, Cl, Na+
#            (Na+ added 2026-12-10: without it the symbiont's Na+/Pi symporter
#            looked "novel" in the merger only because the host cytosol has Na+)
PD_AEROBIC = PD_BASE + ["cpd00027_e0", "cpd00007_e0", "cpd00011_e0"]   # glucose, O2, CO2
_pd_counter = None


def _pd():
    global _pd_counter
    if _pd_counter is None:
        _pd_counter = modelseed_counterpart(os.path.join(MSEED, "paracoccus_Pd1222_species.tsv"))
    return _pd_counter


ARCHAEA = os.path.join(REPO, "data", "Archaea")
IAF692 = os.path.join(BIGG, "bigg_iAF692.txt")                # M. barkeri
IVS941 = os.path.join(ARCHAEA, "iVS941.txt")                  # M. acetivorans


def mito(name, host_food: Food, direct: list, notes: str, host: str = IAF692) -> Case:
    return Case(name=name, mode="engulfed",
                host_path=host,
                symb_path=os.path.join(MSEED, "paracoccus_Pd1222.txt"),
                host_food=host_food, symb_food=Food(PD_AEROBIC),
                symb_direct_food=direct, counterpart=lambda s: _pd()(s), notes=notes)


MITO_CASES = [
    mito("mito_rich", Food(MB_BASE + ["co2_e", "h2_e", "meoh_e", "ac_e"]), ["cpd00007_e0"],
         "all methanogenic substrates (H2/CO2, methanol, acetate) replenished; O2 reaches the "
         "symbiont directly"),
    mito("mito_h2_syntrophy", Food(MB_BASE + ["co2_e"], ["h2_e", "ac_e"]), ["cpd00007_e0"],
         "hydrogen-hypothesis-like: CO2 replenished, H2 and acetate only as initial amounts "
         "(non-replenished): an SO keeps them only if it regenerates them"),
    mito("mito_anoxic", Food(MB_BASE + ["co2_e", "h2_e"]), [],
         "anoxic: no O2 for the symbiont at all; H2/CO2 replenished"),
    # M. acetivorans does not grow on H2/CO2; its substrates are methanol,
    # methylamines, acetate and CO.
    mito("mito_acet_meoh", Food(MB_BASE + ["co2_e", "meoh_e", "ac_e"]), ["cpd00007_e0"],
         "M. acetivorans host: methanol and acetate replenished; O2 reaches the symbiont",
         host=IVS941),
    mito("mito_acet_co", Food(MB_BASE + ["co_e"]), ["cpd00007_e0"],
         "M. acetivorans host: CO as the only carbon and energy source", host=IVS941),
]

# ---------------------------------------------- Chlamydomonas + Synechocystis
CR_BASE = ["h2o_e", "h_e", "pi_e", "so4_e", "mg2_e", "na1_e", "fe2_e", "fe3_e"]
SY_BASE = ["h2o_e", "h_e", "pi_e", "so4_e", "mg2_e", "na1_e", "fe2_e", "fe3_e", "k_e",
           "ca2_e", "mn2_e", "zn2_e", "cu2_e", "cobalt2_e", "mobd_e", "ni2_e"]
SY_PHOTO = SY_BASE + ["co2_e", "no3_e", "o2_e", "photon_e"]


def chloro(name, host_food: Food, direct: list, notes: str) -> Case:
    return Case(name=name, mode="engulfed",
                host_path=os.path.join(BIGG, "bigg_iRC1080.txt"),
                symb_path=os.path.join(BIGG, "bigg_iJN678.txt"),
                host_delete_compartments=("_h", "_u"),
                host_food=host_food, symb_food=Food(SY_PHOTO),
                symb_direct_food=direct, counterpart=bigg_counterpart, notes=notes)


CHLORO_CASES = [
    chloro("chloro_mixo", Food(CR_BASE + ["co2_e", "o2_e", "nh4_e", "no3_e", "ac_e"]), ["photon_e"],
           "mixotrophic: acetate and inorganic nutrients replenished, light reaches the symbiont"),
    chloro("chloro_photo", Food(CR_BASE + ["co2_e", "o2_e", "nh4_e", "no3_e"]), ["photon_e"],
           "photoautotrophic: no organic carbon; light reaches the symbiont"),
    chloro("chloro_photo_N_pulse", Food(CR_BASE + ["co2_e", "o2_e"], ["nh4_e", "no3_e"]), ["photon_e"],
           "photoautotrophic, nitrogen only as an initial pulse (non-replenished)"),
]

CASES = {c.name: c for c in [TOY, MITO_ECOLI] + MITO_CASES + CHLORO_CASES}

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lp = "--lp" in sys.argv
    if not args:
        for c in CASES.values():
            print(f"{c.name:<22} {c.mode:<9} {c.notes}")
        sys.exit(0)
    names = list(CASES) if args == ["all"] else args
    for n in names:
        run_case(CASES[n], os.path.join(PROJ, "outputs", "irreducibles", n), lp=lp)
