"""
summarize.py -- tables from outputs/records/*.json, outputs/fba_check.jsonl
and outputs/blocked/*.json.

Writes outputs/summary.csv (one row per model x medium) and prints the
comparisons used in the report.
"""
import csv
import glob
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_sweep import K12, STRAINS, SHIGELLA, OUTGROUPS   # noqa: E402

GROUP = {**{m: "K-12" for m in K12}, **{m: "E. coli strain" for m in STRAINS},
         **{m: "Shigella" for m in SHIGELLA}, **{m: "outgroup" for m in OUTGROUPS}}
# pathotype of the strain models, assigned from the strain behind each model id;
# TO VERIFY against Monk et al. 2013 (PNAS 110:20338), Table S1, before citing
PATHO = {
    "iAPECO1_1312": "ExPEC (APEC)", "iECOK1_1307": "ExPEC", "iECS88_1305": "ExPEC (NMEC)",
    "iUTI89_1310": "ExPEC (UPEC)", "ic_1306": "ExPEC (UPEC)", "iECABU_c1320": "ExPEC (UPEC)",
    "iECUMN_1333": "ExPEC (UPEC)", "iECP_1309": "ExPEC (UPEC)", "iECED1_1282": "commensal",
    "iECIAI39_1322": "ExPEC (UPEC)", "iLF82_1304": "AIEC", "iNRG857_1313": "AIEC",
    "iE2348C_1286": "EPEC", "iECO103_1326": "EHEC", "iECO111_1330": "EHEC", "iECO26_1355": "EHEC",
    "iECH74115_1262": "EHEC", "iECs_1301": "EHEC", "iZ_1308": "EHEC", "iECSP_1301": "EHEC",
    "iG2583_1286": "EAEC/EHEC (O104:H4)", "iEC55989_1330": "EAEC", "iEC042_1314": "EAEC",
    "iETEC_1333": "ETEC", "iEcE24377_1341": "ETEC", "iUMNK88_1353": "ETEC",
    "iECSE_1348": "commensal", "iEcSMS35_1347": "commensal", "iECIAI1_1343": "commensal",
    "iEcHS_1320": "commensal", "iECSF_1327": "commensal", "iEcolC_1368": "lab (C)",
    "iB21_1397": "lab (B)", "iECB_1328": "lab (B)", "iECBD_1354": "lab (B)",
    "iECD_1391": "lab (B)", "iEC1356_Bl21DE3": "lab (B)", "iWFL_1372": "lab (W)",
    "iECW_1372": "lab (W)", "iEC1364_W": "lab (W)", "iBWG_1329": "lab (K-12)",
    "iECDH10B_1368": "lab (K-12)", "iEcDH1_1363": "lab (K-12)", "iECDH1ME8569_1439": "lab (K-12)",
    "iEC1372_W3110": "lab (K-12)", "iEC1368_DH5a": "lab (K-12)", "iY75_1357": "unknown", "iUMN146_1321": "AIEC",
    "iEKO11_1354": "lab (W)", "iECNA114_1301": "ExPEC (UPEC)", "iEC1344_C": "lab (C)",
    "iEC1349_Crooks": "lab (C)",
}


def load():
    recs = {}
    for p in glob.glob(os.path.join(HERE, "outputs", "records", "*.json")):
        r = json.load(open(p))
        recs[(r["model"], r["medium"])] = r
    lp = {}
    fp = os.path.join(HERE, "outputs", "fba_check.jsonl")
    if os.path.exists(fp):
        for line in open(fp):
            x = json.loads(line)
            lp[(x["model"], x["medium"])] = x["lp_growth"]
    blocked = {}
    for p in glob.glob(os.path.join(HERE, "outputs", "blocked", "*.json")):
        m = os.path.basename(p)[:-5]
        for med, v in json.load(open(p)).items():
            blocked[(m, med)] = v["blocked"]
    return recs, lp, blocked


def row(r, lp):
    s, g = r["stats"], r["greatest"]
    labels = sorted({l for c in g.get("circuits", []) if c["self_maintaining"] for l in c["labels"]})
    rc = g.get("role_counts", {})
    return {
        "model": r["model"], "group": GROUP.get(r["model"], ""), "pathotype": PATHO.get(r["model"], ""),
        "medium": r["medium"], "species": s["n_species"], "reactions": s["n_reactions"],
        "ercs": s["n_ercs"], "live_ercs": s["n_live"], "F_minimal_SOs": s["n_F"], "irreducible": s["n_irr"],
        "elementary": s["n_elem"], "inflow_closure": r["n_inflow_closure"], "xmax": r["n_xmax"],
        "xmax_failing_circuits": r["xmax"]["n_failing_circuits"],
        "xmax_failing_species": r["xmax"]["failing_species"],
        "O_size": g.get("size", 0), "O_reactions": g.get("n_RX", 0), "O_F": g.get("F", 0),
        "O_F_not_inflow": g.get("F_not_inflow", 0), "O_circuits": g.get("n_circuits", 0),
        "O_components": len(g.get("components", [])),
        "grows_COT": g.get("grows"), "grows_LP": lp.get((r["model"], r["medium"])),
        "bio_medium": rc.get("medium"), "bio_autocatalytic": rc.get("autocatalytic"),
        "bio_carrier": rc.get("carrier"), "bio_absent": rc.get("absent"),
        "carrier_labels": ";".join(labels),
        "biomass_absent": ";".join(sorted(k for k, v in g.get("biomass_roles", {}).items() if v == "absent")),
    }


def main():
    recs, lp, blocked = load()
    rows = [row(r, lp) for r in recs.values()]
    order = {m: i for i, m in enumerate(K12 + STRAINS + SHIGELLA + OUTGROUPS)}
    rows.sort(key=lambda x: (x["medium"], order.get(x["model"], 999)))
    out = os.path.join(HERE, "outputs", "summary.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, len(rows), "rows")

    # COT growth vs LP growth
    both = [x for x in rows if x["grows_LP"] is not None and x["grows_COT"] is not None]
    agree = sum(bool(x["grows_COT"]) == bool(x["grows_LP"]) for x in both)
    print(f"\ngrowth: COT (biomass in the largest organization) vs LP feasibility: {agree}/{len(both)} agree")
    for x in both:
        if bool(x["grows_COT"]) != bool(x["grows_LP"]):
            print("  differ:", x["model"], x["medium"], x["grows_COT"], x["grows_LP"])

    # per medium, per group
    for med in ("glc_aer", "glc_anaer", "rich_aer"):
        print(f"\n== {med}")
        by = defaultdict(list)
        for x in rows:
            if x["medium"] == med:
                by[x["group"]].append(x)
        for grp, xs in by.items():
            gr = sum(bool(x["grows_COT"]) for x in xs)
            mean = lambda k: sum(x[k] for x in xs) / len(xs)
            print(f"  {grp:15} n={len(xs):2} grow {gr:2} | live {mean('live_ercs'):6.0f} Irr {mean('irreducible'):5.0f} "
                  f"elem {mean('elementary'):4.0f} | O* {mean('O_size'):6.0f} F {mean('O_F'):6.0f} "
                  f"circuits {mean('O_circuits'):4.1f}")
        lab = Counter()
        for x in rows:
            if x["medium"] == med:
                lab.update(x["carrier_labels"].split(";"))
        print("  carrier labels in O* (number of models):", dict(lab.most_common()))
        for x in rows:
            if x["medium"] == med and not x["grows_COT"]:
                print(f"  no growth: {x['model']:18} {x['pathotype'] or x['group']:14} "
                      f"absent from O*: {x['biomass_absent']}  LP-blocked: {blocked.get((x['model'], med), '?')}")


if __name__ == "__main__":
    main()
