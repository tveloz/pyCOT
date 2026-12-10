"""
centler_analysis.py -- numbers and table of main.tex, Section "Comparison
with the constructive algorithm".

Reads benchmarks/centler_validate.csv (centler_validate.py) and
benchmarks/ecoli_genome_check.csv (ecoli_genome_check.py), and recomputes on
central_ecoli (the "Central E. coli" network of Centler et al. 2008, Table 1)
the organizations from Step 1 of the reimplementation with a linear program
for self-maintenance, to compare with the 4 organizations (1 connected) they
report.

Writes centler_numbers.tex (macros \\nCent...) and tab_centler.tex in the
paper folder.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
PROJ = os.path.dirname(PAPER)
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
sys.path[:0] = [HERE, PAPER, PROJ, os.path.join(REPO, "src")]

from pyCOT.io.functions import read_txt                                       # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata                # noqa: E402
from pyCOT.analysis.organizations.self_maintenance import check_self_maintenance  # noqa: E402
from centler_constructive import centler_sos, Network, connected_centler      # noqa: E402
from gen_v2.networks import discover_networks                                 # noqa: E402

NAMES = {"central_ecoli": "central metabolism~\\cite{centler2008computing}",
         "e_coli_core": "e\\_coli\\_core", "iAF1260": "iAF1260", "iML1515": "iML1515"}


def table1_check():
    G = {n: p for n, p, _ in discover_networks(1, 10**7)}
    obj = read_txt(G["central_ecoli"])
    rn = build_rndata(obj, network_id="central_ecoli")
    N = Network(rn)
    out = centler_sos(rn, net=N)
    assert out["complete"]

    def SM(X):
        names = set(rn.bitset_to_names(X))
        return bool(check_self_maintenance([s for s in obj.species() if s.name in names], obj)[0])

    orgs = [C for C in out["sos"] if SM(C)]
    return dict(species=rn.n_species, reactions=rn.n_reactions, closed_ssm=len(out["sos"]),
                orgs=len(orgs), orgs_conn=sum(connected_centler(N, C) for C in orgs))


def fmt_t(sec, complete, budget=300):
    if complete not in (True, "True"):
        return f"$>{budget}$\\,s"
    s = float(sec)
    if s < 0.1:
        return f"{1000 * s:.0f}\\,ms" if s >= 0.001 else "$<1$\\,ms"
    return f"{s:.1f}\\,s" if s < 100 else f"{s:.0f}\\,s"


def fmt_n(n):
    return "--" if n in (None, "", "None") else f"{int(n):,}".replace(",", "{,}")


def main():
    macros = {}
    V = list(csv.DictReader(open(os.path.join(HERE, "centler_validate.csv"), encoding="utf-8")))
    keys = ("full_ok", "conn_ok", "via_ok")
    checked = [r for r in V if all(r[k] == "True" for k in keys)]
    bad = [r for r in V if any(r[k] == "False" for k in keys)]
    macros["nCentValNets"] = len(V)
    macros["nCentValAll"] = len(checked)
    macros["nCentValBad"] = len(bad)
    t1 = table1_check()
    macros.update(nCentTabSp=t1["species"], nCentTabRxn=t1["reactions"], nCentTabSSM=t1["closed_ssm"],
                  nCentTabOrgs=t1["orgs"], nCentTabOrgsConn=t1["orgs_conn"])
    E = {r["network"]: r for r in csv.DictReader(open(os.path.join(HERE, "ecoli_genome_check.csv"),
                                                          encoding="utf-8"))}
    rows = []
    for name, label in NAMES.items():
        r = E[name]
        rows.append(" & ".join([
            label, fmt_n(r["n_reactions"]),
            fmt_n(int(r["n_live"]) - (int(r["n_E0"]) > 0)),          # n_live of the paper: E_empty excluded
            fmt_t(r["t_ours"], r["ours_complete"]), fmt_n(r["n_irr"]),
            fmt_t(r["t_centler_init"], r["centler_init_complete"]),
            fmt_n(r["n_centler_init"]) if r["centler_init_complete"] == "True" else "--",
            fmt_t(r["t_centler"], r["centler_complete"]),
            fmt_n(r["n_centler_basis"]) if r["centler_complete"] == "True" else "--"]) + "\\\\")
    with open(os.path.join(PAPER, "tab_centler.tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{@{}lrrrrrrrr@{}}\n\\toprule\n"
                " & & & \\multicolumn{2}{c}{irreducibles} & \\multicolumn{2}{c}{connected, "
                "\\cite{centler2008computing}} & \\multicolumn{2}{c}{basis, \\cite{centler2008computing}}\\\\\n"
                "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}\n"
                "network & reactions & live ERCs & time & number & time & number & time & number\\\\\n"
                "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
    ec = E["e_coli_core"]
    macros.update(nCentCoreBasis=fmt_n(ec["n_centler_basis"]), nCentCoreInit=fmt_n(ec["n_centler_init"]),
                  nCentCoreIrr=fmt_n(ec["n_irr"]),
                  nCentCoreTInit=f"{float(ec['t_centler_init']):.1f}",
                  nCentCoreTBasis=f"{float(ec['t_centler']):.0f}",
                  nCentCoreTOurs=f"{1000 * float(ec['t_ours']):.0f}")
    big = [E[n] for n in ("iAF1260", "iML1515")]
    macros["nCentBigTOursMax"] = f"{max(float(r['t_ours']) for r in big):.0f}"
    macros["nCentBigTSearchMax"] = f"{max(float(r['t_search']) for r in big):.1f}"
    macros["nCentBigRxnMax"] = fmt_n(max(int(r["n_reactions"]) for r in big))
    with open(os.path.join(PAPER, "centler_numbers.tex"), "w", encoding="utf-8") as f:
        f.write("% generated by benchmarks/centler_analysis.py\n")
        for k, v in macros.items():
            f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
    print(macros)


if __name__ == "__main__":
    main()
