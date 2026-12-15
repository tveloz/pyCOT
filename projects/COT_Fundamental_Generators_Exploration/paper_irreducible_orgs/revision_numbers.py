"""
revision_numbers.py -- numbers, tables and the topology figure of the
restructured paper (organizations reported throughout, BioModels-only
correctness corpus, comparison with the constructive algorithm, topology of
the genome-scale networks). Reads:
  benchmarks/org_corpus.csv        (benchmarks/org_corpus.py)
  benchmarks/centler_validate.csv  (benchmarks/centler_validate.py)
  benchmarks/compare_centler.csv, compare_centler_stages.csv (compare_centler.py)
  benchmarks/org_centler.csv       (benchmarks/org_centler.py)
  benchmarks/org_scaling.csv       (benchmarks/org_scaling.py)
  scaling_results.csv              (corpus_scaling.py)
Writes revision_numbers.tex, tab_correct.tex, tab_centler_stages.tex,
tab_centler.tex, tab_scaling.tex, figures/topology_A3.png and topology_B3.png
(two variants of the same figure).
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "benchmarks")
M = {}


def fi(x):
    return f"{int(round(x)):,}".replace(",", "{,}")


def ff(x, d=2):
    return f"{x:.{d}f}"


def fs(t):
    """seconds -> text"""
    if t is None or (isinstance(t, float) and np.isnan(t)):
        return "--"
    if t < 1:
        return f"{t * 1000:.1f}\\,ms" if t < 0.01 else f"{t * 1000:.0f}\\,ms"
    return f"{t:.1f}\\,s"


# ---------------------------------------------------------------- correctness
# corpus (i): BioModels networks with at most 80 reactions; networks with
# fewer than MIN_RXN reactions are discarded (user decision, 2026-12-12);
# BIOMD0000000725 (232,001 semi-organizations) is reported apart.
MIN_RXN = 5
BIG = "BIOMD0000000725"
bf = pd.read_csv(os.path.join(HERE, "bruteforce_results.csv"))
bf = bf[bf.source == "biomodels"]
bfk = bf[bf.n_reactions >= MIN_RXN]
bok = bfk[bfk.status == "ok"]
d = pd.read_csv(os.path.join(B, "org_corpus.csv"))
d = d[d.n_reactions >= MIN_RXN].copy()
# BIOMD0000000725: its semi-organizations are too many for org_corpus.py (SO_CAP); their linear
# programs come from org_725.py, or from correct_unbounded.py once that run has been merged
b725 = os.path.join(B, "org_725.csv")
big2 = pd.read_csv(b725).iloc[0] if os.path.exists(b725) else None
if big2 is not None and d.loc[d.network == BIG, "n_sos_org"].isna().all():
    i = d.index[d.network == BIG]
    assert (d.loc[i, "n_conn_bf"] == big2.n_sos).all() and (d.loc[i, "n_irr"] == big2.n_irr).all()
    d.loc[i, ["n_sos", "n_sos_org", "n_red", "n_red_org", "t_lp_sos"]] = \
        [big2.n_sos, big2.n_sos_org, big2.n_red, big2.n_red_org, big2.t_lp_sos]
    d.loc[i, "sos_complete"] = True
    # |Sos| checked by corpus_bruteforce.py (joins of members of F, flag "conn") instead of org_corpus.py
    d.loc[i, "sos_ok"] = bool((bok.loc[bok.network == BIG, "conn"].astype(str) == "True").all())
assert not d.n_sos_org.isna().any(), "organization status missing for some network"
tmo = bfk[bfk.status == "bf_timeout"]
M.update(nCorAll=fi(len(bf)), nCorMinRxn=fi(MIN_RXN), nCorSmall=fi((bf.n_reactions < MIN_RXN).sum()),
         nCorKept=fi(len(bfk)), nCorNets=fi(len(bok)), nCorTimeout=fi(len(tmo)),
         nCorTimeoutMinRxn=fi(tmo.n_reactions.min()) if len(tmo) else "--",
         nCorMaxRxn=fi(bok.n_reactions.max()), nCorNoSO=fi((bok.n_conn == 0).sum()),
         nCorIrrChecked=fi((bok.irr == True).sum()),                                   # noqa: E712
         nCorRest=fi(len(d)),
         nCorJ=fi(d.n_J_bf.sum()), nCorSO=fi(d.n_conn_bf.sum()), nCorIrr=fi(d.n_irr.sum()),
         nCorElem=fi(d.n_elem.sum()), nCorIrrOrg=fi(d.n_irr_org.sum()), nCorElemOrg=fi(d.n_elem_org.sum()),
         nCorSOOrg=fi(d.n_sos_org.sum()), nCorRed=fi(d.n_red.sum()), nCorRedOrg=fi(d.n_red_org.sum()),
         nCorSOok="all" if bool(d.sos_ok.astype(str).eq("True").all()) else "NOT ALL",
         nCorTPipe=ff(d.t_pipeline.sum(), 2), nCorTLPIrr=ff(d.t_lp_irr.sum(), 1), nCorTLPSO=ff(d.t_lp_sos.sum(), 0),
         nCorIrrGtElem=fi((d.n_irr > d.n_elem).sum()), nCorBig=BIG)
# brute force without budget (correct_unbounded.py): the networks it was run on and its longest time
ub = bok[bok.bf_seconds > 60]
M.update(nCorUnbN=fi(len(ub)), nCorUnbMaxT=ff(ub.bf_seconds.max() / 60, 0) if len(ub) else "--")
big = d[d.network == BIG].iloc[0]
M.update(nBigRxn=fi(big.n_reactions), nBigJ=fi(big.n_J_bf), nBigSO=fi(big.n_conn_bf),
         nBigIrr=fi(big.n_irr), nBigIrrOrg=fi(big.n_irr_org), nBigSOOrg=fi(big.n_sos_org),
         nBigRedOrg=fi(big.n_red_org), nBigTLPSO=ff(big.t_lp_sos / 60, 0),
         nBigLPPer=ff(1000 * big.t_lp_sos / big.n_conn_bf, 1))
v = pd.read_csv(os.path.join(B, "centler_validate.csv"))
v = v[(v.source == "biomodels") & (v.n_reactions >= MIN_RXN)]
M.update(nValNets=fi(len(v)), nValFull=fi((v.full_ok == True).sum()),           # noqa: E712
         nValConn=fi((v.conn_ok == True).sum()),                                   # noqa: E712
         nValBad=fi(((v.full_ok == False) | (v.conn_ok == False)).sum()))          # noqa: E712

bins = pd.cut(d.n_reactions, [MIN_RXN - 1, 20, 40, 60, 80],
              labels=[f"{MIN_RXN}--20", "21--40", "41--60", "61--80"])


def mmm(x):
    """mean (min--max) of a column over the networks of a bin"""
    m = x.mean()
    ms = fi(m) if m >= 100 else f"{m:.1f}"
    return f"{ms} ({fi(x.min())}--{fi(x.max())})"


with open(os.path.join(HERE, "tab_correct.tex"), "w") as f:
    f.write("% generated by revision_numbers.py -- do not edit\n")
    f.write("\\begin{tabular}{@{}lrrrrrrrrr@{}}\n\\toprule\n"
            " & & & \\multicolumn{2}{c}{semi-organizations} & \\multicolumn{2}{c}{irreducible} & "
            "\\multicolumn{3}{c}{total time}\\\\\n"
            "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-10}\n"
            "reactions & networks & joins & all & organizations & all & organizations & algorithm & "
            "LP $\\Irr$ & LP $\\Sos$\\\\\n\\midrule\n")
    for lab, g in list(d.groupby(bins, observed=True)) + [("all", d)]:
        if lab == "all":
            f.write("\\midrule\n")
        f.write(f"{lab} & {fi(len(g))} & {mmm(g.n_J_bf)} & {mmm(g.n_conn_bf)} & "
                f"{mmm(g.n_sos_org)} & {mmm(g.n_irr)} & {mmm(g.n_irr_org)} & "
                f"{fs(g.t_pipeline.sum())} & {fs(g.t_lp_irr.sum())} & {fs(g.t_lp_sos.sum())}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

# ------------------------------------------------------- staged comparison
st = pd.read_csv(os.path.join(B, "compare_centler_stages.csv"))
cc = pd.read_csv(os.path.join(B, "compare_centler.csv"))
oc = pd.read_csv(os.path.join(B, "org_centler.csv")) if os.path.exists(os.path.join(B, "org_centler.csv")) else None
tru = lambda x: x.astype(str) == "True"
for _, r in st.iterrows():
    k = ["Zero", "One", "Two", "Three", "Four", "Five", "Six"][int(r.stage)]
    M[f"nSt{k}N"] = fi(r.n_sample)
    M[f"nSt{k}Pop"] = fi(r.n_networks)
    M[f"nSt{k}Dec"] = fi(r.decided)
    M[f"nSt{k}Ours"] = fi(r.wins_ours)
    M[f"nSt{k}Their"] = fi(r.wins_centler)
    M[f"nSt{k}P"] = f"{r.p_sign:.2g}".replace("e-0", "\\times10^{-") + ("}" if "e-0" in f"{r.p_sign:.2g}" else "")
    M[f"nSt{k}Ratio"] = ff(r.median_ratio, 0) if abs(r.median_ratio) != float("inf") else "$\\infty$"
    M[f"nSt{k}Lo"], M[f"nSt{k}Hi"] = fi(r.lo), fi(r.hi)
    M[f"nSt{k}Clear"] = "yes" if str(r.clear) == "True" else "no"
    sr = cc[cc.stage == r.stage]
    M[f"nSt{k}OursMax"] = fs(sr.t_ours.astype(float).max()) if len(sr) else "--"
    M[f"nSt{k}TheirDone"] = fi(tru(sr.centler_best_complete).sum()) if len(sr) else "0"
s1 = cc[cc.stage == 1]
M.update(nStOneDirectDone=fi(tru(s1.direct_complete).sum()), nStOneBasisDone=fi(tru(s1.centler_complete).sum()),
         nStOneBestDone=fi(tru(s1.centler_best_complete).sum()),
         nStOneBestDirect=fi((tru(s1.centler_best_complete) & (s1.centler_best_route == "direct")).sum()),
         nStOneBestBasis=fi((tru(s1.centler_best_complete) & (s1.centler_best_route == "basis")).sum()))
eg = pd.read_csv(os.path.join(B, "ecoli_genome_check.csv"))
# Centler times (both procedures) from compare_centler.csv / ecoli_genome_check.csv; the
# organizations among the connected semi-organizations from org_centler.csv (not affected by the
# timing of the procedures)
ctimes = pd.concat([cc, eg[~eg.network.isin(cc.network)]])[
    ["network", "stage", "n_reactions", "t_ours", "n_irr", "centler_complete", "t_centler", "direct_complete",
     "t_direct", "n_direct", "n_centler_init_reactive", "centler_best_complete", "t_centler_best",
     "centler_best_route"]].rename(columns={"t_ours": "t_cmp", "n_irr": "n_irr_cmp"})
ctimes["stage"] = ctimes.stage.fillna(-1).astype(int)       # -1: ecoli_genome_check.csv
osc = pd.read_csv(os.path.join(B, "org_scaling.csv"))[["network", "n_irr", "n_irr_org", "t_lp_irr"]]
if oc is not None:
    with open(os.path.join(HERE, "tab_centler_stages.tex"), "w") as f:
        f.write("% generated by revision_numbers.py -- do not edit\n")
        f.write("\\begin{tabular}{@{}lrrrrrrrrr@{}}\n\\toprule\n"
                " & & \\multicolumn{3}{c}{irreducibles (this work)} & \\multicolumn{2}{c}{direct~\\cite{centler2008computing}}"
                " & \\multicolumn{3}{c}{basis~\\cite{centler2008computing}}\\\\\n"
                "\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-10}\n"
                "network & reactions & number & organizations (LP) & time & semi-org. & time & connected & "
                "organizations (LP) & time\\\\\n\\midrule\n")
        # stage 1 (corpus (ii)), then the larger networks of the staged comparison and the genome-scale
        # reconstructions of E. coli; times without LPs, as in the comparison
        sel = ctimes[(ctimes.stage >= 1) | (ctimes.stage == -1)]
        org = pd.concat([oc[["network", "n_irr", "n_irr_org", "t_lp_irr", "n_init_org", "lp_init_complete",
                             "t_lp_init"]], osc[~osc.network.isin(oc.network)]])
        allr = sel.merge(org, on="network", how="left")
        assert (allr.n_irr.isna() | (allr.n_irr == allr.n_irr_cmp)).all()
        first, rest = allr[allr.stage == 1].sort_values("n_reactions"), allr[allr.stage != 1].sort_values("n_reactions")
        for i, (_, r) in enumerate(pd.concat([first, rest]).iterrows()):
            if i == len(first) and len(rest):
                f.write("\\midrule\n")
            dd, bd = str(r.direct_complete) == "True", str(r.centler_complete) == "True"
            best = r.centler_best_route if str(r.centler_best_complete) == "True" else None
            bf = lambda s, route: f"\\textbf{{{s}}}" if best == route else s
            orgc = (fi(r.n_init_org) + ("" if r.lp_init_complete in (True, "True") else "$^\\dagger$")
                    + f" ({fs(r.t_lp_init)})" if bd and not pd.isna(r.n_init_org) else "--")
            orgo = f"{fi(r.n_irr_org)} ({fs(r.t_lp_irr)})" if not pd.isna(r.n_irr_org) else "--"
            f.write(f"{r.network.replace('BIOMD0000000', 'BIOMD').replace('_', chr(92) + '_')} & {fi(r.n_reactions)} & "
                    f"{fi(r.n_irr_cmp)} & {orgo} & {fs(float(r.t_cmp))} & "
                    f"{fi(r.n_direct) if dd else '--'} & "
                    f"{bf(fs(float(r.t_direct)), 'direct') if dd else '$>300$\\,s'} & "
                    f"{fi(r.n_centler_init_reactive) if bd else '--'} & {orgc} & "
                    f"{bf(fs(float(r.t_centler)), 'basis') if bd else '$>300$\\,s'}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    cen = ctimes[ctimes.network == "central_ecoli"].iloc[0]
    M.update(nCenDirectT=fs(float(cen.t_direct)) if str(cen.direct_complete) == "True" else "$>300$\\,s",
             nCenDirectN=fi(cen.n_direct) if str(cen.direct_complete) == "True" else "--")
    e = oc[oc.network.isin(["central_ecoli", "e_coli_core", "iAF1260", "iML1515"])]
    for _, r in e.iterrows():
        k = {"central_ecoli": "Cen", "e_coli_core": "Core", "iAF1260": "Iaf", "iML1515": "Iml"}[r.network]
        M[f"nE{k}Irr"] = fi(r.n_irr)
        M[f"nE{k}IrrOrg"] = fi(r.n_irr_org)
        M[f"nE{k}T"] = fs(r.t_ours + r.t_lp_irr)
        M[f"nE{k}TLP"] = fs(r.t_lp_irr)
for k in ("Cen", "Core", "Iaf", "Iml"):                 # placeholders until org_centler.py has run
    for suf in ("Irr", "IrrOrg", "T", "TLP"):
        M.setdefault(f"nE{k}{suf}", "\\textbf{??}")

# ----------------------------------------------------------- genome scale
sc = pd.read_csv(os.path.join(HERE, "scaling_results.csv"))
sc = sc[(sc.status == "ok") & (sc.n_live >= 128)].copy()
sc["st_seed"] = sc.states_ercwise / sc.n_live
rho = lambda a, b: sc[[a, b]].corr("spearman").iloc[0, 1]
X = np.column_stack([np.ones(len(sc)), np.log(sc.n_live)])
y = np.log(sc.states_ercwise)
r2 = lambda X: 1 - ((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2).sum() / ((y - y.mean()) ** 2).sum()
X2 = np.column_stack([X, sc.minprod_mean])
b2 = np.linalg.lstsq(X2, y, rcond=None)[0]
M.update(nTopoNets=fi(len(sc)), nTopoRhoSeedUnique=ff(rho("frac_unique_min", "st_seed")),
         nTopoRhoMinSize=ff(rho("mean_min_size", "st_seed")), nTopoRhoMinprodMax=ff(rho("minprod_max", "st_seed")),
         nTopoRhoDepthTime=ff(rho("live_levels", "t_ercwise")),
         nTopoRtwoLive=ff(r2(X)), nTopoRtwoBoth=ff(r2(X2)), nTopoCoefMinprod=ff(b2[2]),
         nTopoSeedUniqueMed=ff(100 * sc.frac_unique_min.median(), 0), nTopoMinprodMed=ff(sc.minprod_mean.median()),
         nTopoLevelsMed=fi(sc.live_levels.median()))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
# single-hue sequential map (light -> dark), truncated so the lightest points stay visible
cmap = LinearSegmentedColormap.from_list("blues", plt.cm.Blues(np.linspace(0.35, 1.0, 256)))
# per-species classes of live minimal producers (benchmarks/minprod_classes.py);
# frac_unique_min of scaling_results.csv is the fraction of SEEDS E with |Min(E)| = 1
sp = sc.merge(pd.read_csv(os.path.join(B, "minprod_classes.csv"))[["network", "n_req", "n1", "n2", "n3plus"]],
              on="network")
for k, c in (("f1", "n1"), ("f2", "n2"), ("f3", "n3plus")):
    sp[k] = sp[c] / sp.n_req
rsp = lambda a: sp[[a, "st_seed"]].corr("spearman").iloc[0, 1]
M.update(nTopoSpNets=fi(len(sp)), nTopoUniqueMed=ff(100 * sp.f1.median(), 0),
         nTopoTwoMed=ff(100 * sp.f2.median(), 0), nTopoThreeMed=ff(100 * sp.f3.median(), 0),
         nTopoUniqueMin=ff(100 * sp.f1.min(), 0), nTopoUniqueMax=ff(100 * sp.f1.max(), 0),
         nTopoUniqueQone=ff(100 * sp.f1.quantile(0.25), 0), nTopoUniqueQthree=ff(100 * sp.f1.quantile(0.75), 0),
         nTopoDomin=fi(((sp.f1 > sp.f2) & (sp.f2 >= sp.f3)).sum()),
         nTopoOneMax=fi(((sp.f1 > sp.f2) & (sp.f1 > sp.f3)).sum()), nTopoOneHalf=fi((sp.f1 > 0.5).sum()),
         nTopoRhoUnique=ff(rsp("f1")), nTopoRhoTwo=ff(rsp("f2")), nTopoRhoThree=ff(rsp("f3")))
col = np.log10(sp.n_live)
kw = dict(c=col, cmap=cmap, vmin=col.min(), vmax=col.max(), edgecolors="white", linewidths=0.5)
CLS = [("f1", "o", 26, "one"), ("f2", "s", 24, "two"), ("f3", "^", 32, "three or more")]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 9})
# option A: three panels on a common x range
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.7), sharey=True, sharex=True)
for ax, (k, m, s, lab) in zip(axs, CLS):
    s_ = ax.scatter(sp[k], sp.st_seed, marker=m, s=s, **kw)
    ax.set_title(lab, fontsize=9)
    ax.set_xlim(0, 1)
    ax.set_yscale("log")
    ax.grid(True, which="major", color="0.9", linewidth=0.6)
    ax.set_axisbelow(True)
axs[1].set_xlabel("fraction of required species with the given number of live minimal producers")
axs[0].set_ylabel("states per seed")
cb = fig.colorbar(s_, ax=axs, pad=0.02)
cb.set_label("log$_{10}$ live ERCs")
fig.savefig(os.path.join(HERE, "figures", "topology_A3.png"), dpi=200, bbox_inches="tight")
plt.close(fig)
# option B: one panel, full range, three markers
fig, ax = plt.subplots(figsize=(5.4, 3.2))
for k, m, s, lab in CLS:
    s_ = ax.scatter(sp[k], sp.st_seed, marker=m, s=s, **kw)
ax.set_xlim(0, 1)
ax.set_yscale("log")
ax.set_xlabel("fraction of required species")
ax.set_ylabel("states per seed")
ax.grid(True, which="major", color="0.9", linewidth=0.6)
ax.set_axisbelow(True)
from matplotlib.lines import Line2D
hs = [Line2D([], [], marker=m, linestyle="", markerfacecolor="0.35", markeredgecolor="white", markersize=z)
      for (_, m, _, _), z in zip(CLS, (6, 5.5, 7))]
ax.legend(hs, [lab for *_, lab in CLS], loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False,
          fontsize=8, ncol=3, title="live minimal producers", title_fontsize=8)
cb = fig.colorbar(s_, ax=ax, pad=0.02)
cb.set_label("log$_{10}$ live ERCs")
fig.savefig(os.path.join(HERE, "figures", "topology_B3.png"), dpi=200, bbox_inches="tight")
plt.close(fig)

osc = os.path.join(B, "org_scaling.csv")
if os.path.exists(osc):
    o = pd.read_csv(osc)
    o = o[o.status == "ok"].merge(sc[["network", "n_live"]].rename(columns={"n_live": "nl"}), on="network")
    o["t_alg"] = o.t_search + o.t_irr
    M.update(nOrgScNets=fi(len(o)), nOrgScIrr=fi(o.n_irr.sum()), nOrgScIrrOrg=fi(o.n_irr_org.sum()),
             nOrgScFracMed=ff(100 * (o.n_irr_org / o.n_irr).median(), 0),
             nOrgScLPMed=ff(o.t_lp_irr.median(), 1), nOrgScLPMax=ff(o.t_lp_irr.max(), 0),
             nOrgScLPShareMed=ff(100 * (o.t_lp_irr / (o.t_ercs + o.t_alg + o.t_lp_irr)).median(), 0),
             nOrgScLPPerIrrMed=ff(1000 * (o.t_lp_irr / o.n_irr).median(), 0))
    # one table for Section 4.5: sizes and times of the scaling run (scaling_results.csv, also used by
    # Figure 3 and the fits), organizations and linear programs of the organization run (org_scaling.csv)
    m = sc.merge(o[["network", "n_irr", "n_irr_org", "t_lp_irr"]], on="network")
    assert len(m) == len(sc) and (m.n_irr == m.n_irreducible).all(), "the two runs disagree on |Irr|"
    lb = pd.cut(m.n_live, [128, 256, 512, 1024, 2048, 10**6], right=False,
                labels=["128--255", "256--511", "512--1023", "1024--2047", "$\\geq$2048"])
    with open(os.path.join(HERE, "tab_scaling.tex"), "w") as f:
        f.write("% generated by revision_numbers.py -- do not edit\n")
        f.write("\\begin{tabular}{@{}lrrrrrrrrr@{}}\n\\toprule\n"
                " & & & \\multicolumn{2}{c}{$\\Irr$} & & & \\multicolumn{3}{c}{time (s)}\\\\\n"
                "\\cmidrule(lr){4-5}\\cmidrule(l){8-10}\n"
                "live ERCs & networks & reactions & number & organizations & $|\\Fam|$ & states & "
                "ERCs & Algorithm~\\ref{alg:search} & LP on $\\Irr$\\\\\n\\midrule\n")
        for lab, g in m.groupby(lb, observed=True):
            f.write(f"{lab} & {len(g)} & {fi(g.n_reactions.median())} & {fi(g.n_irreducible.median())} & "
                    f"{fi(g.n_irr_org.median())} & {fi(g.n_minimal_sos.median())} & {fi(g.states_ercwise.median())} & "
                    f"{ff(g.t_ercs.median(), 1)} & {g.t_ercwise.median():.2g} & {ff(g.t_lp_irr.median(), 1)}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")

tb = os.path.join(B, "two_bases_counts.csv")
if os.path.exists(tb):
    t = pd.read_csv(tb).iloc[0]
    M.update(nFigRxn=fi(t.n_reactions), nFigSets=fi(t.n_reactive), nFigIrr=fi(t.n_irr), nFigIrrOrg=fi(t.n_irr_org),
             nFigRed=fi(t.n_red), nFigRedOrg=fi(t.n_red_org), nFigConn=fi(t.n_red_conn), nFigConnOrg=fi(t.n_red_conn_org),
             nFigDisc=fi(t.n_disc), nFigDiscMax=fi(t.n_disc_max_comp), nFigMMax=fi(t.m_max),
             nFigSO=fi(t.n_irr + t.n_red_conn))
    cr = cc[cc.network == t.network].iloc[0]
    M.update(nFigBasis=fi(cr.n_centler_basis), nFigInit=fi(cr.n_centler_init),
             nFigNonReactive=fi(cr.n_centler_init - cr.n_centler_init_reactive))
td = pd.read_csv(os.path.join(B, "two_bases_detail.csv")).iloc[0]                # two_bases_detail.py
M.update(nFigMTwo=fi(td.m2), nFigMThree=fi(td.m3), nFigMFour=fi(td.m4), nFigMFive=fi(td.m5),
         nFigNewMin=fi(td.new_rx_min), nFigNewMax=fi(td.new_rx_max),
         nFigAllOrgOrg=fi(td.conn_allorg_org), nFigAllOrgNon=fi(td.conn_allorg_nonorg),
         nFigSomeNonOrg=fi(td.conn_somenon_org), nFigSomeNonNon=fi(td.conn_somenon_nonorg),
         nFigDiscTwo=fi(td.disc2), nFigDiscTwoOrg=fi(td.disc2_org),
         nFigDiscThree=fi(td.disc3), nFigDiscThreeOrg=fi(td.disc3_org))

with open(os.path.join(HERE, "revision_numbers.tex"), "w") as f:
    f.write("% generated by revision_numbers.py -- do not edit\n")
    for k, val in M.items():
        f.write(f"\\newcommand{{\\{k}}}{{{val}}}\n")
print("\n".join(f"{k} = {v}" for k, v in M.items()))
