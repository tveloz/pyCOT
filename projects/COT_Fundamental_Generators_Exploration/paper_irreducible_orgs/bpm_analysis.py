"""
bpm_analysis.py -- numbers, tables and figure of main.tex, Section
"Binary polymer networks", from scaling_bpm.csv (corpus_scaling.py bpm),
scaling_bpm_walltimeout.csv and scaling_bpm_walltimeout_indexed.csv
(bpm_walltimeout_rerun.py, plain and "indexed" mode, if present) and the stage
logs bpm_walltimeout_rerun.log and bpm_walltimeout_indexed.log.

Population: the 1,000 networks of bpm_generate.py. corpus_scaling.py bpm runs
them in increasing number of reactions, with a search budget of 1 s per
reaction for each exploration, and starts no further network after 20
consecutive networks that do not finish (status not_run). A network has one of
the statuses
  ok              both explorations finish (three timed runs each);
  search_timeout  the ERC-wise exploration exceeds its budget; the number of
                  minimal semi-organizations found by then is a lower bound
                  on |F|;
  wall            the whole computation exceeds 300 s + 3 s per reaction;
                  bpm_walltimeout_rerun.py re-runs these with one timed run
                  per exploration (and, for those that exceed the limit
                  again, with Irr computed by irreducible_sos_indexed); a
                  network whose last re-run finishes counts as finished, with
                  single-run times, and one whose last re-run is a search
                  timeout counts as a search timeout;
  not_run.
Size is n_live (live ERCs, E_0 excluded). Quantities of finished networks are
reported per bin of n_live (median, interquartile range); power laws in n_live
are fitted on all finished networks with n_live >= MIN_LIVE_FIT and on the
bin medians, and, for comparison with Section "Large networks", on those with
n_live >= 128. Completion is reported per bin of reactions and of the realised
catalysis level f (manifest.csv, f_realised: catalyst assignments per string of
length >= 3). Which networks finish is compared with structural quantities by
the area under the ROC curve and the best single threshold.

Writes: bpm_numbers.tex (\\newcommand definitions \\nBpm...), tab_bpm.tex,
        tab_bpm_completion.tex, figures/bpm_scaling.png.
Run:  python bpm_analysis.py
"""
from __future__ import annotations

import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.normpath(os.path.join(here, "..", "..", ".."))
IN_CSV = os.path.join(here, "scaling_bpm.csv")
RERUN_CSV = os.path.join(here, "scaling_bpm_walltimeout.csv")
RERUN_IDX_CSV = os.path.join(here, "scaling_bpm_walltimeout_indexed.csv")
RERUN_LOGS = {"plain": os.path.join(here, "bpm_walltimeout_rerun.log"),
              "indexed": os.path.join(here, "bpm_walltimeout_indexed.log")}
MANIFEST = os.path.join(repo, "data", "synthetic", "binary_polymer", "manifest.csv")
FIG = os.path.join(here, "figures")
MIN_LIVE_FIT = 16
LIVE_BINS = [16, 32, 64, 128, 256, 512, 1024, 10**9]
RXN_BINS = [0, 400, 800, 1200, 1600, 2400]
F_BINS = [0, 0.75, 1.0, 1.25, 10]
FEATURES = {"minprod_mean": "mean number of live minimal producers per required species",
            "f": r"realized catalysis level $\hat f$",
            "n_live": r"$n_{\mathrm{live}}$",
            "syn_degree_mean": "fundamental synergies per ERC",
            "lam": r"$\lambda$"}

C_OK = "#2a78d6"      # slot 1: finished
C_TO = "#eb6834"      # slot 2: search timeout (lower bound)
C_REF = "#52514e"
C_MET = "#1baf7a"     # slot 3: metabolic networks (Section "Large networks")
MET_CSV = os.path.join(here, "scaling_results.csv")
MET_BINS = [128, 256, 512, 1024, 2048, 10**9]
F_SEQ = ["#86b4ea", "#4a8ddb", "#2a6bbf", "#173f78"]   # sequential, one hue, light -> dark
plt.rcParams.update({"axes.edgecolor": "#8a8984", "axes.linewidth": 0.6, "xtick.color": "#52514e",
                     "ytick.color": "#52514e", "axes.grid": True, "grid.color": "#e4e3df",
                     "grid.linewidth": 0.5, "font.size": 9, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False})


def fi(x):
    return f"{int(round(x)):,}".replace(",", "{,}")


def fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    k = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    a, b = np.polyfit(np.log(x[k]), np.log(y[k]), 1)
    r2 = np.corrcoef(np.log(x[k]), np.log(y[k]))[0, 1] ** 2
    return a, np.exp(b), r2


def blabel(lo, hi):
    return f"{lo}+" if hi >= 10**9 else f"{lo}--{hi - 1}"


def binned(d, col, x="n_live", bins=LIVE_BINS):
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = d[(d[x] >= lo) & (d[x] < hi)][[x, col]].dropna()
        if s.empty:
            continue
        rows.append({"bin": blabel(lo, hi), "n": len(s), "x": float(np.exp(np.log(s[x]).mean())),
                     "median": s[col].median(), "q1": s[col].quantile(.25), "q3": s[col].quantile(.75)})
    return pd.DataFrame(rows)


def auc(v, y):
    pos, neg = v[y == 1], v[y == 0]
    return float(np.mean(pos[:, None] > neg[None, :]) + 0.5 * np.mean(pos[:, None] == neg[None, :]))


def stump(v, y):
    best = (0.0, None, None)
    for t in np.unique(v):
        for side in (1, -1):
            acc = float(np.mean(((v > t) if side == 1 else (v <= t)) == y))
            if acc > best[0]:
                best = (acc, t, side)
    return best


def load():
    d = pd.read_csv(IN_CSV)
    for c in d.columns:
        if c not in ("network", "status", "same_min"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    d["st"] = d.status.str.split().str[0].replace({"timeout": "wall"})
    d["st_rerun"] = None
    d["rerun_mode"] = None
    for path, mode in ((RERUN_CSV, "plain"), (RERUN_IDX_CSV, "indexed")):
        if not os.path.exists(path):
            continue
        r = pd.read_csv(path)
        for c in r.columns:
            if c not in ("network", "status", "same_min"):
                r[c] = pd.to_numeric(r[c], errors="coerce")
        r = r.set_index("network")
        for i in d.index[d.st == "wall"]:
            n = d.at[i, "network"]
            if n in r.index:
                for c in r.columns:
                    if c in d.columns and c not in ("status",):
                        d.at[i, c] = r.at[n, c]
                d.at[i, "st_rerun"] = r.at[n, "status"].split()[0]
                d.at[i, "rerun_mode"] = mode
    m = pd.read_csv(MANIFEST).rename(columns={"f_realised": "f"})
    d = d.merge(m[["network", "L", "lam", "f", "f_target"]], on="network", how="left")
    return d


def stage_times():
    """{(mode, network, stage): seconds} from the stage logs of bpm_walltimeout_rerun.py."""
    import re
    out, start = {}, {}
    for mode, path in RERUN_LOGS.items():
        if not os.path.exists(path):
            continue
        for line in open(path, encoding="utf-8"):
            m = re.match(r"\s+(bpm_\d+) (\w+) (start|end) (\d+)s", line)
            if not m:
                continue
            k = (mode, m[1], m[2])
            if m[3] == "start":
                start[k] = int(m[4])
            else:
                out[k] = int(m[4]) - start[k]
    return out


def main():
    os.makedirs(FIG, exist_ok=True)
    d = load()
    N = {}
    wall = d[d.st == "wall"].copy()
    d.loc[(d.st == "wall") & (d.st_rerun == "ok"), "st"] = "ok"
    d.loc[(d.st == "wall") & (d.st_rerun == "search_timeout"), "st"] = "search_timeout"
    ran = d[d.st != "not_run"]
    ok = d[d.st == "ok"].copy()
    to = d[d.st == "search_timeout"].copy()
    nr = d[d.st == "not_run"]
    N["nBpmAll"] = fi(len(d))
    N["nBpmRun"] = fi(len(ran))
    N["nBpmRunMaxRxn"] = fi(ran.n_reactions.max())
    N["nBpmNotRun"] = fi(len(nr))
    N["nBpmNotRunMinRxn"] = fi(nr.n_reactions.min()) if len(nr) else "--"
    N["nBpmOk"] = fi(len(ok))
    N["nBpmSearchTO"] = fi(len(to))
    N["nBpmWall"] = fi(len(wall))
    N["nBpmWallMinRxn"] = fi(wall.n_reactions.min())
    N["nBpmNotOk"] = fi(len(to) + len(wall))
    if wall.st_rerun.notna().any():
        ST = stage_times()
        rr = wall.st_rerun.value_counts()
        N["nBpmWallRerunOk"] = fi(rr.get("ok", 0))
        N["nBpmWallRerunSearchTO"] = fi(rr.get("search_timeout", 0))
        N["nBpmWallRerunWall"] = fi(rr.get("wall_timeout", 0))
        N["nBpmWallRerunOkPlain"] = fi(((wall.st_rerun == "ok") & (wall.rerun_mode == "plain")).sum())
        N["nBpmWallRerunOkIdx"] = fi(((wall.st_rerun == "ok") & (wall.rerun_mode == "indexed")).sum())
        N["nBpmOkMulti"] = fi(len(ok) - (wall.st_rerun == "ok").sum())
        N["nBpmSearchTOMulti"] = fi(len(to) - (wall.st_rerun == "search_timeout").sum())
        lastto = wall[wall.st_rerun == "search_timeout"].network
        tsp = [ST[("plain", n, "minimal_sos_shared")] for n in lastto if ("plain", n, "minimal_sos_shared") in ST]
        N["nBpmWallLastTOSearchMax"] = fi(max(tsp)) if tsp else "--"
        plain_ok = wall[(wall.st_rerun == "ok") & (wall.rerun_mode == "plain")].network
        ti = [ST[("plain", n, "irreducible_sos")] for n in plain_ok if ("plain", n, "irreducible_sos") in ST]
        ts = [ST[("plain", n, "minimal_sos_shared")] for n in plain_ok if ("plain", n, "minimal_sos_shared") in ST]
        if ti:
            N["nBpmIrrPlainMin"], N["nBpmIrrPlainMax"] = fi(min(ti)), fi(max(ti))
            N["nBpmIrrPlainSearchMax"] = fi(max(ts))
            fam = wall[wall.network.isin(plain_ok)].n_minimal_sos
            N["nBpmIrrPlainFamMin"], N["nBpmIrrPlainFamMax"] = fi(fam.min()), fi(fam.max())
        idx_ok = wall[(wall.st_rerun == "ok") & (wall.rerun_mode == "indexed")].network
        tx = [ST[("indexed", n, "irreducible_sos_indexed")] for n in idx_ok if ("indexed", n, "irreducible_sos_indexed") in ST]
        if tx:
            N["nBpmIrrIdxMin"], N["nBpmIrrIdxMax"] = fi(min(tx)), fi(max(tx))
            fam = wall[wall.network.isin(idx_ok)].n_minimal_sos
            N["nBpmIrrIdxFamMin"], N["nBpmIrrIdxFamMax"] = fi(fam.min()), fi(fam.max())
        # every wall network: both explorations finished within budget in the plain re-run (stage log)
        N["nBpmWallBothDone"] = fi(sum(1 for n in wall.network
                                       if ("plain", n, "minimal_sos_shared") in ST and ("plain", n, "minimal_sos_lifted") in ST))
    N["nBpmSame"] = fi((ok.same_min.astype(str) == "True").sum())
    N["nBpmFirstNotOkRxn"] = fi(ran[ran.st != "ok"].n_reactions.min())
    N["nBpmOkMaxRxn"] = fi(ok.n_reactions.max())
    N["nBpmOkMaxLive"] = fi(ok.n_live.max())
    N["nBpmOkMaxFam"] = fi(ok.n_minimal_sos.max())
    N["nBpmOkMaxTime"] = f"{max(ok.t_ercwise.max(), ok.t_hier.max()):.0f}"
    N["nBpmOkMaxPre"] = f"{(ok.t_ercs + ok.t_syn).max():.0f}"
    N["nBpmTOFoundMin"] = fi(to.found_ercwise.min())
    N["nBpmTOFoundMed"] = fi(to.found_ercwise.median())
    N["nBpmTOFoundMax"] = fi(to.found_ercwise.max())
    N["nBpmTOLiveMin"] = fi(to.n_live.min())
    N["nBpmTOOverMaxFam"] = fi((to.found_ercwise > ok.n_minimal_sos.max()).sum())
    N["nBpmIrrOverFam"] = f"{(ok.n_irreducible / ok.n_minimal_sos).median():.2f}"
    N["nBpmIrrOverFamMin"] = f"{(ok.n_irreducible / ok.n_minimal_sos).min():.2f}"
    N["nBpmLevelsMax"] = fi(ok.live_levels.max())
    N["nBpmDepthMax"] = fi(ran.hier_depth.max())
    N["nBpmLiftedMax"] = f"{100 * ok.lifted_frac.max():.1f}\\%"
    N["nBpmLevelsMedian"] = f"{ok.live_levels.median():.0f}"
    N["nBpmLiftedMedian"] = f"{100 * ok.lifted_frac.median():.1f}\\%"
    N["nBpmLevelsTwoOrLess"] = fi((ok.live_levels <= 2).sum())
    N["nBpmLiftedOverTen"] = fi((ok.lifted_frac > 0.1).sum())
    N["nBpmLiftedOverTenMaxRxn"] = fi(ok[ok.lifted_frac > 0.1].n_reactions.max())

    # ---- output sensitivity: states and time against |F|
    big = ok[ok.n_minimal_sos >= 100]
    a, _, r2 = fit(big.n_minimal_sos, big.states_ercwise)
    N["nBpmFitStFam"], N["nBpmFitStFamR"] = f"{a:.2f}", f"{r2:.2f}"
    a, _, r2 = fit(big.n_minimal_sos, big.t_ercwise / big.states_ercwise)
    N["nBpmFitTpsFam"], N["nBpmFitTpsFamR"] = f"{a:.2f}", f"{r2:.2f}"
    a, _, r2 = fit(big.n_minimal_sos, big.t_ercwise)
    N["nBpmFitTFam"], N["nBpmFitTFamR"] = f"{a:.2f}", f"{r2:.2f}"
    N["nBpmStPerFamOk"] = f"{(ok.states_ercwise / ok.n_minimal_sos).median():.2f}"
    N["nBpmStPerFamTO"] = f"{(to.states_ercwise / to.found_ercwise).median():.2f}"

    # ---- power laws in n_live
    o = ok[ok.n_live >= MIN_LIVE_FIT]
    o128 = ok[ok.n_live >= 128]
    N["nBpmFitNets"] = fi(len(o))
    N["nBpmFitNetsBig"] = fi(len(o128))
    for col, key in (("n_irreducible", "Irr"), ("n_minimal_sos", "Gens"), ("n_elementary", "Elem"),
                     ("states_ercwise", "StErc"), ("t_ercwise", "TErc"), ("t_hier", "THier")):
        N[f"nBpmFit{key}All"] = f"{fit(o.n_live, o[col])[0]:.2f}"
        b = binned(o, col)
        N[f"nBpmFit{key}Bins"] = f"{fit(b.x, b['median'])[0]:.2f}"
        N[f"nBpmFit{key}Big"] = f"{fit(o128.n_live, o128[col])[0]:.2f}"

    # lower bound on |F| over all networks that ran with features: |F| for finished
    # networks, the number found before the budget ran out for search timeouts
    lb = pd.concat([ok[["n_live", "n_minimal_sos"]].rename(columns={"n_minimal_sos": "fam_lb"}),
                    to[["n_live", "found_ercwise"]].rename(columns={"found_ercwise": "fam_lb"})])
    lb = lb[lb.n_live >= MIN_LIVE_FIT]
    blb = binned(lb, "fam_lb")
    N["nBpmFitGensLBBins"] = f"{fit(blb.x, blb['median'])[0]:.2f}"
    N["nBpmLBTopBin"] = fi(blb["median"].iloc[-1])
    N["nBpmOkTopBin"] = fi(binned(o, "n_minimal_sos")["median"].iloc[-1])

    # ---- the two explorations
    rt = o.t_hier / o.t_ercwise
    rs = o.states_hier / o.states_ercwise
    N["nBpmRatioMedian"] = f"{rt.median():.2f}"
    N["nBpmRatioQone"], N["nBpmRatioQthree"] = f"{rt.quantile(.25):.2f}", f"{rt.quantile(.75):.2f}"
    N["nBpmHierSlower"] = fi((rt > 1).sum())
    N["nBpmStRatioMedian"] = f"{rs.median():.2f}"
    N["nBpmStRatioMax"] = f"{rs.max():.2f}"

    # ---- which networks finish: networks with more than RXN_SPLIT reactions that ran with features
    RXN_SPLIT = 600
    x = pd.concat([ok.assign(y=0), to.assign(y=1)])
    x = x[x.n_reactions > RXN_SPLIT]
    N["nBpmClsSplit"] = fi(RXN_SPLIT)
    N["nBpmClsNets"] = fi(len(x))
    N["nBpmClsOk"] = fi((x.y == 0).sum())
    N["nBpmClsTO"] = fi((x.y == 1).sum())
    N["nBpmClsBase"] = f"{max(x.y.mean(), 1 - x.y.mean()):.2f}"
    cls_rows = []
    for col, lab in FEATURES.items():
        v, y = x[col].to_numpy(float), x.y.to_numpy()
        A = auc(v, y)
        acc, t, side = stump(v, y)
        cls_rows.append((lab, A, acc, t, side, x[x.y == 0][col].median(), x[x.y == 1][col].median()))
        key = {"minprod_mean": "Minprod", "f": "F", "n_live": "Live", "syn_degree_mean": "Syn", "lam": "Lam"}[col]
        N[f"nBpmAuc{key}"] = f"{A:.2f}"
        N[f"nBpmAcc{key}"] = f"{acc:.2f}"
        N[f"nBpmThr{key}"] = f"{t:.2f}" if col != "n_live" else fi(t)
        N[f"nBpmMedOk{key}"] = f"{x[x.y == 0][col].median():.2f}" if col != "n_live" else fi(x[x.y == 0][col].median())
        N[f"nBpmMedTO{key}"] = f"{x[x.y == 1][col].median():.2f}" if col != "n_live" else fi(x[x.y == 1][col].median())

    # ---- completion by reactions and realised catalysis level (networks that ran)
    c = ran.copy()
    c["fin"] = c.st == "ok"
    c["rb"] = pd.cut(c.n_reactions, RXN_BINS, right=True)
    c["fb"] = pd.cut(c.f, F_BINS, right=True)
    tot = pd.crosstab(c.rb, c.fb)
    fin = pd.crosstab(c.rb, c.fb, values=c.fin, aggfunc="sum").fillna(0).astype(int)
    N["nBpmFLow"] = f"{F_BINS[1]:.2f}"
    N["nBpmFHigh"] = f"{F_BINS[2]:.2f}"
    s = c[(c.f <= F_BINS[1]) & (c.n_reactions <= 1200)]
    N["nBpmLowFFinUpto"] = f"{fi(s.fin.sum())}/{fi(len(s))}"
    s = c[(c.f > F_BINS[2]) & (c.n_reactions > 800)]
    N["nBpmHighFFinAbove"] = f"{fi(s.fin.sum())}/{fi(len(s))}"
    s = c[c.n_reactions <= 400]
    N["nBpmFinUptoFour"] = f"{fi(s.fin.sum())}/{fi(len(s))}"

    def rlab(iv):
        lo, hi = int(iv.left), int(iv.right)
        return f"{lo + 1 if lo else 20}--{min(hi, int(ran.n_reactions.max())):,}".replace(",", "{,}")

    def flab(iv):
        lo, hi = iv.left, iv.right
        if lo == 0:
            return rf"$\hat f\leq{hi:g}$"
        if hi >= 10:
            return rf"$\hat f>{lo:g}$"
        return rf"${lo:g}<\hat f\leq{hi:g}$"
    lines = [r"\begin{tabular}{l" + "r" * len(tot.columns) + "r}", r"\toprule",
             "reactions & " + " & ".join(flab(iv) for iv in tot.columns) + r" & all \\", r"\midrule"]
    for iv in tot.index:
        cells = [f"{fin.at[iv, cc]}/{tot.at[iv, cc]}" for cc in tot.columns]
        lines.append(rlab(iv) + " & " + " & ".join(cells) + f" & {fin.loc[iv].sum()}/{tot.loc[iv].sum()}" + r" \\")
    lines.append(r"\midrule")
    lines.append("all & " + " & ".join(f"{fin[cc].sum()}/{tot[cc].sum()}" for cc in tot.columns)
                 + f" & {fin.values.sum()}/{tot.values.sum()}" + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    with open(os.path.join(here, "tab_bpm_completion.tex"), "w", encoding="utf-8") as fh:
        fh.write("% generated by bpm_analysis.py -- do not edit\n" + "\n".join(lines) + "\n")

    # ---- table by bin of n_live (finished networks), with search timeouts of the same bin
    lines = [r"\begin{tabular}{lrrrrrrrr}", r"\toprule",
             r"$n_{\mathrm{live}}$ & finished & timeout & $|\Irr|$ & $|\Fam|$ & states & ERC-wise (s) & "
             r"hierarchical (s) & found at timeout \\", r"\midrule"]
    allrun = pd.concat([ok, to])
    for lo, hi in zip(LIVE_BINS[:-1], LIVE_BINS[1:]):
        so = ok[(ok.n_live >= lo) & (ok.n_live < hi)]
        st_ = to[(to.n_live >= lo) & (to.n_live < hi)]
        if so.empty and st_.empty:
            continue
        f_ = fi(st_.found_ercwise.median()) if len(st_) else "--"

        def md(col, p=None):
            if so.empty:
                return "--"
            v = so[col].median()
            return fi(v) if p is None else f"{v:.{p}f}"
        lines.append(f"{blabel(lo, hi)} & {len(so)} & {len(st_)} & {md('n_irreducible')} & {md('n_minimal_sos')} & "
                     f"{md('states_ercwise')} & {md('t_ercwise', 3)} & {md('t_hier', 3)} & {f_} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    with open(os.path.join(here, "tab_bpm.tex"), "w", encoding="utf-8") as fh:
        fh.write("% generated by bpm_analysis.py -- do not edit\n" + "\n".join(lines) + "\n")
    N["nBpmBelowFit"] = fi((ok.n_live < MIN_LIVE_FIT).sum())

    # ---- structure: metabolic networks of Section "Large networks" (status ok, >= 128 live
    # ERCs) against the binary polymer networks with >= 128 live ERCs that ran to a status
    # with structural features (finished or search timeout); |Min(E)| statistics exist
    # only for finished networks.
    met = pd.read_csv(MET_CSV)
    met = met[(met.status == "ok") & (met.n_live >= 128)].copy()
    bst = pd.concat([ok, to])
    bst = bst[bst.n_live >= 128].copy()
    for t in (met, bst):
        t["comp_per_erc"] = t.n_fund_comp / t.n_ercs_noE0
    N["nCmpMetNets"], N["nCmpBpmNets"] = fi(len(met)), fi(len(bst))
    for col, key, p in (("live_levels", "Levels", 0), ("minprod_mean", "Minprod", 2), ("comp_per_erc", "Comp", 2)):
        N[f"nCmpMet{key}"] = f"{met[col].median():.{p}f}"
        N[f"nCmpBpm{key}"] = f"{bst[col].median():.{p}f}"
    bok = bst[bst.st == "ok"]
    N["nCmpBpmOkNets"] = fi(len(bok))
    N["nCmpMetMinSize"], N["nCmpBpmMinSize"] = f"{met.mean_min_size.median():.2f}", f"{bok.mean_min_size.median():.2f}"
    N["nCmpMetUnique"] = f"{100 * met.frac_unique_min.median():.0f}\\%"
    N["nCmpBpmUnique"] = f"{100 * bok.frac_unique_min.median():.0f}\\%"
    mb = binned(met, "n_minimal_sos", bins=MET_BINS)
    N["nCmpMetFitGensBins"] = f"{fit(mb.x, mb['median'])[0]:.2f}"

    with open(os.path.join(here, "bpm_numbers.tex"), "w", encoding="utf-8") as fh:
        fh.write("% generated by bpm_analysis.py -- do not edit\n")
        for k, v in N.items():
            fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")

    # ---- figure
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.3))
    ax = axs[0]
    ax.scatter(o.n_live, o.n_minimal_sos, s=7, color=C_OK, alpha=.35, lw=0, label="finished")
    ax.scatter(to.n_live, to.found_ercwise, s=12, facecolor="none", edgecolor=C_TO, lw=.8, marker="^",
               label="timeout: found so far")
    b = binned(o, "n_minimal_sos")
    ax.plot(b.x, b["median"], color=C_OK, lw=2, marker="o", ms=5, mec="white", mew=1.2, zorder=4,
            label="finished, bin medians")
    ax.vlines(b.x, b.q1, b.q3, color=C_OK, lw=2, alpha=.6, zorder=3)
    ax.plot(blb.x, blb["median"], color=C_TO, lw=1.5, marker="s", ms=4, mec="white", mew=1, zorder=4,
            label="all, lower bound of bin medians")
    a, k, _ = fit(b.x, b["median"])
    xx = np.array([b.x.min(), b.x.max()])
    ax.plot(xx, k * xx ** a, ls="--", color=C_REF, lw=1, label=rf"fit, exponent {a:.2f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(LIVE_BINS[:-1]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel(r"live ERCs ($E_\emptyset$ excluded)"); ax.set_ylabel(r"$|\mathbf{F}|$")
    ax.set_title("(a) minimal semi-organizations", fontsize=9, loc="left")
    ax.set_ylim(top=4e6)
    ax.legend(fontsize=7, loc="upper left")

    ax = axs[1]
    ax.scatter(ok.n_minimal_sos, ok.states_ercwise, s=7, color=C_OK, alpha=.35, lw=0, label="finished")
    ax.scatter(to.found_ercwise, to.states_ercwise, s=12, facecolor="none", edgecolor=C_TO, lw=.8, marker="^",
               label="timeout: found so far")
    lim = np.array([1, max(ok.states_ercwise.max(), to.states_ercwise.max()) * 1.3])
    ax.plot(lim, lim, ls="--", color=C_REF, lw=1, label="states $=|\\mathbf{F}|$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$|\mathbf{F}|$, or number found at timeout")
    ax.set_ylabel("states of the ERC-wise exploration")
    ax.set_title("(b) states against output", fontsize=9, loc="left")
    ax.legend(fontsize=7, loc="upper left")

    ax = axs[2]
    mids = [(lo + hi) / 2 for lo, hi in zip(RXN_BINS[:-1], RXN_BINS[1:])]
    for j, cc in enumerate(tot.columns):
        frac = (fin[cc] / tot[cc].replace(0, np.nan)).to_numpy()
        ax.plot(mids, frac, color=F_SEQ[j], lw=2, marker="o", ms=5, mec="white", mew=1.2,
                label=flab(cc))
    ax.set_xticks(RXN_BINS)
    ax.set_xlabel("reactions (bin midpoints)"); ax.set_ylabel("fraction finished")
    ax.set_ylim(-0.03, 1.03)
    ax.set_title("(c) completion by catalysis level", fontsize=9, loc="left")
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "bpm_scaling.png"), dpi=200)

    # ---- the figure of main.tex: |F| against live ERCs, metabolic and binary polymer networks
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    ax.scatter(met.n_live, met.n_minimal_sos, s=10, color=C_MET, alpha=.45, lw=0, label="metabolic")
    ax.scatter(o.n_live, o.n_minimal_sos, s=7, color=C_OK, alpha=.3, lw=0, label="binary polymer, finished")
    ax.scatter(to.n_live, to.found_ercwise, s=12, facecolor="none", edgecolor=C_OK, lw=.7, marker="^", alpha=.7,
               label="binary polymer, timeout: number found")
    for j, (bb, col, lab, mk) in enumerate(((mb, C_MET, "metabolic", "o"),
                                            (binned(o, "n_minimal_sos"), C_OK, "binary polymer, finished", "o"))):
        ax.plot(bb.x, bb["median"], color=col, lw=2, marker=mk, ms=5, mec="white", mew=1.2, zorder=4,
                label=f"{lab}: bin medians, IQR")
        ax.vlines(bb.x, bb.q1, bb.q3, color=col, lw=2, alpha=.6, zorder=3)
        a, k, _ = fit(bb.x, bb["median"])
        xx = np.array([bb.x.min(), bb.x.max()])
        ax.plot(xx, k * xx ** a, ls="--", color=C_REF, lw=1, zorder=5,
                label="power law fitted on bin medians" if j == 0 else None)
        ax.annotate(rf"exponent {a:.2f}", (xx[-1], k * xx[-1] ** a), textcoords="offset points", xytext=(6, -4),
                    fontsize=7, color=C_REF)
    ax.plot(blb.x, blb["median"], color=C_OK, lw=1.2, ls=":", marker="s", ms=3.5, zorder=4,
            label="binary polymer, lower bound of bin medians")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([16, 32, 64, 128, 256, 512, 1024, 2048]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlim(right=6000)
    ax.set_xlabel(r"live ERCs ($E_\emptyset$ excluded)"); ax.set_ylabel(r"$|\mathbf{F}|$")
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "bpm_vs_metabolic.png"), dpi=200)

    print("\n".join(f"{k} = {v}" for k, v in N.items()))
    print("\n".join(f"{r[0]}: AUC {r[1]:.3f} acc {r[2]:.3f} thr {r[3]:.3f} side {r[4]} med ok {r[5]:.3f} TO {r[6]:.3f}"
                    for r in cls_rows))
    print(open(os.path.join(here, "tab_bpm.tex")).read())
    print(open(os.path.join(here, "tab_bpm_completion.tex")).read())


if __name__ == "__main__":
    main()
