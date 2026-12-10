"""
scaling_analysis.py -- figures, tables and numbers of main.tex's Section
"Large networks" from scaling_results.csv (corpus_scaling.py).

Population: networks with status ok and at least MIN_LIVE live ERCs (E_0
excluded). All quantities are reported per bin of live-ERC count (LIVE_BINS),
as median and interquartile range; power laws in the number of live ERCs are
fitted on all networks and on the bin medians.

Comparison of the two explorations: per network, the ratio of the time (and
of the number of states) of the hierarchical exploration to that of the
ERC-wise one. Which networks favour which exploration is analysed with rank
correlations against structural features, the best single-feature threshold,
and k-means (k = 2) on standardized features.

Writes: figures/scaling_time.png, figures/scaling_basis.png,
        figures/scaling_compare.png, tab_scaling.tex, tab_compare.tex,
        scaling_numbers.tex (\\newcommand definitions used by main.tex).
Run after corpus_scaling.py:  python scaling_analysis.py
"""
from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

here = os.path.dirname(os.path.abspath(__file__))
IN_CSV = os.path.join(here, "scaling_results.csv")
FIG = os.path.join(here, "figures")
MIN_LIVE = 128
LIVE_BINS = [128, 256, 512, 1024, 2048, 10**9]

C_ERC = "#2a78d6"     # slot 1: ERC-wise exploration
C_HIER = "#eb6834"    # slot 2: hierarchical exploration
C_THIRD = "#1baf7a"   # slot 3
C_REF = "#52514e"
plt.rcParams.update({"axes.edgecolor": "#8a8984", "axes.linewidth": 0.6, "xtick.color": "#52514e",
                     "ytick.color": "#52514e", "axes.grid": True, "grid.color": "#e4e3df",
                     "grid.linewidth": 0.5, "font.size": 9, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False})

FEATURES = {
    "n_live": "live ERCs",
    "live_levels": "levels of the live hierarchy",
    "width_frac": "largest level of the hierarchy / ERCs",
    "lifted_frac": "fraction of ERCs with a lifted start",
    "frac_unique_min": r"fraction of ERCs with $|\Min(E)|=1$",
    "mean_min_size": r"mean $|\Min(E)|$",
    "minprod_mean": "mean live minimal producers per required species",
    "syn_per_erc": "fundamental synergies per ERC",
    "comp_per_erc": "fundamental complementarities per ERC",
    "states_per_erc": "states of the ERC-wise exploration per ERC",
}


def label(lo, hi):
    return f"{lo}+" if hi >= 10**9 else f"{lo}--{hi - 1}"


def binned(d, col, x="n_live"):
    rows = []
    for lo, hi in zip(LIVE_BINS[:-1], LIVE_BINS[1:]):
        s = d[(d[x] >= lo) & (d[x] < hi)][[x, col]].dropna()
        if s.empty:
            continue
        rows.append({"bin": label(lo, hi), "n": len(s), "x": float(np.exp(np.log(s[x]).mean())),
                     "median": s[col].median(), "q1": s[col].quantile(.25), "q3": s[col].quantile(.75)})
    return pd.DataFrame(rows)


def fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    k = (x > 0) & (y > 0)
    a, b = np.polyfit(np.log(x[k]), np.log(y[k]), 1)
    return a, np.exp(b)


def spearman(a, b):
    return pd.Series(a).rank().corr(pd.Series(b).rank())


def fmt_int(v):
    return f"{int(v):,}".replace(",", "{,}")


def load_all():
    d = pd.read_csv(IN_CSV)
    for c in d.columns:
        if c not in ("network", "status", "same_min"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def load():
    d = pd.read_csv(IN_CSV)
    d = d[d.status == "ok"].copy()
    for c in d.columns:
        if c not in ("network", "status", "same_min"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d.n_live >= MIN_LIVE].copy()
    d["width_frac"] = d.hier_width / d.n_ercs_noE0
    d["syn_per_erc"] = d.n_fund_syn / d.n_ercs_noE0
    d["comp_per_erc"] = d.n_fund_comp / d.n_ercs_noE0
    d["states_per_erc"] = d.states_ercwise / d.n_live
    d["r_time"] = d.t_hier / d.t_ercwise
    d["r_states"] = d.states_hier / d.states_ercwise
    d["r_clos"] = d.closures_hier / d.closures_ercwise
    d["t_pipe"] = d.t_ercs + d.t_syn
    return d


def live_axis(ax):
    """log x axis in live ERCs with the bin edges as plain tick labels."""
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(LIVE_BINS[:-1]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel(r"live ERCs ($E_\emptyset$ excluded)")


def ratio_axis(ax, ticks=(0.75, 1, 1.25, 1.5, 2, 2.5)):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def band(ax, b, color, lab):
    ax.plot(b.x, b["median"], color=color, lw=2, marker="o", ms=5, mec="white", mew=1.2, label=lab, zorder=4)
    ax.vlines(b.x, b.q1, b.q3, color=color, lw=2, alpha=.6, zorder=3)


def main():
    os.makedirs(FIG, exist_ok=True)
    d = load()
    N = {}
    N["nLargeNets"] = len(d)
    N["nLargeSame"] = int((d.same_min.astype(str) == "True").sum())
    N["nLargeMaxRxn"] = f"{int(d.n_reactions.max()):,}".replace(",", "{,}")
    N["nLargeMaxLive"] = f"{int(d.n_live.max()):,}".replace(",", "{,}")
    N["nLargeMinRxn"] = int(d.n_reactions.min())
    N["nLargeMaxTime"] = f"{max(d.t_ercwise.max(), d.t_hier.max()):.1f}"
    big = d.loc[d.n_reactions.idxmax()]
    N["nLargeBiggest"] = big.network.replace("_", r"\_")
    N["nLargeBiggestErc"] = f"{big.t_ercwise:.2f}"
    N["nLargeBiggestHier"] = f"{big.t_hier:.2f}"
    N["nLargeBiggestLive"] = f"{int(big.n_live):,}".replace(",", "{,}")
    N["nLargeBiggestIrr"] = f"{int(big.n_irreducible):,}".replace(",", "{,}")
    N["nLargePipeMax"] = fmt_int(round(d.t_pipe.max()))
    # candidates, exclusions
    a = load_all()
    N["nCandNets"] = len(a)
    N["nLargeOverK"] = int((d.n_reactions > 1500).sum())
    N["nLargeUpToK"] = int((d.n_reactions <= 1500).sum())
    to = a[a.status.astype(str).str.startswith("timeout")]
    N["nTimeoutCount"] = len(to)
    N["nTimeoutNet"] = ", ".join(to.network.str.replace("_", r"\_"))
    N["nTimeoutRxn"] = ", ".join(fmt_int(v) for v in to.n_reactions)
    N["nFewLiveCount"] = int(((a.status == "ok") & (a.n_live < MIN_LIVE)).sum())
    # the network with the most live ERCs
    ml = d.loc[d.n_live.idxmax()]
    N["nMostLiveNet"] = ml.network.replace("_", r"\_")
    N["nMostLiveRxn"] = fmt_int(ml.n_reactions)
    N["nMostLiveSp"] = fmt_int(ml.n_species)
    N["nMostLiveErc"] = f"{ml.t_ercwise:.1f}"
    N["nMostLiveHier"] = f"{ml.t_hier:.1f}"
    N["nMostLiveIrr"] = fmt_int(ml.n_irreducible)
    N["nMostLiveFam"] = fmt_int(ml.n_minimal_sos)
    N["nMostLivePipe"] = fmt_int(round(ml.t_pipe))
    N["nLargeBiggestSp"] = fmt_int(big.n_species)
    N["nLargeBiggestRxn"] = fmt_int(big.n_reactions)
    # share of the search in the whole computation
    share = d.t_ercwise / (d.t_pipe + d.t_ercwise)
    N["nSearchShare"] = f"{100 * share.median():.0f}\\%"
    N["nSearchShareMax"] = f"{100 * share.max():.0f}\\%"
    d["irr_per_live"] = d.n_irreducible / d.n_live
    N["nIrrPerLiveMax"] = f"{d.irr_per_live.max():.2f}"
    ipl = binned(d, "irr_per_live")["median"]
    N["nIrrPerLiveBinMin"] = f"{ipl.min():.2f}"
    N["nIrrPerLiveBinMax"] = f"{ipl.max():.2f}"
    N["nBinEcoli"] = int(((d.n_live >= 1024) & (d.n_live < 2048)).sum())
    N["nLevelsMin"] = int(d.live_levels.min())
    N["nLevelsMedian"] = f"{d.live_levels.median():.0f}"
    N["nLevelsMax"] = int(d.live_levels.max())

    # ---- power laws in live ERCs
    for col, key in (("n_irreducible", "Irr"), ("n_minimal_sos", "Gens"), ("states_ercwise", "StErc"),
                     ("states_hier", "StHier"), ("t_ercwise", "TErc"), ("t_hier", "THier")):
        a_all, _ = fit(d.n_live, d[col])
        b = binned(d, col)
        a_bin, _ = fit(b.x, b["median"])
        N[f"nFit{key}All"] = f"{a_all:.2f}"
        N[f"nFit{key}Bins"] = f"{a_bin:.2f}"

    # ---- table by bin
    lines = [r"\begin{tabular}{lrrrrrrrrr}", r"\toprule",
             r"live ERCs & networks & reactions & $|\Irr|$ & $|\Fam|$ & \multicolumn{2}{c}{states} & \multicolumn{2}{c}{time (s)} & time ratio \\",
             r" & & & & & ERC-wise & hier. & ERC-wise & hier. & hier./ERC-wise \\", r"\midrule"]
    for lo, hi in zip(LIVE_BINS[:-1], LIVE_BINS[1:]):
        s = d[(d.n_live >= lo) & (d.n_live < hi)]
        if s.empty:
            continue
        lines.append(f"{label(lo, hi)} & {len(s)} & {s.n_reactions.median():.0f} & {s.n_irreducible.median():.0f} & "
                     f"{s.n_minimal_sos.median():.0f} & {s.states_ercwise.median():.0f} & {s.states_hier.median():.0f} & "
                     f"{s.t_ercwise.median():.3g} & {s.t_hier.median():.3g} & "
                     f"{s.r_time.median():.2f} [{s.r_time.quantile(.25):.2f}, {s.r_time.quantile(.75):.2f}] " + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(here, "tab_scaling.tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")

    # ---- comparison of the two explorations
    N["nHierFaster"] = int((d.r_time < 1).sum())
    N["nHierFewerStates"] = int((d.r_states < 1).sum())
    N["nRatioMedian"] = f"{d.r_time.median():.2f}"
    N["nRatioQone"] = f"{d.r_time.quantile(.25):.2f}"
    N["nRatioQthree"] = f"{d.r_time.quantile(.75):.2f}"
    N["nRatioMin"] = f"{d.r_time.min():.2f}"
    N["nRatioMax"] = f"{d.r_time.max():.2f}"
    N["nStRatioMedian"] = f"{d.r_states.median():.2f}"
    N["nStRatioQone"] = f"{d.r_states.quantile(.25):.2f}"
    N["nStRatioQthree"] = f"{d.r_states.quantile(.75):.2f}"
    N["nStRatioMin"] = f"{d.r_states.min():.2f}"
    N["nStRatioMax"] = f"{d.r_states.max():.2f}"
    N["nClosRatioMedian"] = f"{d.r_clos.median():.2f}"
    N["nClosRatioMin"] = f"{d.r_clos.min():.2f}"
    N["nClosRatioMax"] = f"{d.r_clos.max():.2f}"
    N["nCacheShare"] = f"{100 * (d.cache_hits_hier / d.states_hier).median():.0f}\\%"
    N["nLiftedFrac"] = f"{100 * d.lifted_frac.median():.0f}\\%"
    N["nUniqueMinFrac"] = f"{100 * d.frac_unique_min.median():.0f}\\%"
    fast = d[d.r_time < 1].sort_values("r_time")
    N["nHierFasterNets"] = ", ".join(f"{n.replace('_', chr(92) + '_')} ({r:.2f})"
                                     for n, r in zip(fast.network, fast.r_time))
    rho = {f: spearman(d[f], np.log(d.r_time)) for f in FEATURES}
    rho_s = {f: spearman(d[f], np.log(d.r_states)) for f in FEATURES}
    top_s = sorted(FEATURES, key=lambda f: -abs(rho_s[f]))[0]
    N["nTopFeatureStates"] = FEATURES[top_s]
    N["nTopRhoStates"] = f"{rho_s[top_s]:.2f}"
    N["nMaxAbsRhoTime"] = f"{max(abs(v) for v in rho.values()):.2f}"
    # best single threshold for "hierarchical faster" (r_time < 1)
    y = (d.r_time < 1).values
    best = (0.0, None, None, None)
    for f in FEATURES:
        v = d[f].values
        for t in np.unique(v):
            for side in (1, -1):
                pred = (side * (v - t) <= 0)
                acc = (pred == y).mean()
                if acc > best[0]:
                    best = (acc, f, t, side)
    base_acc = max(y.mean(), 1 - y.mean())
    N["nStumpAcc"] = f"{100 * best[0]:.0f}\\%"
    N["nBaseAcc"] = f"{100 * base_acc:.0f}\\%"
    # a threshold that does not beat "always predict the majority class" carries no information
    stump_informative = best[0] > base_acc + 1e-12
    N["nStumpFeature"] = FEATURES[best[1]] if stump_informative else "none"
    N["nStumpThreshold"] = f"{best[2]:.3g}" if stump_informative else "--"
    # k-means (k = 2) on standardized log-features
    X = np.column_stack([np.log1p(d[f].values) for f in FEATURES])
    X = (X - X.mean(0)) / X.std(0)
    rng = np.random.default_rng(0)
    best_km = None
    for _ in range(50):
        c = X[rng.choice(len(X), 2, replace=False)]
        for _ in range(100):
            lab = np.argmin(((X[:, None, :] - c[None]) ** 2).sum(-1), 1)
            c2 = np.array([X[lab == k].mean(0) if (lab == k).any() else c[k] for k in range(2)])
            if np.allclose(c2, c):
                break
            c = c2
        inertia = ((X - c[lab]) ** 2).sum()
        if best_km is None or inertia < best_km[0]:
            best_km = (inertia, lab.copy())
    d["cluster"] = best_km[1]
    cl = []
    for k in range(2):
        s = d[d.cluster == k]
        cl.append((k, len(s), s.n_live.median(), s.r_time.median(), (s.r_time < 1).mean()))
    lines = [r"\begin{tabular}{lrr}", r"\toprule",
             r"feature & $\rho$ (time ratio) & $\rho$ (state ratio) \\", r"\midrule"]
    for f in sorted(FEATURES, key=lambda f: -abs(rho[f])):
        lines.append(f"{FEATURES[f]} & {rho[f]:.2f} & {rho_s[f]:.2f} " + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(here, "tab_compare.tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    top = sorted(FEATURES, key=lambda f: -abs(rho[f]))[0]
    N["nTopFeature"] = FEATURES[top]
    N["nTopRho"] = f"{rho[top]:.2f}"
    k_hi = max(range(2), key=lambda k: cl[k][3])
    N["nClusterA"] = cl[1 - k_hi][1]
    N["nClusterB"] = cl[k_hi][1]
    N["nClusterARatio"] = f"{cl[1 - k_hi][3]:.2f}"
    N["nClusterBRatio"] = f"{cl[k_hi][3]:.2f}"
    N["nClusterAFaster"] = f"{100 * cl[1 - k_hi][4]:.0f}\\%"
    N["nClusterBFaster"] = f"{100 * cl[k_hi][4]:.0f}\\%"
    N["nClusterALive"] = f"{cl[1 - k_hi][2]:.0f}"
    N["nClusterBLive"] = f"{cl[k_hi][2]:.0f}"

    # ---- figures
    fig, ax = plt.subplots(figsize=(7, 4.4))
    ax.scatter(d.n_live, d.t_ercwise, s=12, color=C_ERC, alpha=.4, lw=0)
    ax.scatter(d.n_live, d.t_hier, s=12, color=C_HIER, alpha=.4, lw=0)
    band(ax, binned(d, "t_ercwise"), C_ERC, "ERC-wise exploration, bin median (IQR)")
    band(ax, binned(d, "t_hier"), C_HIER, "hierarchical exploration, bin median (IQR)")
    live_axis(ax); ax.set_yscale("log"); ax.set_ylabel("time (s)")
    ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "scaling_time.png"), dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.4))
    for col, color, lab in (("n_irreducible", C_ERC, "irreducible semi-organizations"),
                            ("n_minimal_sos", C_THIRD, "minimal semi-organizations of live ERCs")):
        ax.scatter(d.n_live, d[col], s=12, color=color, alpha=.35, lw=0)
        b = binned(d, col)
        band(ax, b, color, f"{lab}, bin median (IQR)")
        a, c = fit(b.x, b["median"])
        xs = np.geomspace(d.n_live.min(), d.n_live.max(), 50)
        ax.plot(xs, c * xs ** a, color=color, ls="--", lw=1, label=f"power law on bin medians, exponent {a:.2f}")
    live_axis(ax); ax.set_yscale("log"); ax.set_ylabel("count")
    ax.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "scaling_basis.png"), dpi=200); plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
    ax = axes[0]
    ax.scatter(d.n_live, d.r_time, s=14, color=C_ERC, alpha=.6, lw=0)
    ax.axhline(1, color=C_REF, lw=.8, ls=":")
    live_axis(ax); ratio_axis(ax); ax.set_ylabel("time ratio hierarchical / ERC-wise")
    ax.set_title("time", fontsize=9, loc="left")
    ax = axes[1]
    ax.scatter(d.n_live, d.r_states, s=14, color=C_HIER, alpha=.6, lw=0, label="states removed from the queue")
    ax.scatter(d.n_live, d.r_clos, s=14, color=C_THIRD, alpha=.6, lw=0, label="completions computed")
    ax.axhline(1, color=C_REF, lw=.8, ls=":")
    live_axis(ax); ratio_axis(ax); ax.set_ylabel("ratio hierarchical / ERC-wise")
    ax.set_title("work", fontsize=9, loc="left")
    ax.legend(fontsize=7.5, loc="upper left")
    lo_, hi_ = min(axes[0].get_ylim()[0], ax.get_ylim()[0]), max(axes[0].get_ylim()[1], ax.get_ylim()[1])
    for a_ in axes:
        a_.set_ylim(lo_, hi_)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "scaling_compare.png"), dpi=200); plt.close(fig)

    with open(os.path.join(here, "scaling_numbers.tex"), "w", encoding="utf-8") as fh:
        fh.write("% generated by scaling_analysis.py -- do not edit\n")
        for k, v in N.items():
            fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
    for k, v in N.items():
        print(f"{k:22s} {v}")
    print("rho time:", {k: round(v, 2) for k, v in rho.items()})
    print("rho states:", {k: round(v, 2) for k, v in rho_s.items()})
    print("stump:", best[0], best[1], best[2], best[3])
    print("clusters (k, n, median live, median ratio, frac hier faster):", cl)
    print(open(os.path.join(here, "tab_scaling.tex")).read())


if __name__ == "__main__":
    main()
