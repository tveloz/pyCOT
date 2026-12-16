"""
make_figures.py — PNG figures of "The Cognitive Domain of a Chemical Organization"
from the data written by run_paper_analysis.py (paper/generated/*.json).

HOW TO RUN
  python projects/Cognitive_Domain/scripts/make_figures.py
Outputs: projects/Cognitive_Domain/paper/figures/*.png
"""
from __future__ import annotations
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap

_here = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.normpath(os.path.join(_here, "..", "paper"))
GEN, FIG = os.path.join(PAPER, "generated"), os.path.join(PAPER, "figures")
os.makedirs(FIG, exist_ok=True)

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"          # categorical slots 1-3
BLUES = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": AXIS,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK,
                     "axes.titlelocation": "left"})


def box(ax, x, y, lines, w=2.1, h=0.78, ls="-", fc="#f4f8fe", ec=S1, dy=0.18, fs=7.6):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=fc, ec=ec, lw=1.2, ls=ls, zorder=2))
    ax.text(x, y + h / 2 - 0.16, lines[0], ha="center", va="center", fontsize=9.5,
            fontweight="bold", color=INK, zorder=3)
    for k, t in enumerate(lines[1:]):
        ax.text(x, y + h / 2 - 0.37 - dy * k, t, ha="center", va="center", fontsize=fs,
                color=INK2, zorder=3)


def edge(ax, p, q, h=0.78, ls="-", color=AXIS):
    ax.annotate("", xy=(q[0], q[1] - h / 2), xytext=(p[0], p[1] + h / 2),
                arrowprops=dict(arrowstyle="-", color=color, lw=1.1, ls=ls), zorder=1)


# ══════════════════════════════════════════════════════════════════════════════
def farm_lattice(farm):
    pos = {"Cr": (1.2, 0), "Pa+Ca": (6.0, 0),
           "Cr+Ca": (0.0, 1.35), "Cr+Po": (2.6, 1.35), "Pa+Ca+Po": (6.0, 1.35),
           "Cr+Pa+Po": (0.0, 2.7), "Cr+Ca+Po": (2.6, 2.7), "Cr+Pa+Ca+Po": (4.3, 4.05)}
    short = {"cows": "Ca", "farmer": "Fm", "chickens + chickens_resting": "Po+Po$_r$",
             "grass + dung + fertilizer": "Pa+Du+Fe"}
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    for a, b in farm["org_covers"]:
        edge(ax, pos[a], pos[b])
    for o in farm["orgs"]:
        laws = ", ".join(short.get(l, l) for l in o["laws"])
        box(ax, *pos[o["label"]], [o["label"], f"|X|={o['n_species']}  |R|={o['n_reactions']}  |F|={len(o['F'])}",
                                   f"{o['n_modes']} modes ({o['n_stationary']} stationary)",
                                   f"laws: {laws}"], w=2.45, h=0.95)
    # the union of Cr and Pa+Ca: a semi-organization that is not an organization
    u = (8.75, 1.35)
    box(ax, *u, ["Cr ∪ Pa+Ca", "|X|=13, closed, not s.m.", "block Pa+Du+Fe", "does not cover"],
        w=2.25, h=0.95, ls="--", fc="#ffffff", ec=S2)
    for a in ("Cr", "Pa+Ca"):
        edge(ax, pos[a], u, h=0.95, ls="--", color=S2)
    ax.set_xlim(-1.4, 10.1); ax.set_ylim(-0.65, 4.7); ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "farm_lattice.png"), dpi=220)
    plt.close(fig)


def farm_capacity(farm):
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.4), gridspec_kw={"width_ratios": [1.15, 1, 1]})
    # (a) tolerance profile of the full farm
    ax = axs[0]
    rows = sorted(farm["full_perturbations"], key=lambda r: (r["controllable"], r["tolerance"] or 0))
    y = np.arange(len(rows))
    vals = [r["tolerance"] if r["controllable"] else 0 for r in rows]
    ax.barh(y, vals, height=0.62, color=S1, zorder=2)
    for k, r in enumerate(rows):
        if not r["controllable"]:
            ax.text(0.15, k, "uncontrollable (conserved)", va="center", fontsize=7.2, color=INK2)
        else:
            ax.text(vals[k] + 0.15, k, f"{vals[k]:.2f}", va="center", fontsize=7.2, color=INK2)
    ax.set_yticks(y, [r["species"].replace("_", " ") for r in rows], fontsize=7.6)
    ax.set_xlabel("tolerance λ* to the loss of one unit (κ = 1)")
    ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_xlim(0, 10.5)
    ax.set_title("(a) Tolerance profile, full farm")
    # (b) Pareto frontier grain / milk
    ax = axs[1]
    P = np.array(farm["pareto_grain_milk"])
    ax.plot(P[:, 0], P[:, 1], color=S1, lw=2, zorder=3)
    ax.fill_between(P[:, 0], 0, P[:, 1], color="#cce3fd", zorder=1, lw=0)
    ax.set_xlabel("tolerance to grain loss"); ax.set_ylabel("tolerance to milk loss")
    ax.text(2.6, 0.22, "jointly\ncontrollable", color=INK2, fontsize=8, ha="center")
    ax.set_xlim(0, 9.6); ax.set_ylim(0, 0.62)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_title("(b) Simultaneous losses")
    # (c) environment: water supply
    ax = axs[2]
    W = farm["water_supply"]
    kw = [w["kappa_water"] for w in W]
    for key, c in (("grain", S1), ("money", S2), ("milk", S3)):
        v = [w[key] for w in W]
        ax.plot(kw, v, color=c, lw=2, marker="o", ms=4.5, zorder=3)
        ax.text(kw[-1] * 1.12, v[-1], key, color=INK, fontsize=8, va="center")
    ax.set_xscale("log", base=2); ax.set_xticks(kw, [f"{k:g}" for k in kw])
    ax.set_xlabel("maximal water inflow κ$_{R1}$"); ax.set_ylabel("tolerance λ*")
    ax.set_xlim(0.2, 40); ax.grid(True, color=GRID, lw=0.6)
    ax.set_title("(c) Changing environment")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "farm_capacity.png"), dpi=220)
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════════════
ECOLI_NAMES = {"O1": "hexose-P", "O2": "fum/mal", "O3": "CoA/acetyl", "O4": "adenylates",
               "O5": "NAD(P)", "O6": "+ upper glyc., PPP", "O7": "+ lower glyc., quinones",
               "O8": "+ oxidative PPP", "O9": "+ TCA, fermentation", "O10": "= O7 ∪ O9",
               "O11": "+ oxPPP, N assimilation", "O12": "O8 ∪ O10 ∪ O11"}
INFLOW_NAMES = {"glc__D_e": "glucose", "o2_e": "O$_2$", "nh4_e": "NH$_4^+$", "pi_e": "phosphate",
                "co2_e": "CO$_2$", "h2o_e": "H$_2$O", "h_e": "H$^+$"}


def ecoli_figure(eco):
    fig, axs = plt.subplots(2, 1, figsize=(8.6, 9.4), gridspec_kw={"height_ratios": [1.15, 1]})
    ax = axs[0]
    pos = {"O1": (0, 0), "O2": (2.5, 0), "O3": (5.0, 0), "O4": (7.5, 0), "O5": (10.0, 0),
           "O6": (2.5, 1.5), "O7": (1.2, 3.0), "O9": (5.0, 3.0),
           "O8": (0.0, 4.5), "O10": (3.6, 4.5), "O11": (7.5, 4.5), "O12": (3.6, 6.0)}
    for a, b in eco["org_covers"]:
        edge(ax, pos[a], pos[b], h=1.0)
    by = {o["label"]: o for o in eco["orgs"]}
    for lab, p in pos.items():
        o = by[lab]
        sub = (f"{o['n_modes']} modes" if o.get("n_modes") else f"|F|={o['n_F']}, |X∖F|={len(o['conserved'])}")
        box(ax, *p, [lab, ECOLI_NAMES[lab], f"|X|={o['n_species']}  |R|={o['n_reactions']}", sub],
            w=2.3, h=1.0, dy=0.2, fs=7.4)
    ax.set_xlim(-1.3, 11.3); ax.set_ylim(-0.65, 6.6); ax.axis("off")
    ax.set_title("(a) Organizations of e_coli_core (12 of 325 semi-organizations)")
    # (b) environment matrix
    ax = axs[1]
    labs = [o["label"] for o in eco["orgs"]]
    foods = list(eco["environment"])
    M = np.zeros((len(foods), len(labs)))
    P = np.zeros_like(M, dtype=bool)
    for i, f in enumerate(foods):
        for j, l in enumerate(labs):
            d = eco["environment"][f]["by_org"][l]
            M[i, j] = d["largest_remaining"] / by[l]["n_species"]
            P[i, j] = d["persists"]
    cmap = LinearSegmentedColormap.from_list("blues", BLUES)
    ax.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(foods)):
        for j in range(len(labs)):
            n = eco["environment"][foods[i]]["by_org"][labs[j]]["largest_remaining"]
            txt = "=" if P[i, j] else str(n)
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.4,
                    color="#ffffff" if M[i, j] > 0.55 else INK)
    ax.set_xticks(range(len(labs)), labs, fontsize=7.6)
    ax.set_yticks(range(len(foods)), [f"no {INFLOW_NAMES[f]}" for f in foods], fontsize=8)
    ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title("(b) Retreat under removal of one inflow")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("size of largest surviving sub-organization / |X|", color=INK2, fontsize=7.6)
    cb.outline.set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "ecoli_organizations.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    farm = json.load(open(os.path.join(GEN, "farm.json")))
    eco = json.load(open(os.path.join(GEN, "ecoli.json")))
    farm_lattice(farm); farm_capacity(farm); ecoli_figure(eco)
    print("figures written to", FIG)
