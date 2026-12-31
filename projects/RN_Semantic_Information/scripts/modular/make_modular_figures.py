"""Figures 1-5 of the paper, from the simulation outputs in outputs/modular/.

fig_m1_modular.png      Figure 1  mod_AB and an example run (computed here, cached in outputs/modular/fig_cache.json)
fig_m0_occupation.png   Figure 2  occupation ratio at timescale 0            <- occupancy.jsonl
fig_m2_matching.png     Figure 3  phase-shift survival curves of mod_AB      <- fig_cache.json (computed here)
fig_m4_signal.png       Figure 4  the cue networks                           <- step3a_lam.jsonl, step3a_kw.jsonl,
                                                                                step3a_noise.jsonl
fig_m6_affordances.png  Figure 5  viability-critical affordances             <- step7_affordances.jsonl, step7b_bits.jsonl
Written to paper/figures/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
import figstyle as fs  # noqa: E402
import modsim as M  # noqa: E402
import explore as E  # noqa: E402
import step1_affordance as S1  # noqa: E402

plt = fs.plt
OUT = HERE.parents[1] / "outputs" / "modular"
FIG = HERE.parents[1] / "paper" / "figures"
CACHE = OUT / "fig_cache.json"
V1 = str(HERE.parents[1] / "data" / "modular" / "mod_v1.txt")
BLUE, ORANGE, AQUA, YELLOW, PURPLE, RED = fs.CAT
DELTAS = list(np.linspace(0, 2 * np.pi, 16, endpoint=False))


def rows(name):
    return [r for r in (json.loads(l) for l in open(OUT / name)) if "result" in r]


def cache():
    if CACHE.exists():
        return json.loads(CACHE.read_text())
    c = {"match": {}}
    for p in ("slow1", "c3", "c6"):
        d, s, k, t = S1.POINTS[p]
        o = E.match_function(E.make_net(V1, d, s, k, t), DELTAS, n_phase=24)
        c["match"][p] = [o["V"][float(x)] for x in DELTAS]
    d, s, k, t = S1.POINTS["c3"]
    net = E.make_net(V1, d, s, k, t)
    env = M.sample_env(np.random.default_rng(0), 3, [1.0, 1.0], [0.95, 0.95], E.P, 31 * E.P, 0.0, 10.0)
    env.phase[:] = np.array([[0.0, np.pi]] * 3)
    X = np.zeros((3, len(net.species)))
    X[:, net.ix["Ra"]] = X[:, net.ix["Rb"]] = 1.0
    X[0, net.ix["A"]] = X[0, net.ix["B"]] = 2.0          # whole
    X[1, net.ix["A"]] = 2.0                              # part a alone
    X[2, net.ix["B"]] = 2.0                              # part b alone
    _, _, (ts, Ys) = M.integrate(net, X, env, 0.0, 30 * E.P, record=3000)
    c["run"] = dict(t=ts.tolist(), species=net.species, Y=Ys.tolist(),
                    k=[env.k(t)[0].tolist() for t in ts])
    CACHE.write_text(json.dumps(c))
    return c


def box(ax, x, y, text, col, w=0.36, h=0.13):
    ax.add_patch(plt.Rectangle((x - w / 2, y - h / 2), w, h, facecolor=col, edgecolor=fs.INK, linewidth=1.4,
                               alpha=0.9, zorder=2))
    ax.text(x, y, text, ha="center", va="center", fontsize=8.2, zorder=3, color=fs.INK)


def fig_m1(c):
    fig = plt.figure(figsize=(9.4, 3.7))
    g = fig.add_gridspec(2, 3, width_ratios=[1.05, 1.25, 1.25], height_ratios=[1, 2.1], hspace=0.12, wspace=0.32)
    a = fig.add_subplot(g[:, 0])
    a.set_xlim(0, 1); a.set_ylim(0, 1.05); a.axis("off")
    a.set_title("(a) lattice of mod$_{AB}$")
    box(a, 0.5, 0.08, "$E_\\emptyset=\\{R_a,R_b\\}$", "#eeeeee", w=0.62)
    box(a, 0.24, 0.42, "$O_a$: $+A$", "#cfe2f9")
    box(a, 0.76, 0.42, "$O_b$: $+B$", "#fbd8c4")
    box(a, 0.5, 0.80, "$W$: $+A,B,K_a,K_b$", "#c7eee3", w=0.66)
    for x0, y0, x1, y1 in ((0.5, 0.145, 0.27, 0.355), (0.5, 0.145, 0.73, 0.355),
                           (0.24, 0.485, 0.45, 0.735), (0.76, 0.485, 0.55, 0.735)):
        a.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-", lw=1.4, color="#555555"))
    a.text(0.5, 0.97, "cross reactions only in $W$:\n$2A+B\\to 2A+B+K_a$,  $B+K_a\\to A+K_a$", ha="center", va="center",
           fontsize=7.2, color=fs.INK)
    r = c["run"]
    t = np.array(r["t"]) / E.P
    Y = np.array(r["Y"]); k = np.array(r["k"]); ix = {s: i for i, s in enumerate(r["species"])}
    sl = t <= 15
    b = fig.add_subplot(g[0, 1:])
    b.plot(t[sl], k[sl, 0], color=BLUE, lw=2, label="inflow of $R_a$")
    b.plot(t[sl], k[sl, 1], color=ORANGE, lw=2, label="inflow of $R_b$")
    plt.setp(b.get_xticklabels(), visible=False); b.set_ylabel("inflow rate")
    b.legend(fontsize=7, ncol=2, loc="upper right", frameon=True, facecolor="white", edgecolor="white", framealpha=1); b.set_title("(b) one simulation instance, periodic inflow (setting III)")
    d = fig.add_subplot(g[1, 1:], sharex=b)
    for s, col in (("A", BLUE), ("B", ORANGE), ("Ka", AQUA), ("Kb", PURPLE)):
        d.semilogy(t[sl], np.maximum(Y[sl, 0, ix[s]], 1e-6), color=col, lw=2.2,
                   label={"Ka": "$K_a$", "Kb": "$K_b$"}.get(s, f"${s}$") + " (whole)")
    d.semilogy(t[sl], np.maximum(Y[sl, 1, ix["A"]], 1e-6), color=BLUE, lw=2, ls="--", label="$A$ (part $a$ alone)")
    d.semilogy(t[sl], np.maximum(Y[sl, 2, ix["B"]], 1e-6), color=ORANGE, lw=2, ls="--", label="$B$ (part $b$ alone)")
    d.axhline(M.EPS, color=fs.GRAY, lw=1, ls=":")
    d.set_ylim(1e-6, 20); d.set_xlabel("time (periods)"); d.set_ylabel("concentration")
    d.legend(fontsize=6.6, ncol=3, loc="lower left")
    fig.savefig(FIG / "fig_m1_modular.png", dpi=200, bbox_inches="tight")


def fig_m2(c):
    """Phase-shift survival curve of W in mod_AB (the panel on scrambled pairs against level noise was removed with the
    noise section; its code is in archive/figures_superseded/make_modular_figures_before_fig5_redesign.py)."""
    fig, a = plt.subplots(1, 1, figsize=(4.6, 3.0))
    x = np.array(DELTAS) / (2 * np.pi)
    for p, col, mk, lab in (("slow1", BLUE, "o", "slow coupling"), ("c3", ORANGE, "s", "III"),
                            ("c6", AQUA, "^", "VI")):
        a.plot(x, c["match"][p], color=col, marker=mk, lw=2.2, ms=6, markeredgecolor="white", label=lab)
    a.set_xlabel("phase shift of the inflow at $t_0$ (periods)"); a.set_ylabel("viability of $W$")
    a.set_ylim(-0.03, 1.05)
    a.legend(fontsize=7.5, loc="center", bbox_to_anchor=(0.5, 0.6))
    fig.tight_layout()
    fig.savefig(FIG / "fig_m2_matching.png", dpi=200, bbox_inches="tight")


def fig_m4():
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.3), gridspec_kw=dict(width_ratios=[1.25, 1]))
    L = rows("step3a_lam.jsonl")
    for r in L:
        r["lam"] = r["lam"] % 1.0                    # lead on [0, 1): the window is contiguous
    lams = sorted({r["lam"] for r in L})
    labs, Z = [], []
    for d in (0.56, 0.6):
        for cpl in ("c6", "slow"):
            for q2 in (0.3, 0.0):
                rr = {r["lam"]: r["result"]["W"]["E"] for r in L
                      if (r["delta"], r["coupler"], r["q"], r["q2"]) == (d, cpl, 0.3, q2)}
                Z.append([rr[l] for l in lams])
                net = r"mod$_{AB}^{\mathrm{cue,rm}}$" if q2 > 0 else r"mod$_{AB}^{\mathrm{cue}}$"
                labs.append(f"{net}, {'slow coupling' if cpl=='slow' else 'VI'}, $\\delta$={d}")
    im = a.imshow(np.array(Z), aspect="auto", cmap="Blues", vmin=0, vmax=1,
                  extent=[lams[0] - 1 / 32, lams[-1] + 1 / 32, len(Z) - 0.5, -0.5])
    a.set_yticks(range(len(Z))); a.set_yticklabels(labs, fontsize=7)
    a.set_xlabel("lead $\\lambda$ of the cue (periods)")
    a.set_title("(a) establishment of $W$ against the timing")
    cb = fig.colorbar(im, ax=a, fraction=0.04, pad=0.02); cb.set_label("establishment", fontsize=7.5)
    K = {(r["delta"], r["coupler"], r["variant"], r["sigma"]): r["result"]["W"]["P"] for r in rows("step3a_kw.jsonl")}
    N = {(r["delta"], r["coupler"], r["variant"], r["sigma"]): r["result"]["W"]["P"] for r in rows("step3a_noise.jsonl")}
    var = [("none", "no cue", K), ("uninformative", "random timing", K), ("cue", "timed cue", K),
           ("ind_0.2", "independent noise 0.2", N), ("common_0.5", "shared noise 0.5", N)]
    cols = [fs.GRAY, "#c9c9c9", RED, YELLOW, PURPLE]
    w = 0.15
    for i, ((v, lab, src), col) in enumerate(zip(var, cols)):
        ys = [src[(0.56, "slow", v, s)] for s in (0.0, 0.05)]
        b.bar(np.arange(2) + (i - 2) * (w + 0.015), ys, w, color=col, edgecolor="white", linewidth=1.2, label=lab)
    b.set_xticks([0, 1]); b.set_xticklabels(["periodic ($\\sigma=0$)", "noisy ($\\sigma=0.05$)"])
    b.set_ylabel("occupation probability of $W$"); b.set_ylim(0, 1.38); b.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    b.set_title(r"(b) mod$_{AB}^{\mathrm{cue,rm}}$, slow coupling, $\delta=0.56$"); b.legend(fontsize=6.6, loc="upper center", ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "fig_m4_signal.png", dpi=200, bbox_inches="tight")


PATHLAB = {"reg_A": "regeneration of $A$", "reg_B": "regeneration of $B$", "reg_C": "regeneration of $C$",
           "tr_A": "transfer $B\\to A$", "tr_B": "transfer $A\\to B$", "cue_Qa": "catalysis by $Q_a$",
           "cue_Qb": "catalysis by $Q_b$"}


def _plab(p):
    if p in PATHLAB:
        return PATHLAB[p]
    into, frm = p[3], p[5]                     # "tr_X<Y": transfer Y -> X
    return f"transfer ${frm}\\to {into}$"


AFF_ROWS = [("reg_A", "regeneration of $A$"), ("reg_B", "regeneration of $B$"), ("reg_C", "regeneration of $C$"),
            ("tr_BA", "transfer $B\\to A$"), ("tr_AB", "transfer $A\\to B$"), ("tr_CB", "transfer $C\\to B$"),
            ("tr_BC", "transfer $B\\to C$"), ("tr_CA", "transfer $C\\to A$"), ("tr_AC", "transfer $A\\to C$"),
            ("cue_Qa", "catalysis by $Q_a$"), ("cue_Qb", "catalysis by $Q_b$")]
AFF_ALIAS = {"tr_A": "tr_BA", "tr_B": "tr_AB", "tr_A<B": "tr_BA", "tr_B<A": "tr_AB", "tr_B<C": "tr_CB", "tr_C<B": "tr_BC",
             "tr_A<C": "tr_CA", "tr_C<A": "tr_AC"}
AFF_COLS = [(r"mod$_{AB}$", [("mod1|slow1", "W", "slow"), ("mod1|I", "W", "I"), ("mod1|II", "W", "II"), ("mod1|III", "W", "III"),
                             ("mod1|IV", "W", "IV"), ("mod1|V", "W", "V"), ("mod1|VI", "W", "VI"), ("rvar|0.25", "W", "$r$=0.25"),
                             ("rvar|0.5", "W", "$r$=0.5"), ("rvar|2.0", "W", "$r$=2"), ("rvar|4.0", "W", "$r$=4")]),
            (r"mod$_{ABC}^{\mathrm{path}}$", [("lattice|chain_0.5", "AB", "$W_{AB}$, $\\kappa$=0.5"),
                                               ("lattice|chain_0.5", "ABC", "$\\kappa$=0.5"), ("lattice|chain_1", "ABC", "$\\kappa$=1")]),
            (r"mod$_{ABC}^{\mathrm{complete}}$", [("lattice|tri_0.5", "ABC", "$\\kappa$=0.5"), ("lattice|tri_1", "ABC", "$\\kappa$=1"),
                                                   ("lattice|tri_2", "ABC", "$\\kappa$=2")]),
            (r"mod$_{AB}^{\mathrm{cue,rm}}$", [("cue|VI", "W", "VI"), ("cue|slow", "W", "slow")]),
            (r"mod$_{AB}^{\mathrm{cue}}$", [("cue|VI_0.6", "W", "VI")])]


def _crit_table():
    R, B = {}, {}
    for r in rows("step7_affordances.jsonl"):
        for org, o in r["result"].items():
            R[(r["key"], org)] = o
    for l in open(OUT / "step7b_bits.jsonl"):
        x = json.loads(l)
        for org, o in x["result"].items():
            B[(x["key"], org)] = o
    out = {}
    for _, cols in AFF_COLS:
        for k, o, _ in cols:
            d = R[(k, o)]
            M_ = np.asarray(d["relevant"])
            out[(k, o)] = ({AFF_ALIAS.get(pth, pth): M_[i] for i, pth in enumerate(d["paths"])}, B[(k, o)])
    return out


def fig_m6():
    """Viability-critical affordances (step7_affordances.jsonl, periodic inflow). (a) For every organization of Table 3
    and every affordance, the number of the eight phase windows in which blocking the affordance loses at least half of
    the established instances, with Delta V and S (step7b_bits.jsonl) above. (b) The critical windows of three wholes."""
    T = _crit_table()
    cols = [(g, k, o, lab) for g, cc in AFF_COLS for k, o, lab in cc]
    nr, nc = len(AFF_ROWS), len(cols)
    C = np.full((nr, nc), np.nan)
    for j, (_, k, o, _) in enumerate(cols):
        aff, _ = T[(k, o)]
        for i, (a_, _) in enumerate(AFF_ROWS):
            if a_ in aff:
                C[i, j] = int((aff[a_] >= 0.5).sum())
    fig = plt.figure(figsize=(10.6, 5.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[nc + 1.5, 8 + 2.2], height_ratios=[1.0, nr], wspace=0.12, hspace=0.06)
    top = fig.add_subplot(gs[0, 0]); ax = fig.add_subplot(gs[1, 0], sharex=top)
    dv = [T[(k, o)][1]["dV"] for _, k, o, _ in cols]
    S_ = [T[(k, o)][1]["S_bits"] for _, k, o, _ in cols]
    top.bar(range(nc), dv, 0.62, color=fs.GRAY, edgecolor="white")
    for j, (d_, s_) in enumerate(zip(dv, S_)):
        top.text(j, d_ + 0.03, f"{s_:g}", ha="center", va="bottom", fontsize=6.6, color=fs.INK)
    top.set_ylim(0, 0.95); top.set_yticks([0, 0.5]); top.tick_params(labelsize=6.8, labelbottom=False)
    top.set_ylabel("$\\Delta V_h$\n($S$, bits)", fontsize=7.2)
    top.set_title("(a) number of phase windows in which each affordance is viability-critical", fontsize=8.4, loc="left", pad=22)
    for sp in ("top", "right"):
        top.spines[sp].set_visible(False)
    cmap = plt.get_cmap("Blues")
    ax.imshow(np.ma.masked_invalid(C), cmap=cmap, vmin=0, vmax=8, aspect="auto")
    for i in range(nr):
        for j in range(nc):
            if np.isnan(C[i, j]):
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#f3f3f3", edgecolor="none"))
            else:
                v = int(C[i, j])
                ax.text(j, i, f"{v}", ha="center", va="center", fontsize=6.6, color="white" if v >= 5 else fs.INK)
    ax.set_yticks(range(nr)); ax.set_yticklabels([lab for _, lab in AFF_ROWS], fontsize=7.2)
    ax.set_xticks(range(nc)); ax.set_xticklabels([c[3] for c in cols], fontsize=6.6, rotation=90)
    ax.set_xticks(np.arange(-0.5, nc, 1), minor=True); ax.set_yticks(np.arange(-0.5, nr, 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.4); ax.tick_params(which="minor", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    j0 = 0
    for g, cc in AFF_COLS:
        j1 = j0 + len(cc)
        if j0:
            ax.axvline(j0 - 0.5, color=fs.INK, lw=0.9); top.axvline(j0 - 0.5, color=fs.INK, lw=0.9)
        top.text((j0 + j1 - 1) / 2, 1.08, g, ha="center", va="bottom", fontsize=7.4, color=fs.INK,
                 transform=top.get_xaxis_transform())
        j0 = j1
    # (b) critical windows of three wholes
    bx = fig.add_subplot(gs[1, 1])
    cases = [("mod1|III", "W", r"mod$_{AB}$, III, $W$", BLUE, -0.25),
             ("lattice|chain_0.5", "ABC", r"mod$_{ABC}^{\mathrm{path}}$, $\kappa$=0.5, $W_{ABC}$", ORANGE, 0.0),
             ("cue|VI", "W", r"mod$_{AB}^{\mathrm{cue,rm}}$, VI, $W$", PURPLE, 0.25)]
    for i in range(nr):
        bx.axhline(i, color="#ececec", lw=0.8, zorder=0)
    for k, o, lab, col, off in cases:
        aff, _ = T[(k, o)]
        xs, ys = [], []
        for i, (a_, _) in enumerate(AFF_ROWS):
            if a_ in aff:
                for w in np.where(aff[a_] >= 0.5)[0]:
                    xs.append(w + off); ys.append(i)
        bx.scatter(xs, ys, s=30, color=col, edgecolor="white", linewidth=0.8, label=lab, zorder=3)
    bx.set_ylim(nr - 0.5, -0.5); bx.set_xlim(-0.6, 7.6)
    bx.set_yticks(range(nr)); bx.set_yticklabels([])
    bx.set_xticks(range(8)); bx.set_xticklabels([f"{w/8:g}" for w in range(8)], fontsize=6.8)
    bx.set_xticks(np.arange(-0.5, 8, 1), minor=True); bx.grid(which="minor", axis="x", color="#ececec", lw=0.8)
    bx.tick_params(which="minor", length=0)
    bx.set_xlabel("phase window (periods from the peak of $R_a$; 0.5: trough)", fontsize=7.2)
    for sp in ("top", "right"):
        bx.spines[sp].set_visible(False)
    bx.set_title("(b) windows in which an affordance is viability-critical", fontsize=8.4, loc="left")
    bx.legend(fontsize=6.6, loc="center left", bbox_to_anchor=(0.0, 0.36), frameon=True, facecolor="white",
              edgecolor="white", framealpha=1, handletextpad=0.2)
    fig.savefig(FIG / "fig_m6_affordances.png", dpi=200, bbox_inches="tight")


OCC_ROWS = [("mod$_{AB}$", [("s1_slow1", "slow coupling"), ("s1_c3", "III"), ("s1_c6", "VI"),
                            ("s2_0.25_0.44_4.0_0.3_2.0", "$r=0.25$"), ("s2_2.0_0.44_2.0_0.3_0.5", "$r=2$")]),
            (r"mod$_{ABC}^{\mathrm{path}}$", [("s3b_chain_1.05_0.5_0.03_1.0", r"$\kappa=0.5$"), ("s3b_chain_1.05_1.0_0.1_2.0", r"$\kappa=1$")]),
            (r"mod$_{ABC}^{\mathrm{complete}}$", [("s3b_tri_1.05_0.5_0.03_1.0", r"$\kappa=0.5$"), ("s3b_tri_1.05_2.0_0.1_2.0", r"$\kappa=2$")]),
            (r"mod$_{AB}^{\mathrm{cue,rm}}$", [("s3a_0.56_c6_-0.25_0.3_0.3", r"VI, $\delta=0.56$"), ("s3a_0.56_slow_-0.25_0.3_0.3", r"slow coupling, $\delta=0.56$")]),
            (r"mod$_{AB}^{\mathrm{cue}}$", [("s3a_0.6_c6_0.5_0.3_0.0", r"VI, $\delta=0.6$")])]


def fig_m0():
    """Occupation ratio at timescale 0 (occupancy.jsonl, eps = 1e-2): least value over the organizations in which
    instances were prepared, over the window [t0, t0+h] and over the whole instance, periodic and noisy inflow."""
    D = {}
    for r in rows("occupancy.jsonl"):
        k = r["key"].split("|")
        name, sig = k[0], float(k[1])
        if name.startswith("s3a_") and len(k) < 4:
            continue                                    # cue rows: use the runs with noise-free cue inflows
        res = r["result"]["0.01"]
        D[(name, sig)] = (min(v["t_org_late"] for v in res.values()), min(v["t_org_all"] for v in res.values()))
    labs, ys, y = [], [], 0
    groups = []
    for g, items in OCC_ROWS:
        y += 0.9                                        # header line of the group
        y0 = y
        for name, lab in items:
            labs.append(lab); ys.append(y); y += 1
        groups.append((g, y0, y - 1)); y += 0.3
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    spec = [(0.0, 0, BLUE, "o", "periodic, window"), (0.0, 1, BLUE, "D", "periodic, whole instance"),
            (0.05, 0, ORANGE, "o", "noisy, window"), (0.05, 1, ORANGE, "D", "noisy, whole instance")]
    names = [n for _, it in OCC_ROWS for n, _ in it]
    for j, (sig, which, c, mk, lab) in enumerate(spec):
        off = (j - 1.5) * 0.16
        xs = [D[(n, sig)][which] for n in names]
        filled = which == 0
        ax.scatter(xs, np.array(ys) + off, s=30, marker=mk, color=c if filled else "white", edgecolor=c,
                   linewidth=1.4, zorder=3, label=lab)
    ax.set_yticks(ys); ax.set_yticklabels(labs, fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(0.945, 1.003); ax.set_xlabel("occupation ratio (least over the organizations of the network)")
    ax.grid(axis="x", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
    for g, a, b in groups:
        ax.text(0.9465, a - 0.85, g, ha="left", va="center", fontsize=8.6, fontweight="bold", color=fs.INK)
        ax.axhspan(a - 1.3, b + 0.45, color="#f4f4f4", zorder=0, lw=0)
    ax.legend(fontsize=6.8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False, handletextpad=0.3,
              columnspacing=1.0)
    fig.savefig(FIG / "fig_m0_occupation.png", dpi=200, bbox_inches="tight")

if __name__ == "__main__":
    c = cache()
    fig_m1(c); fig_m0(); fig_m2(c); fig_m4(); fig_m6()
    print("written to", FIG)
