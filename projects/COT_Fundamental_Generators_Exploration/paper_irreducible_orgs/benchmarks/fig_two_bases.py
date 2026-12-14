"""
fig_two_bases.py -- Figure: the connected semi-organizations listed by the
constructive algorithm of Centler et al. (reimplementation, O_init: those of
the network itself) as a Hasse diagram, coloured by
irreducible / reducible (ours) x organization / semi-organization only (LP).

Usage: python benchmarks/fig_two_bases.py [NETWORK] [--with-wo]
  NETWORK   corpus name (default BIOMD0000000109)
  --with-wo also report the sets of the network without inflow (O_wo)
Writes figures/two_bases_<NETWORK>.png/.pdf and prints the counts.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.dirname(PAPER), os.path.join(PAPER, "..", "..", "..", "src")]

import compare_centler as cc                                                     # noqa: E402
from centler_constructive import centler_basis                                   # noqa: E402

COL = {("irr", True): "#1b7837", ("irr", False): "#a6dba0",
       ("red", True): "#762a83", ("red", False): "#c2a5cf"}
LAB = {("irr", True): "irreducible, organization", ("irr", False): "irreducible, not self-maintaining",
       ("red", True): "reducible, organization", ("red", False): "reducible, not self-maintaining"}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    name = args[0] if args else "BIOMD0000000109"
    import two_bases_ops
    import org_lp
    rn, irr, nodes, info = two_bases_ops.analyse(name)
    from gen_v2.networks import discover_networks
    path = {n: p for n, p, _ in discover_networks(1, 10**7)}[name]
    rn_obj, _ = org_lp.load(path, name)
    lp = org_lp.LP(rn_obj, rn)
    E0 = rn.E0_mask
    org = {X: lp(X) for X in nodes}
    cls = {X: ("irr" if info[X]["irr"] else "red", org[X]) for X in nodes}
    conn = {X: info[X]["irr"] or info[X]["comp"] == 1 for X in nodes}
    counts = {k: sum(1 for X in nodes if cls[X] == k) for k in COL}
    print(f"{name}: {len(nodes)} reactive sets; LP {lp.seconds:.2f} s")
    for k, v in counts.items():
        print(f"  {LAB[k]}: {v} (connected outside E0: {sum(1 for X in nodes if cls[X] == k and conn[X])})")
    # Hasse diagram, layered by rank (longest chain from a minimal element)
    cov = {X: [Y for Y in nodes if Y != X and not X & ~Y
               and not any(Z not in (X, Y) and not X & ~Z and not Z & ~Y for Z in nodes)] for X in nodes}
    rank = {}
    for X in sorted(nodes, key=org_lp.popcount):
        rank[X] = 1 + max((rank[Y] for Y in nodes if Y != X and not Y & ~X), default=-1)
    levels = {}
    for X in nodes:
        levels.setdefault(rank[X], []).append(X)
    down = {X: [Y for Y in nodes if X in cov[Y]] for X in nodes}
    order = {lv: sorted(L, key=lambda X: (-org_lp.popcount(X), X)) for lv, L in levels.items()}
    pos = {}

    def place():
        for lv, L in order.items():
            for i, X in enumerate(L):
                pos[X] = i - (len(L) - 1) / 2
    place()
    top = max(levels)
    for _ in range(30):                     # barycentre sweeps, up then down
        for lv in range(1, top + 1):
            order[lv].sort(key=lambda X: sum(pos[Y] for Y in down[X]) / max(1, len(down[X])))
            place()
        for lv in range(top - 1, -1, -1):
            order[lv].sort(key=lambda X: sum(pos[Y] for Y in cov[X]) / max(1, len(cov[X])))
            place()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for X in nodes:
        for Y in cov[X]:
            ax.plot([pos[X], pos[Y]], [rank[X], rank[Y]], color="#9a9a9a", lw=0.45, alpha=0.7, zorder=1)
    for X in nodes:
        k = cls[X]
        big = k[0] == "irr"
        ax.scatter([pos[X]], [rank[X]], s=95 if big else 34, zorder=3,
                   facecolors=COL[k] if conn[X] else "white", edgecolors="black" if big else COL[k],
                   linewidths=0.9 if big else 1.2)
    h = [Line2D([], [], marker="o", ls="", markersize=9 if k[0] == "irr" else 6, markerfacecolor=COL[k],
                markeredgecolor="black" if k[0] == "irr" else COL[k], label=f"{LAB[k]} ({counts[k]})")
         for k in [("irr", True), ("irr", False), ("red", True), ("red", False)]]
    h.append(Line2D([], [], marker="o", ls="", markersize=6, markerfacecolor="white", markeredgecolor="#555555",
                    label="hollow: disconnected outside $E_\\emptyset$"))
    ax.legend(handles=h, loc="upper left", fontsize=7.5, frameon=False)
    ax.set_yticks(range(top + 1))
    ax.set_ylabel("rank in the Hasse diagram")
    ax.set_xticks([])
    for sp_ in ("top", "right", "bottom"):
        ax.spines[sp_].set_visible(False)
    fig.tight_layout()
    os.makedirs(os.path.join(PAPER, "figures"), exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(PAPER, "figures", f"two_bases_{name}.{ext}"), dpi=200)
    print("wrote", os.path.join(PAPER, "figures", f"two_bases_{name}.png"))


if __name__ == "__main__":
    main()
