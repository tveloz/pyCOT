"""
endosymbiosis_figures.py -- pictures of the three organizational structures
(host alone, symbiont alone, merger) produced by run_case(...,
return_results=True) of endosymbiosis_irreducibles.py.

Each structure is the set Irr of irreducible semi-organizations, ordered by
inclusion, drawn as a Hasse diagram: one node per irreducible, an edge from X
to Y when Y covers X (X subset of Y with no irreducible in between), and a
bottom node E0 (the closure of the food). The level of a node is the length of
the longest chain from E0 up to it.

Two families are drawn, each in its own figure:
  SSM  all irreducible semi-organizations (closed, semi-self-maintaining);
  SM   those of them that are organizations (self-maintaining, LP); needs
       the LP on every irreducible (run_case(..., lp=True)). The order is
       inclusion restricted to the family, so an SM cover may skip SSM
       nodes that are not organizations.

  structures_SSM.png, structures_SM.png
                   the three Hasse diagrams side by side
                     host panel:     filled = the irreducible stays host-only in
                                     the merger (autonomous); hollow = its
                                     closure in the merger triggers symbiont
                                     reactions (absorbed)
                     symbiont panel: the same, for the symbiont
                     merger panel:   colour and marker = class (host, symbiont,
                                     juxtaposed, interdependent, novel)
  composition.png  number of irreducibles of each structure (SSM and SM), the
                   classes of Irr(M), and the size distributions
  {host,symbiont,merged}_{SSM,SM}.html
                   the same Hasse diagrams, interactive: hover a node for its
                   species beyond E0 and, in the merger, the novel reactions and
                   the species each side takes from the other
"""
from __future__ import annotations

import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

# reference categorical palette (dataviz skill), fixed order, never cycled
CLASS_STYLE = {                    # colour, marker
    "host": ("#257de0", "o"),
    "symbiont": ("#f47230", "s"),
    "juxtaposed": ("#00b894", "D"),
    "interdependent": ("#f2a600", "^"),
    "novel": ("#ee7fac", "*"),
}
MERGED_COLOR = "#6a4ce2"           # slot 7: the merger as an entity
BOTTOM_COLOR = "#566573"
EDGE_COLOR = "#9aa0a6"
TEXT = "#222222"
TEXT2 = "#5f6368"


def popcount(m: int) -> int:
    return bin(m).count("1")


# ----------------------------------------------------------------- layout
def hasse(masks, bottom: int):
    """Cover relation among masks plus the bottom. The engine stores the
    irreducibles without the E0 bits, so inclusion is tested on X | E0.
    Returns (nodes sorted by size, ups: node -> list of covering nodes), with
    nodes given as the original masks (the bottom as `bottom`)."""
    full = {m: m | bottom for m in masks}
    full[bottom] = bottom
    nodes = sorted(full, key=lambda m: (popcount(full[m]), m))
    ups = {}
    for i, x in enumerate(nodes):
        fx, found = full[x], []
        for y in nodes[i + 1:]:               # increasing size: covers come first
            fy = full[y]
            if fy != fx and not fx & ~fy and not any(not full[z] & ~fy for z in found):
                found.append(y)
        ups[x] = found
    return nodes, ups


def layered_layout(nodes, ups, bottom: int):
    """level = longest chain from the bottom; x by barycentre of the nodes
    below (one upward sweep), spread evenly on [0, 1] within each level."""
    downs = defaultdict(list)
    for x, ys in ups.items():
        for y in ys:
            downs[y].append(x)
    level = {}
    for x in nodes:                           # nodes are in a linear extension
        level[x] = 1 + max((level[d] for d in downs[x]), default=-1)
    by_level = defaultdict(list)
    for x in nodes:
        by_level[level[x]].append(x)
    pos = {}
    for lv in sorted(by_level):
        row = by_level[lv]
        if lv > 0:
            row.sort(key=lambda x: sum(pos[d][0] for d in downs[x]) / max(1, len(downs[x])))
        n = len(row)
        for k, x in enumerate(row):
            pos[x] = ((k + 0.5) / n if n > 1 else 0.5, lv)
    return pos, level


# ----------------------------------------------------------------- families
FAMILY_TEXT = {"SSM": "irreducible semi-organizations",
               "SM": "irreducible semi-organizations that are organizations (LP)"}


def keepers(R, family):
    """(keep_h, keep_s, keep_m): membership tests of the family in the three
    structures; None for SSM (everything), None triple if SM is unavailable."""
    if family == "SSM":
        return None, None, None
    if R.org_h is None or R.org_s is None:
        return None
    rows = _row_index(R)
    return (lambda X: R.org_h[X]), (lambda X: R.org_s[X]), (lambda X: bool(rows[X].get("organization")))


def _members(res, keep):
    return [X for X in res.irr if keep is None or keep(X)]


# ----------------------------------------------------------------- static figure
def _panel(ax, res, title, style_of, hollow_of=None, keep=None, family="SSM"):
    members = _members(res, keep)
    nodes, ups = hasse(members, res.e0)
    pos, level = layered_layout(nodes, ups, res.e0)
    segs = [(pos[x], pos[y]) for x, ys in ups.items() for y in ys]
    ax.add_collection(LineCollection(segs, colors=EDGE_COLOR, linewidths=0.35, alpha=0.35, zorder=1))
    groups = defaultdict(list)
    for X in members:
        cls = style_of(X)
        hollow = bool(hollow_of and hollow_of(X))
        groups[(cls, hollow)].append(pos[X])
    for (cls, hollow), pts in sorted(groups.items()):
        color, marker = CLASS_STYLE[cls]
        xs, ys = zip(*pts)
        ax.scatter(xs, ys, s=22 if marker != "*" else 40, marker=marker,
                   facecolors="white" if hollow else color, edgecolors=color,
                   linewidths=0.9, zorder=3)
    bx, by = pos[res.e0]
    ax.scatter([bx], [by], s=70, marker="s", color=BOTTOM_COLOR, zorder=4)
    ax.annotate(f"E0 ({popcount(res.e0)} sp.)", (bx, by), xytext=(6, -12),
                textcoords="offset points", fontsize=8, color=TEXT2)
    top = max(level.values()) if level else 0
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.8, top + 0.8)
    ax.set_xticks([])
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_ylabel("level (longest chain from E0)", color=TEXT2, fontsize=9)
    ax.tick_params(axis="y", colors=TEXT2, labelsize=8)
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color("#cccccc")
    if family == "SSM":
        stat = f"|Irr| = {len(res.irr)}  (elementary {len(res.elementary)})"
    else:
        stat = f"organizations: {len(members)} of |Irr| = {len(res.irr)}"
    ax.set_title(f"{title}\n{stat},  |E0| = {popcount(res.e0)}", fontsize=10, color=TEXT, loc="left")


def _row_index(R):
    """irreducible mask -> row of classify_irreducibles (same ordering)."""
    order = sorted(R.M.irr, key=lambda m: (popcount(m), m))
    return {X: R.rows[k] for k, X in enumerate(order)}


def plot_structures(R, labels, path, family="SSM"):
    """R: result of run_case(..., return_results=True); labels = (host, symbiont).
    family: 'SSM' or 'SM' (module doc). Returns the path, or None if the SM
    family is unavailable (no LP on the partners)."""
    ks = keepers(R, family)
    if ks is None:
        return None
    kh, ks_, km = ks
    rows = _row_index(R)
    fig, axes = plt.subplots(1, 3, figsize=(19, 8.5), gridspec_kw={"width_ratios": [1, 1, 1.5]})
    _panel(axes[0], R.H, f"Host alone: {labels[0]}", lambda X: "host",
           lambda X: R.status_h.get(X) == "absorbed", kh, family)
    _panel(axes[1], R.S, f"Symbiont alone: {labels[1]}", lambda X: "symbiont",
           lambda X: R.status_s.get(X) == "absorbed", ks_, family)
    _panel(axes[2], R.M, f"Merger: {labels[0]} + {labels[1]}", lambda X: rows[X]["class"],
           None, km, family)
    handles = [Line2D([], [], marker=m, linestyle="", markerfacecolor=c, markeredgecolor=c,
                      markersize=8 if m != "*" else 11, label=k) for k, (c, m) in CLASS_STYLE.items()]
    handles += [Line2D([], [], marker="o", linestyle="", markerfacecolor="white",
                       markeredgecolor=TEXT2, markersize=8,
                       label="hollow: absorbed (closure in the merger triggers the partner)"),
                Line2D([], [], marker="s", linestyle="", color=BOTTOM_COLOR, markersize=8,
                       label="E0 = closure of the food")]
    fig.legend(handles=handles, loc="lower center", ncol=7, frameon=False, fontsize=9)
    s = R.summary
    fig.suptitle(f"{family}: {FAMILY_TEXT[family]}, case {s['case']}  "
                 f"(edges: inclusion covers within the family)", fontsize=12, color=TEXT, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return path


def plot_composition(R, labels, path):
    """(a) how many irreducibles, SSM and SM, per structure; the merger split
    by class. (b) size distributions (species beyond E0), SSM solid, SM dashed."""
    rows = R.rows
    cls_order = list(CLASS_STYLE)
    has_sm = R.org_h is not None and R.org_s is not None
    sm_rows = [r for r in rows if r.get("organization")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 5.6), gridspec_kw={"width_ratios": [1.2, 1]})

    bars = [("host alone, SSM", len(R.H.irr), {"host": len(R.H.irr)}),
            ("host alone, SM", sum(R.org_h.values()) if has_sm else None,
             {"host": sum(R.org_h.values())} if has_sm else None),
            ("symbiont alone, SSM", len(R.S.irr), {"symbiont": len(R.S.irr)}),
            ("symbiont alone, SM", sum(R.org_s.values()) if has_sm else None,
             {"symbiont": sum(R.org_s.values())} if has_sm else None),
            ("merger, SSM", len(rows), {c: sum(r["class"] == c for r in rows) for c in cls_order}),
            ("merger, SM", len(sm_rows) if has_sm else None,
             {c: sum(r["class"] == c for r in sm_rows) for c in cls_order} if has_sm else None)]
    bars = [b for b in bars if b[1] is not None]
    seen = set()
    for k, (name, n, parts) in enumerate(bars):
        yy = len(bars) - 1 - k
        left = 0
        for c in cls_order:
            v = parts.get(c, 0)
            if v:
                lab = None
                if name.startswith("merger") and c not in seen:
                    lab, _ = c, seen.add(c)
                a1.barh(yy, v, left=left, color=CLASS_STYLE[c][0], height=0.6, edgecolor="white",
                        linewidth=1.5, alpha=1.0 if "SSM" in name else 0.65, label=lab)
                left += v
        a1.text(n, yy, f"  {n}", va="center", fontsize=9, color=TEXT)
    a1.set_yticks(list(range(len(bars)))[::-1], [b[0] for b in bars], fontsize=9)
    a1.set_xlabel("number of irreducibles (SSM: all; SM: those that are organizations)",
                  color=TEXT2, fontsize=9)
    a1.legend(title="classes of Irr(merger)", fontsize=8, title_fontsize=8, frameon=False,
              loc="lower right")
    a1.set_title(f"How many, and of which kind  (host {labels[0]}, symbiont {labels[1]})",
                 loc="left", fontsize=10, color=TEXT)

    for res, name, color, org in ((R.H, "host alone", CLASS_STYLE["host"][0], R.org_h),
                                  (R.S, "symbiont alone", CLASS_STYLE["symbiont"][0], R.org_s),
                                  (R.M, "merger", MERGED_COLOR,
                                   {X: bool(_row_index(R)[X].get("organization")) for X in R.M.irr})):
        for fam, ls, lw in (("SSM", "-", 2.0), ("SM", "--", 1.6)):
            if fam == "SM" and not has_sm:
                continue
            v = sorted(popcount(X & ~res.e0) for X in res.irr if fam == "SSM" or org[X])
            if v:
                ys = [(k + 1) / len(v) for k in range(len(v))]
                a2.step(v, ys, where="post", linestyle=ls, linewidth=lw, color=color,
                        label=f"{name}, {fam} (n {len(v)}, median {v[len(v) // 2]})")
    a2.set_xscale("log")
    a2.set_xlabel("species beyond E0 (log scale)", color=TEXT2, fontsize=9)
    a2.set_ylabel("fraction of irreducibles with at most this size", color=TEXT2, fontsize=9)
    a2.legend(frameon=False, fontsize=8, loc="lower right")
    a2.set_title("Sizes of the irreducibles (cumulative)", loc="left", fontsize=10, color=TEXT)
    for ax in (a1, a2):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=TEXT2, labelsize=8)
        ax.grid(axis="x", color="#eeeeee", linewidth=0.8)
        ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- interactive
def _short(names, k=15):
    names = sorted(names)
    return ", ".join(names[:k]) + (f", ... (+{len(names) - k})" if len(names) > k else "")


def html_structure(res, path, title, style_of, info_of, hollow_of=None, keep=None, family="SSM"):
    from pyvis.network import Network
    members = _members(res, keep)
    nodes, ups = hasse(members, res.e0)
    pos, level = layered_layout(nodes, ups, res.e0)
    W, H = 2400.0, 110.0
    net = Network(height="900px", width="100%", directed=True, bgcolor="#ffffff")
    net.set_options('{"physics": {"enabled": false}, "interaction": {"hover": true, '
                    '"navigationButtons": true, "keyboard": true}, '
                    '"edges": {"color": {"color": "#c0c4c8"}, "width": 0.5, "smooth": false}}')
    idx = {X: k for k, X in enumerate(sorted(res.irr, key=lambda m: (popcount(m), m)))}
    bx, by = pos[res.e0]
    net.add_node("E0", label="E0", x=bx * W, y=-by * H, color=BOTTOM_COLOR, shape="square", size=14,
                 title=f"E0: closure of the food ({popcount(res.e0)} species)\n{_short(res.names(0), 40)}")
    shapes = {"o": "dot", "s": "square", "D": "diamond", "^": "triangle", "*": "star"}
    for X in members:
        cls = style_of(X)
        color, marker = CLASS_STYLE[cls]
        hollow = bool(hollow_of and hollow_of(X))
        x, y = pos[X]
        beyond = res.names(X) - res.names(0)
        tip = (f"I{idx[X]}  [{cls}]  {len(beyond)} species beyond E0"
               f"{', elementary' if X in res.elementary else ''}\n" + info_of(X) +
               f"\nspecies beyond E0: {_short(beyond, 25)}")
        net.add_node(idx[X], label=f"I{idx[X]}", x=x * W, y=-y * H, shape=shapes[marker], size=10,
                     color={"background": "#ffffff" if hollow else color, "border": color},
                     borderWidth=2, title=tip, font={"size": 9, "color": TEXT2})
    for x, ys in ups.items():
        for y in ys:
            net.add_edge("E0" if x == res.e0 else idx[x], idx[y], arrows="")
    net.write_html(path, open_browser=False, notebook=False)
    with open(path, encoding="utf-8") as f:
        html = f.read()
    legend = (f"<b>{title}</b> &mdash; {family}: Hasse diagram of the {FAMILY_TEXT[family]} "
              f"(bottom: E0, the closure of the food; up = larger). Hover a node for its content. "
              f"Colours: blue host, orange symbiont, green juxtaposed, yellow interdependent, "
              f"pink star novel; hollow = absorbed in the merger.")
    html = html.replace("<body>", f'<body><div style="font-family:sans-serif;font-size:14px;'
                                  f'padding:8px 14px;background:#f4f4f4">{legend}</div>', 1)
    with open(path, "w", encoding="utf-8") as f:
        f.write(html)
    return path


def write_all(R, labels, out_dir):
    rows = _row_index(R)

    def info_m(X):
        r = rows[X]
        org = r.get("organization")
        head = "" if org is None else ("organization (LP)\n" if org else "not an organization (LP)\n")
        if r["side"] != "hybrid":
            return head + f"reactions beyond E0: {r['n_reactions_beyond_E0']}"
        parts = [head + f"reactions beyond E0: {r['n_host_rxn']} host, {r['n_symb_rxn']} symbiont, "
                 f"{r['n_iface_rxn']} interface"]
        for k, lab in (("novel_host_rxn", "host reactions not live in the host alone"),
                       ("novel_symb_rxn", "symbiont reactions not live in the symbiont alone"),
                       ("host_depends_on", "host side takes from the symbiont"),
                       ("symb_depends_on", "symbiont side takes from the host")):
            if r.get(k):
                parts.append(f"{lab}: {_short(r[k].split(), 12)}")
        return "\n".join(parts)

    def info_partner(status, org):
        def f(X):
            s = f"in the merger: {status.get(X, '?')}"
            if org is not None:
                s += "; organization (LP)" if org[X] else "; not an organization (LP)"
            return s
        return f

    # outputs of the earlier, SSM-only version of this module
    for old in ("structures.png", "host.html", "symbiont.html", "merged.html"):
        p = os.path.join(out_dir, old)
        if os.path.exists(p):
            os.remove(p)
    out = {"composition": plot_composition(R, labels, os.path.join(out_dir, "composition.png"))}
    for fam in ("SSM", "SM"):
        p = plot_structures(R, labels, os.path.join(out_dir, f"structures_{fam}.png"), fam)
        if p is None:
            continue
        out[f"structures_{fam}"] = p
        kh, ks, km = keepers(R, fam)
        try:
            out[f"host_{fam}_html"] = html_structure(
                R.H, os.path.join(out_dir, f"host_{fam}.html"), f"Host alone: {labels[0]}",
                lambda X: "host", info_partner(R.status_h, R.org_h),
                lambda X: R.status_h.get(X) == "absorbed", kh, fam)
            out[f"symbiont_{fam}_html"] = html_structure(
                R.S, os.path.join(out_dir, f"symbiont_{fam}.html"), f"Symbiont alone: {labels[1]}",
                lambda X: "symbiont", info_partner(R.status_s, R.org_s),
                lambda X: R.status_s.get(X) == "absorbed", ks, fam)
            out[f"merged_{fam}_html"] = html_structure(
                R.M, os.path.join(out_dir, f"merged_{fam}.html"), f"Merger: {labels[0]} + {labels[1]}",
                lambda X: rows[X]["class"], info_m, None, km, fam)
        except ImportError:
            print("pyvis not installed: interactive HTML skipped (pip install pyvis)")
    return out
