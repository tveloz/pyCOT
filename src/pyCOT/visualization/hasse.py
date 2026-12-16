"""
hasse.py -- Hasse diagrams of families of semi-organizations / organizations,
drawn with Graphviz (dot).

A Hasse diagram draws X above Y, joined by a line, exactly when Y is a
lower cover of X in the family (Y strictly inside X, no member of the family
in between). Nothing else is drawn: no line between comparable sets that are
linked by a path, no line between sets that are not comparable. Rows are
heights (length of the longest chain below the node in the family); dot
places the nodes of a row to reduce crossings.

Node label
  first line   id, number of species (E_inflow included), and markers:
               [irr]  irreducible semi-organization (Irr of the paper)
               [j-irr] join-irreducible organization: not the join of the
                      organizations strictly inside it
  second line  "+ ..." the species of X that are not in the join of its
               lower covers in the drawn family (for a minimal node: all
               its species outside E_inflow); "= join" when there are none
  optional bar the decomposition X = E | F | D1 | D2 ... of the
               Decomposition Theorem (E_inflow is counted in F), cell widths
               proportional to sizes, labelled when the label fits; a
               circuit that is not self-maintaining along its path has a
               red border.
Border: thick = [irr]; double = [j-irr].
Fill: green = organization, grey = semi-organization that is not one.

Public API
----------
org_irreducible(result) -> list[int]
plot_hasse(result, out_path, *, family="organizations", decomposition=None, ...)
hasse_digraph(...) -> graphviz.Digraph (for custom rendering)
"""
from __future__ import annotations

import html
import os
import shutil

from pyCOT.analysis.organizations.irreducibles import cover_relation, heights, popcount

_GV_DIRS = [r"C:\Program Files\Graphviz\bin", r"C:\Program Files (x86)\Graphviz\bin"]
E_COLOR, F_COLOR = "#1b9e77", "#e6862b"
CIRCUIT_COLORS = ["#8e44ad", "#2e86c1", "#c0392b", "#16a085", "#d35400", "#7f8c8d"]
ORG_FILL, NONORG_FILL = "#e3f4e1", "#eeeeee"


def _ensure_dot():
    if shutil.which("dot"):
        return
    for d in _GV_DIRS:
        if os.path.exists(os.path.join(d, "dot.exe")):
            os.environ["PATH"] = d + os.pathsep + os.environ.get("PATH", "")
            return
    raise RuntimeError("Graphviz 'dot' not found: install Graphviz and put its bin folder on PATH")


def _bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def org_irreducible(result) -> list[int]:
    """
    Organizations that are not the join of the organizations strictly inside
    them. Every organization is the join of the members of this family it
    contains (by induction on size), so it generates all organizations by
    joins; it contains every irreducible semi-organization that is an
    organization, and may contain reducible semi-organizations whose lower
    semi-organizations are not all organizations.
    """
    orgs = sorted((o.species_mask for o in result.organizations), key=lambda m: (popcount(m), m))
    out = []
    for i, X in enumerate(orgs):
        U, below = 0, False
        for Y in orgs[:i]:
            if Y & ~X == 0:
                U |= Y
                below = True
        if not below or result.closure.close(U) != X:
            out.append(X)
    return out


def _names_line(names, max_names):
    if not names:
        return "= join of the sets below"
    shown = ", ".join(names[:max_names])
    more = f" (+{len(names) - max_names})" if len(names) > max_names else ""
    return "+ " + shown + more


def _bar_html(dec, width=150):
    segs = []
    if dec.E_mask:
        segs.append(("E", popcount(dec.E_mask), E_COLOR, False))
    if dec.F_mask:
        segs.append(("F", popcount(dec.F_mask), F_COLOR, False))
    for k, c in enumerate(sorted(dec.circuits, key=lambda c: -c.size())):
        segs.append((f"D{k + 1}", c.size(), CIRCUIT_COLORS[k % len(CIRCUIT_COLORS)],
                     not c.is_self_maintaining))
    tot = sum(s[1] for s in segs) or 1
    cells = []
    for lab, n, col, fail in segs:
        w = max(8, int(round(width * n / tot)))
        text = f"{lab} {n}"
        border = ' BORDER="2" COLOR="red"' if fail else ' BORDER="0"'
        inner = (f'<FONT POINT-SIZE="8" COLOR="white">{text}</FONT>'
                 if w >= 6 * len(text) + 4 else " ")      # label only if it fits
        cells.append(f'<TD BGCOLOR="{col}" WIDTH="{w}" HEIGHT="14" FIXEDSIZE="TRUE"{border}>'
                     f'{inner}</TD>')
    total = sum(int(c.split('WIDTH="')[1].split('"')[0]) for c in cells)
    return (f'<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" CELLPADDING="0" '
            f'WIDTH="{total}" FIXEDSIZE="TRUE"><TR>' + "".join(cells) + "</TR></TABLE>")


def hasse_digraph(masks, *, names_of, close, n_inflow=0, is_org=None, irr=(), jirr=(),
                  ids=None, decomposition=None, title="", max_names=6, compact=False):
    """
    Graphviz Digraph of the Hasse diagram of `masks` (quotiented species
    masks). names_of(mask) -> species names; close(mask) -> closure (to
    compute what a node adds to the join of its lower covers); is_org: mask
    -> bool or None; irr / jirr: masks marked [irr] / [j-irr]; ids: mask ->
    label; decomposition: mask -> DecompositionResult (adds the E|F|D bar).
    compact: one line per node (id and size) -- for large families.
    """
    from graphviz import Digraph
    _ensure_dot()
    cov = cover_relation(masks)
    h = heights(cov)
    nodes = sorted(cov, key=lambda m: (h[m], popcount(m), m))
    ids = ids or {X: f"{i}" for i, X in enumerate(nodes)}
    irr, jirr = set(irr), set(jirr)
    g = Digraph("hasse", format="png")
    g.attr(rankdir="BT", dpi="160", ranksep="0.45", nodesep="0.18", newrank="true",
           label=html.escape(title), labelloc="t", fontsize="16", fontname="Helvetica")
    g.attr("node", shape="box", style="rounded,filled", fontname="Helvetica", fontsize="10",
           margin="0.06,0.03")
    g.attr("edge", dir="none", color="#555555", penwidth="0.9")
    for k in sorted(set(h.values())):
        with g.subgraph() as sg:
            sg.attr(rank="same")
            for X in nodes:
                if h[X] != k:
                    continue
                tags = (" [irr]" if X in irr else "") + (" [j-irr]" if X in jirr else "")
                head = f"<B>{html.escape(str(ids[X]))}</B>  {popcount(X) + n_inflow} sp{tags}"
                rows = [f"<TR><TD>{head}</TD></TR>"]
                if not compact:
                    U = 0
                    for Y in cov[X]:
                        U |= Y
                    added = X & ~close(U) if cov[X] else X
                    rows.append(f'<TR><TD><FONT POINT-SIZE="8">'
                                f'{html.escape(_names_line(names_of(added), max_names))}</FONT></TD></TR>')
                    if decomposition is not None and X in decomposition:
                        rows.append(f"<TR><TD>{_bar_html(decomposition[X])}</TD></TR>")
                label = ('<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="1">' + "".join(rows)
                         + "</TABLE>>")
                org = is_org(X) if is_org else None
                fill = ORG_FILL if org else (NONORG_FILL if org is False else "white")
                pen = "2.0" if X in irr else "1.0"
                sg.node(str(X), label=label, fillcolor=fill, penwidth=pen,
                        peripheries="2" if X in jirr else "1")
    for X in nodes:
        for Y in cov[X]:
            g.edge(str(Y), str(X))
    return g


def plot_hasse(result, out_path, *, family="organizations", decomposition=None,
               title=None, max_names=6, compact=None):
    """
    Render a Hasse diagram from an OrganizationsResult (compute_organizations).

    family : "organizations"      all organizations
             "org_irreducible"    the join-irreducible organizations and the
                                  maximal ones (a generating family; the
                                  readable skeleton of large posets)
             "semiorganizations"  all listed semi-organizations
             "irreducibles"       the irreducible semi-organizations
             or an explicit list of masks.
    decomposition : {mask: DecompositionResult} to draw the E|F|D bars.
    out_path : file name; the extension (.png, .svg, .pdf) gives the format.
    Returns the path written.
    """
    jirr = org_irreducible(result)
    orgs = [o.species_mask for o in result.organizations]
    if family == "organizations":
        masks = orgs
    elif family == "org_irreducible":
        top = [X for X in orgs if not any(X != Z and X & ~Z == 0 for Z in orgs)]
        masks = sorted(set(jirr) | set(top))
    elif family == "semiorganizations":
        masks = [s.species_mask for s in result.semiorganizations]
    elif family == "irreducibles":
        masks = [s.species_mask for s in result.irreducibles]
    else:
        masks = list(family)
    by = result.by_mask()
    # stable ids: O<k> for organizations (k in size order), S<k> otherwise
    order = sorted(by, key=lambda m: (popcount(m), m))
    org_ids = {X: f"O{i}" for i, X in enumerate(sorted(orgs, key=lambda m: (popcount(m), m)))}
    ids = {X: org_ids.get(X, f"S{i}") for i, X in enumerate(order)}
    if title is None:
        extra = ""
        if family == "org_irreducible":
            extra = (f": {len(masks)} of {len(orgs)} organizations, the join-irreducible and "
                     f"maximal ones; every organization is a join of these")
        title = (f"{result.network_id or 'network'}: Hasse diagram of {family}{extra}\n"
                 f"(a line joins X above Y when Y is inside X and no drawn set lies in between)")
    if compact is None:
        compact = len(masks) > 60
    g = hasse_digraph(
        masks,
        names_of=lambda m: result.rn_data.bitset_to_names(m),
        close=result.closure.close,
        n_inflow=popcount(result.rn_data.E0_mask),
        is_org=lambda m: by[m].is_organization if m in by else None,
        irr=[s.species_mask for s in result.irreducibles], jirr=jirr, ids=ids,
        decomposition=decomposition, title=title, max_names=max_names, compact=compact,
    )
    stem, ext = os.path.splitext(out_path)
    g.format = (ext.lstrip(".") or "png").lower()
    os.makedirs(os.path.dirname(os.path.abspath(out_path)) or ".", exist_ok=True)
    return g.render(stem, cleanup=True)
