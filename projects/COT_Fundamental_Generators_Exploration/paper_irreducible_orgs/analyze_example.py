"""Irreducible semi-organizations of a reaction network (Algorithm 1 of main.tex).

Two modes:

  --trace  (default for networks with <= 60 reactions)
      Full trace of the pipeline on a small network: ERCs, maximal SO, minimal
      producers, Min(E) for every ERC, irreducibles with lower cover and
      novelty, typed joins, the whole lattice of connected SOs with direct LP
      organization status, a 3-join test and the cover relation.

  --quick  (default above 60 reactions)
      Compute only: ERCs -> maximal SO -> Algorithm 1 (one shared search) ->
      irreducibles. Prints timings and a table of the irreducibles; never
      builds the whole lattice, so it runs on genome-scale networks.

Optional outputs (both modes):
  --orgs               LP self-maintenance test on every irreducible
                       (which irreducibles are organizations)
  --html-irr FILE      interactive Hasse diagram of the irreducibles
                       (containment cover relation; green = organization if
                       --orgs, squares = elementary)
  --html-erc FILE      interactive ERC hierarchy; ERCs that are novel in some
                       irreducible are highlighted, dead ERCs drawn dark
  --synergies          add fundamental synergies/complementarities to
                       --html-erc (slow on large networks)

Examples:
  python analyze_example.py                                 # worked example of Section 2.7
  python analyze_example.py ../../../data/biochemical_databases/BiGG/bigg_e_coli_core.txt \
         --orgs --html-irr core_irr.html --html-erc core_erc.html
  python analyze_example.py ../../../data/biochemical_databases/BiGG/bigg_iML1515.txt --list 20
"""
import argparse
import os
import sys
import time
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.normpath(os.path.join(HERE, ".."))
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
for p in (PROJ, os.path.join(REPO, "src")):
    sys.path.insert(0, p)

from pyCOT.io.functions import read_txt                                          # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata                   # noqa: E402
from pyCOT.analysis.organizations.erc import compute_ercs                        # noqa: E402
from pyCOT.analysis.organizations.hierarchy import build_hierarchy               # noqa: E402
from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,  # noqa: E402
                                                     max_semiorganization_species)
from pyCOT.analysis.organizations.self_maintenance import check_self_maintenance  # noqa: E402
from gen_v2.engine import minimal_sos_shared, irreducible_sos                     # noqa: E402

TRACE_MAX_REACTIONS = 60


class in_dir_of:
    """pyvis copies its lib/ folder into the working directory and the HTML
    refers to it by a relative path: write the HTML from its own folder."""
    def __init__(self, path):
        self.dir = os.path.dirname(os.path.abspath(path))

    def __enter__(self):
        self.old = os.getcwd()
        os.makedirs(self.dir, exist_ok=True)
        os.chdir(self.dir)

    def __exit__(self, *exc):
        os.chdir(self.old)


def popcount(m):
    return bin(m).count("1")


# --------------------------------------------------------------------------
# Fast pipeline: ERCs -> maximal SO -> Algorithm 1 -> irreducibles
# --------------------------------------------------------------------------
def compute(rn, budget_s=None):
    T = {}
    t0 = time.perf_counter()
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    g = SimpleNamespace(n=len(ercs), species_mask=[e.species_mask for e in ercs],
                        req_mask=[e.req_mask for e in ercs], prod_mask=[e.prod_mask for e in ercs],
                        descendants=hier.descendants)
    act, _ = compute_max_semiorganization(ercs)
    alive = max_semiorganization_species(ercs, act) | rn.E0_mask
    t1 = time.perf_counter()
    R = minimal_sos_shared(g, ercs, alive_mask=alive, time_budget_s=budget_s)
    t2 = time.perf_counter()
    T.update(ercs=t1 - t0, search=t2 - t1)
    if not R["complete"]:
        return SimpleNamespace(complete=False, ercs=ercs, hier=hier, alive=alive, act=act, R=R, T=T)
    I = irreducible_sos(R["sos"], R["close"], bottom=rn.E0_mask)
    T["irr"] = time.perf_counter() - t2
    e0 = rn.E0_mask
    irr = sorted((x for x in I["irreducible"] if x & ~e0), key=lambda m: (popcount(m), m))
    # novelty of X: ERCs contained in X but not in its lower cover J(X)
    novel = {X: [i for i, e in enumerate(ercs)
                 if e.species_mask & ~e0 and not e.species_mask & ~X
                 and e.species_mask & ~I["lower_cover"][X]]
             for X in irr}
    return SimpleNamespace(complete=True, ercs=ercs, hier=hier, alive=alive, act=act, R=R, I=I,
                           irr=irr, elementary=set(I["elementary"]), novel=novel, T=T)


def organization_status(rn_obj, rn, masks):
    """X -> True/False: is the semi-organization X self-maintaining (LP)?"""
    names_of = {s.name: s for s in rn_obj.species()}
    out = {}
    for k, X in enumerate(masks):
        sp = [names_of[n] for n in rn.bitset_to_names(X | rn.E0_mask)]
        out[X] = bool(check_self_maintenance(sp, rn_obj)[0])
        if len(masks) > 50 and (k + 1) % 50 == 0:
            print(f"  LP {k + 1}/{len(masks)}", flush=True)
    return out


def cover_relation(masks, bottom):
    """Hasse covers among masks (plus the bottom): child -> [parents]."""
    nodes = sorted(set(masks) | {bottom}, key=lambda m: (popcount(m), m))
    covers = {}
    for x in nodes:
        found = []
        for y in nodes:                       # increasing size: covers come first
            if y != x and not x & ~y and not any(not z & ~y for z in found):
                found.append(y)
        covers[x] = found
    return nodes, covers


# --------------------------------------------------------------------------
# Visualizations
# --------------------------------------------------------------------------
def html_irreducibles(rn, res, org, out_path, max_names=12):
    from pyvis.network import Network
    e0 = rn.E0_mask
    nodes, covers = cover_relation(res.irr, e0)
    rank = {}
    for x in nodes:                          # longest chain from the bottom
        below = [y for y in nodes if y != x and not y & ~x]
        rank[x] = 1 + max((rank[y] for y in below), default=-1)
    idx = {X: k for k, X in enumerate(res.irr)}
    net = Network(height="850px", width="100%", directed=True, notebook=False, bgcolor="#ffffff")
    net.set_options("""{"layout": {"hierarchical": {"enabled": true, "direction": "DU",
        "sortMethod": "directed", "levelSeparation": 120, "nodeSpacing": 90}},
        "physics": {"enabled": false},
        "interaction": {"hover": true, "navigationButtons": true, "keyboard": true}}""")

    def names(m):
        n = rn.bitset_to_names(m)
        return ", ".join(n[:max_names]) + (f", ... (+{len(n) - max_names})" if len(n) > max_names else "")

    net.add_node("bottom", label="E_inflow" if e0 else "{}", level=0, shape="dot", color="#566573", size=12,
                 title=f"bottom: inflow closure E_inflow ({popcount(e0)} species)\n{names(e0)}")
    for X in res.irr:
        J = res.I["lower_cover"][X]
        is_org = org.get(X)
        color = "#d0d3d4" if is_org is None else ("#27ae60" if is_org else "#e67e22")
        tip = (f"I{idx[X]}: {popcount(X & ~e0)} species beyond E_inflow\n"
               f"{'elementary' if X in res.elementary else 'non-elementary'}"
               + ("" if is_org is None else f", {'ORGANIZATION' if is_org else 'not self-maintaining'}")
               + f"\nnovel ERCs: {', '.join('E%d' % i for i in res.novel[X])}"
               f"\nnovel species (X minus J(X)): {names(X & ~J)}")
        net.add_node(idx[X], label=f"I{idx[X]} ({popcount(X & ~e0)})", level=rank[X],
                     shape="square" if X in res.elementary else "dot", color=color, size=16, title=tip)
    for x, ups in covers.items():
        for y in ups:
            net.add_edge("bottom" if x == e0 else idx[x], idx[y], color="#7f8c8d", arrows="to")
    net.write_html(out_path, open_browser=False, notebook=False)
    legend = ("Irreducible semi-organizations: arrows = containment cover; squares = elementary; "
              + ("green = organization, orange = not self-maintaining" if org else
                 "run with --orgs to colour organizations")
              + "; label = I&lt;k&gt; (number of species beyond E_inflow); hover for novelty.")
    with open(out_path, encoding="utf-8") as f:
        html = f.read()
    html = html.replace("<body>", f'<body><div style="font-family:sans-serif;padding:8px 14px;'
                                  f'background:#f4f4f4">{legend}</div>', 1)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    return out_path


def html_ercs(rn, res, out_path, synergies, max_nodes):
    from pyCOT.visualization.erc_hierarchy_viz import plot_erc_hierarchy
    ercs, hier = res.ercs, res.hier
    if synergies:
        from pyCOT.analysis.organizations.synergy import compute_synergies_basis_first
        from pyCOT.analysis.organizations.complementarity import compute_complementarities
        syn = compute_synergies_basis_first(ercs, hier)
        comp = compute_complementarities(ercs, hier, syn)
    else:
        syn = comp = SimpleNamespace(fundamental=[])
    e0_index = next((i for i, e in enumerate(ercs) if rn.E0_mask and e.species_mask == rn.E0_mask), None)
    novel = sorted({i for v in res.novel.values() for i in v}) if res.complete else []
    dead = sorted(set(range(len(ercs))) - set(res.act) - ({e0_index} if e0_index is not None else set()))
    return plot_erc_hierarchy(ercs, hier, syn, comp, out_path, highlight_ercs=novel,
                              highlight_label="novel in an irreducible semi-organization",
                              max_nodes=max_nodes, show_synergy=synergies, show_complementarity=synergies,
                              title="ERC hierarchy (green: novel ERCs of irreducibles; dark: dead)",
                              e0_index=e0_index, rn_data=rn, dead_ercs=dead)


# --------------------------------------------------------------------------
# Quick report
# --------------------------------------------------------------------------
def report(rn, res, org, n_list):
    e0 = rn.E0_mask
    S = lambda m: "{" + ",".join(rn.bitset_to_names(m & ~e0)) + "}" if m & ~e0 else "E_inflow"
    print(f"ERCs: {len(res.ercs)} (live in the maximal SO: {len(res.act)}; E_inflow is "
          f"{'present' if e0 else 'empty'}), maximal SO: {popcount(res.alive)} species")
    print(f"time: ERCs + maximal SO {res.T['ercs']:.3f} s | Algorithm 1 {res.T['search']:.3f} s"
          + (f" | irreducibles {res.T['irr']:.3f} s" if res.complete else ""))
    if not res.complete:
        print("Algorithm 1 stopped at the time budget; increase --budget.")
        return
    print(f"minimal SOs: {sum(1 for x in res.R['sos'] if x & ~e0)} | irreducible: {len(res.irr)} "
          f"(elementary {len(res.elementary)})"
          + (f" | organizations among them: {sum(org.values())}" if org else ""))
    rows = res.irr if n_list is None else res.irr[:n_list]
    print(f"\n{'k':>4} {'size':>5} {'elem':>4} {'org':>4}  novel ERCs / species")
    for k, X in enumerate(rows):
        nov_sp = rn.bitset_to_names(X & ~res.I["lower_cover"][X] & ~e0)
        sp_txt = ",".join(nov_sp[:8]) + (f",...(+{len(nov_sp) - 8})" if len(nov_sp) > 8 else "")
        o = "-" if X not in org else ("yes" if org[X] else "no")
        print(f"{k:>4} {popcount(X & ~e0):>5} {'yes' if X in res.elementary else 'no':>4} {o:>4}  "
              f"{','.join('E%d' % i for i in res.novel[X])}  [{sp_txt}]")
    if len(rows) < len(res.irr):
        print(f"  ... {len(res.irr) - len(rows)} more (use --list 0 for all)")


# --------------------------------------------------------------------------
# Full trace (small networks only)
# --------------------------------------------------------------------------
def trace(rn_obj, rn):
    import itertools
    import random
    from pyCOT.analysis.organizations.synergy import compute_synergies_basis_first
    from pyCOT.analysis.organizations.complementarity import compute_complementarities
    from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph
    from gen_v2.engine import (explore_requirement_directed, minimal_sos_per_erc, JoinTyper,
                               join_lattice, minimal_producers)
    e0 = rn.E0_mask
    S = lambda m: "{" + ",".join(rn.bitset_to_names(m & ~e0)) + "}" if m & ~e0 else "E_inflow"
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    syn = compute_synergies_basis_first(ercs, hier)
    comp = compute_complementarities(ercs, hier, syn)
    g = FundamentalGraph(ercs, hier, syn, comp)

    print("E_inflow (inflow closure):", rn.bitset_to_names(e0))
    print("\nERCs")
    for i, e in enumerate(ercs):
        rx = [rn.reaction_names[r] for r in e.reaction_indices]
        print(f"  E{i}: {S(e.species_mask):<22} reactions={rx}  req={S(e.req_mask)}  prod={S(e.prod_mask)}  "
              f"P-ERC={e.is_persistent()}  parents={hier.parents[i]}")

    act, rounds = compute_max_semiorganization(ercs)
    alive = max_semiorganization_species(ercs, act) | e0
    print(f"\nmaximal SO: {S(alive)}   dead ERCs: {sorted(set(range(len(ercs))) - act)}   rounds={rounds}")
    mp = minimal_producers(g, alive)
    print("minimal producers of required species:")
    req_all = 0
    for i in act:
        req_all |= ercs[i].req_mask
    for sbit in range(rn.n_species):
        if req_all >> sbit & 1:
            print(f"  {rn.species_names[sbit]}: {['E%d' % i for i in mp.get(sbit, [])]}")

    M = minimal_sos_per_erc(g, ercs, alive_mask=alive)
    print("\ncompletion stats:", M["stats"])
    for E, mins in sorted(M["minimal"].items()):
        print(f"  Min(E{E}) = {[S(x) for x in sorted(mins, key=lambda m: (popcount(m), m))]}")

    I = irreducible_sos(M["sos"], M["close"], bottom=e0)
    print("\nirreducible:")
    for X in I["irreducible"]:
        nov = [i for i in range(g.n) if g.species_mask[i] & ~X == 0 and g.species_mask[i] & ~I["lower_cover"][X]]
        print(f"  {S(X):<24} elementary={X in I['elementary']}  J={S(I['lower_cover'][X])}  "
              f"novelty={['E%d' % i for i in nov]}")
    print("reducible minimal SOs:", [S(x) for x in I["reducible"]])

    def SM(X):
        names = set(rn.bitset_to_names(X | e0))
        return bool(check_self_maintenance([s for s in rn_obj.species() if s.name in names], rn_obj)[0])

    typer = JoinTyper(rn, M["close"])
    F = sorted(M["sos"], key=popcount)
    print("\ntyped joins among minimal SOs (F):")
    for i, a in enumerate(F):
        for b in F[i + 1:]:
            kind, J, w = typer.classify(a, b)
            if kind in ("nested",):
                continue
            print(f"  {S(a):<22} v {S(b):<22} -> {kind:<10} join={S(J):<26} witness={S(w)}  "
                  f"ORG: {SM(a)},{SM(b)} -> {SM(J) if kind != 'disjoint' else '-'}")

    full = explore_requirement_directed(g, ercs, alive_mask=alive)
    JL = join_lattice(M["sos"], typer, org_of=SM)
    print(f"\nfull lattice (search): {len(full.all_so_masks)} SOs; by joins: {len(JL['sos'])}; equal: "
          f"{set(full.all_so_masks) == JL['sos']}; LP calls with rules: {JL['lp_calls']}")
    for X in sorted(JL["sos"], key=lambda m: (popcount(m), m)):
        tag = ("ELEM" if X in I["elementary"] else "IRR" if X in I["irreducible"] else
               "bottom" if not X & ~e0 else JL["join_kind"].get(X))
        print(f"  {S(X):<30} {tag:<10} ORG={SM(X)}  rule-ORG={JL['org'].get(X)}")

    # 3-join test: irreducibles X, Y, Z whose triple join fires reactions that
    # no pairwise join fires, R(X v Y v Z) ⊋ R(X v Y) ∪ R(X v Z) ∪ R(Y v Z).
    MAX_TRIES = 200
    irr = sorted(I["irreducible"], key=lambda m: (popcount(m), m))
    triples = list(itertools.combinations(irr, 3))
    if len(triples) > MAX_TRIES:
        triples = random.Random(0).sample(triples, MAX_TRIES)
    print(f"\n3-join test ({len(irr)} irreducibles, {len(triples)} triples tried):")
    found = None
    for X, Y, Z in triples:
        pair_R = typer.R(M["close"](X | Y)) | typer.R(M["close"](X | Z)) | typer.R(M["close"](Y | Z))
        XYZ = M["close"](X | Y | Z)
        new3 = typer.R(XYZ) - pair_R
        if new3:
            found = (X, Y, Z, XYZ, new3)
            break
    if found is None:
        print(f"  after {len(triples)} tries no tripartite case was found")
    else:
        X, Y, Z, XYZ, new3 = found
        print(f"  tripartite case: X={S(X)}  Y={S(Y)}  Z={S(Z)}")
        for a, b in ((X, Y), (X, Z), (Y, Z)):
            kind, J, w = typer.classify(a, b)
            print(f"    {S(a)} v {S(b)} -> {kind}, join {S(J)}, witness {S(w)}")
        print(f"    X v Y v Z = {S(XYZ)}")
        print(f"    reactions firing only in the triple join: {sorted(rn.reaction_names[r] for r in new3)}")
        print("    i.e. these reactions need species from all three irreducibles; no pair of them suffices.")

    # cover relation of the lattice (for the figure)
    L = [x for x in JL["sos"] if x & ~e0]
    print("\ncover relation (child -> parent):")
    for x in sorted(L, key=popcount):
        ups = [y for y in L if y != x and x & ~y == 0]
        covers = [y for y in ups if not any(z != y and z != x and x & ~z == 0 and z & ~y == 0 for z in ups)]
        print(f"  {S(x)} -> {[S(y) for y in covers]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("network", nargs="?", default=os.path.join(HERE, "example_network.txt"),
                    help="reaction network in pyCOT .txt format (default: the worked example)")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--trace", action="store_true", help="full step-by-step trace (small networks)")
    mode.add_argument("--quick", action="store_true", help="compute irreducibles only (any size)")
    ap.add_argument("--orgs", action="store_true", help="LP test: which irreducibles are organizations")
    ap.add_argument("--html-irr", metavar="FILE", help="write the Hasse diagram of the irreducibles")
    ap.add_argument("--html-erc", metavar="FILE", help="write the ERC hierarchy")
    ap.add_argument("--synergies", action="store_true", help="overlay synergies/complementarities in --html-erc")
    ap.add_argument("--max-nodes", type=int, default=250, help="node cap for --html-erc (default 250)")
    ap.add_argument("--list", type=int, default=30, metavar="N",
                    help="irreducibles to print in --quick (0 = all, default 30)")
    ap.add_argument("--budget", type=float, default=None, metavar="S", help="time budget for Algorithm 1 (s)")
    a = ap.parse_args()

    rn_obj = read_txt(a.network)
    rn = build_rndata(rn_obj, network_id=os.path.splitext(os.path.basename(a.network))[0])
    print(f"{a.network}\n{rn.n_species} species, {rn.n_reactions} reactions, "
          f"|E_inflow| = {popcount(rn.E0_mask)}\n")
    if a.trace or (not a.quick and rn.n_reactions <= TRACE_MAX_REACTIONS):
        trace(rn_obj, rn)
        print("\n" + "-" * 70 + "\nsummary\n")

    res = compute(rn, a.budget)
    org = {}
    if a.orgs and res.complete:
        print(f"LP self-maintenance on {len(res.irr)} irreducibles ...", flush=True)
        org = organization_status(rn_obj, rn, res.irr)
    report(rn, res, org, None if a.list == 0 else a.list)
    if a.html_irr and res.complete:
        out = os.path.abspath(a.html_irr)
        with in_dir_of(out):
            print("\nwrote", html_irreducibles(rn, res, org, out))
    if a.html_erc:
        out = os.path.abspath(a.html_erc)
        with in_dir_of(out):
            print("wrote", html_ercs(rn, res, out, a.synergies, a.max_nodes))


if __name__ == "__main__":
    main()
