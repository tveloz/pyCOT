"""fig_media_hasse.py -- inclusion (Hasse) diagram of the largest organizations
O*(medium) of one model, media with the same organization merged; edges are
covers labelled with the species gained.

    python fig_media_hasse.py <model> [--cytosol]
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))
import graphviz
from pyCOT.visualization.hasse import _ensure_dot

LABEL = {"salts_only": "salts + O2 (no carbon)", "glc_aer": "glucose, O2", "glc_anaer": "glucose, no O2",
         "glyc_aer": "glycerol, O2", "ac_aer": "acetate, O2", "succ_aer": "succinate, O2",
         "glyc_fum_anaer": "glycerol + fumarate, no O2", "glc_no3_anaer": "glucose + nitrate, no O2",
         "rich_aer": "glucose, O2, amino acids,\nnucleosides, vitamins"}

model = sys.argv[1]
cyt = "--cytosol" in sys.argv
R = json.load(open(os.path.join(HERE, "outputs", "media", f"{model}.json")))
S = {m: frozenset(x for x in v["species"] if (x.endswith("_c") or not cyt)) for m, v in R.items() if v.get("species")}
groups = {}
for m, s in S.items():
    groups.setdefault(s, []).append(m)
nodes = list(groups)
covers = [(a, b) for a in nodes for b in nodes if a < b and not any(a < c < b for c in nodes)]
_ensure_dot()
g = graphviz.Digraph(format="png", graph_attr={"rankdir": "BT", "dpi": "160", "fontname": "Helvetica",
                                               "label": f"{model}: largest organization per medium"
                                               + (" (cytosolic species)" if cyt else "")
                                               + "\nlines = inclusion covers, labelled with the species gained",
                                               "labelloc": "t", "fontsize": "13"},
                     node_attr={"shape": "box", "style": "rounded,filled", "fontname": "Helvetica", "fontsize": "11"},
                     edge_attr={"dir": "none", "fontname": "Helvetica", "fontsize": "9", "color": "#666666"})
ids = {s: f"n{i}" for i, s in enumerate(nodes)}
for s, ms in groups.items():
    grows = R[ms[0]].get("grows")
    g.node(ids[s], f"{len(s)} species\n" + "\n".join(LABEL.get(m, m) for m in ms)
           + ("" if grows else "\n(biomass not included)"),
           fillcolor="#d9ecd9" if grows else "#eeeeee", color="#257de0" if grows else "#999999")
for a, b in covers:
    gain = sorted(b - a)
    shown = gain[:28]
    txt = ",\n".join(", ".join(shown[i:i + 4]) for i in range(0, len(shown), 4))
    txt += f"\n... (+{len(gain) - 28})" if len(gain) > 28 else ""
    g.edge(ids[a], ids[b], label=f" +{len(gain)}: {txt}")
out = os.path.join(HERE, "outputs", "figures", f"media_hasse_{model}{'_cytosol' if cyt else ''}")
g.render(out, cleanup=True)
print(out + ".png")
