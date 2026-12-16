"""fig_k12.py -- composition of the largest organization O* on M9 glucose
(aerobic) along the K-12 reconstructions: species reachable from the medium
(clos(medium)), overproducible species outside it (autocatalytic), and
species of fragile circuits (conserved carrier pools), with the circuit labels."""
import json, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = ["e_coli_core", "iJR904", "iAF1260", "iJO1366", "iML1515"]
C = {"medium": "#257de0", "auto": "#f47230", "circ": "#00b894"}
rows = []
for m in MODELS:
    r = json.load(open(os.path.join(HERE, "outputs", "records", f"{m}__glc_aer.json")))
    g = r["greatest"]
    circ = sum(c["size"] for c in g["circuits"])
    inflow = g["F"] - g["F_not_inflow"]
    labels = sorted({l for c in g["circuits"] for l in c["labels"]})
    rows.append((m, g["size"], inflow, g["F_not_inflow"], circ, len(g["circuits"]), labels))
fig, ax = plt.subplots(figsize=(11, 4.8), dpi=160)
for i, (m, n, a, b, c, k, labels) in enumerate(rows):
    y = len(rows) - 1 - i
    left = 0
    for val, key in ((a, "medium"), (b, "auto"), (c, "circ")):
        w = 100 * val / n
        ax.barh(y, w, left=left, height=0.62, color=C[key], edgecolor="white", linewidth=2)
        if w > 4:
            ax.text(left + w / 2, y, str(val), ha="center", va="center", fontsize=8, color="white")
        elif val:
            ax.text(left + w / 2, y + 0.42, str(val), ha="center", va="bottom", fontsize=7, color="#333333")
        left += w
    txt = ", ".join(labels)
    if len(txt) > 40:
        cut = txt[:40].rfind(",")
        txt = txt[:cut + 1] + "\n" + txt[cut + 2:]
    ax.text(101.5, y, f"{k} circuit{'s' if k > 1 else ''}:\n{txt}", va="center", fontsize=8, color="#333333")
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([f"{m}\n|O*| = {n}" for m, n, *_ in rows][::-1], fontsize=9)
ax.set_xlim(0, 100)
ax.set_xlabel("share of the species of the largest organization O* (%)", fontsize=9)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=C["medium"], label="reachable from the medium (inflow closure)"),
                   Patch(color=C["auto"], label="overproducible, not reachable: autocatalytic"),
                   Patch(color=C["circ"], label="fragile circuits: conserved, self-maintaining pools")],
          loc="upper left", bbox_to_anchor=(0.0, -0.16), ncol=2, fontsize=8, frameon=False)
ax.set_title("Largest organization O* on M9 glucose (aerobic) along the K-12 reconstructions",
             fontsize=10, loc="left")
fig.subplots_adjust(left=0.12, right=0.68, top=0.92, bottom=0.25)
out = os.path.join(HERE, "outputs", "figures", "k12_composition.png")
fig.savefig(out)
print(out)
