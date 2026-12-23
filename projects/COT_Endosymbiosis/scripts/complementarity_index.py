"""
complementarity_index.py -- endosymbiotic novelty and complementarity
against the metabolic similarity of host and symbiont; organizations gained
and lost; environments that favour the merger.

Hypothesis (co-author): two metabolisms that are too different exchange too
little to create anything; two that are too similar have nothing to offer each
other; in between, the merger shows emergent organizations.

For every run of run_endosymbiosis.py (../outputs/runs/*/summary.json with a
"similarity" entry), with Irr(M) the irreducible semi-organizations of the
merger and Org(M) those of them that are organizations (LP):

  similarity      Jaccard index of the metabolites of host and symbiont,
                  compartments ignored: over the whole models (all) or over the
                  maximal semi-organization of each partner alone (live)
  novelty         nu  = |novel| / |Irr(M)|            (SSM)
                  nu  = |novel and org| / |Org(M)|    (SM)
  metabolic novelty  the same with novel_metabolic (a novel reaction that is
                  chemistry inside one compartment, not only transport)
  complementarity kappa = |interdependent| / |Irr(M)|, and over Org(M)
  synergy         sigma = nu + kappa
  losses          share of a partner's irreducible organizations that no
                  organization of the merger contains (gain_loss_env.py)
  kept with the partner  share of a partner's organizations that survive only
                  together with reactions of the other side

Writes in ../outputs/runs/:
  complementarity_index.csv / .png   rows SSM / SM; columns metabolic novelty,
                                     novelty, complementarity, synergy
  gain_loss.png                      gained, lost (host, symbiont), kept only
                                     with the partner
  environment_summary.csv            per metabolite and reading (cytosol /
                                     external): conversions of hybrid
                                     irreducibles into organizations that keep
                                     the dependence, that replace the partner,
                                     and conversions in the partners alone
x = similarity of the live metabolisms; only points above zero are labelled.

Run:  python complementarity_index.py [--x all|live]
"""
from __future__ import annotations

import csv
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

_here = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.normpath(os.path.join(_here, "..", "outputs", "runs"))

# reference categorical palette (dataviz skill), slots 1-3 for the three sweep
# hosts, a neutral grey for the hand-made cases of RUNS
HOST_STYLE = {"S_cerevisiae_iMM904": ("#257de0", "o", "host S. cerevisiae iMM904"),
              "M_barkeri_iAF692": ("#f47230", "s", "host M. barkeri iAF692"),
              "E_coli_iML1515": ("#00b894", "D", "host E. coli iML1515")}
OTHER_STYLE = ("#8a9199", "^", "other cases (own media)")
TEXT, TEXT2, GRID = "#222222", "#5f6368", "#eeeeee"


def short(label: str) -> str:
    """'E. coli iML1515' -> 'iML1515' (the model id identifies the organism)."""
    return label.split()[-1].strip("()") if label else "?"


def style_of(r):
    return HOST_STYLE.get(r["host"], OTHER_STYLE) if r["scenario"] == "standard" else OTHER_STYLE


def collect() -> list[dict]:
    rows = []
    for p in sorted(glob.glob(os.path.join(RUNS, "*", "summary.json"))):
        with open(p, encoding="utf-8") as fh:
            s = json.load(fh)
        if "similarity" not in s or "pair" not in s:
            continue
        c = s.get("classes", {})
        n_irr = s["merged"]["irr"]["n"]
        org = s.get("organizations") or {}
        n_org = s["merged"].get("irr_organizations")
        r = {"host": s["pair"]["host"], "symbiont": s["pair"]["symbiont"],
             "scenario": s["pair"]["scenario"], "symbiont_label": s["pair"]["symbiont_label"],
             "jaccard_all": s["similarity"]["all"]["jaccard"],
             "jaccard_live": s["similarity"]["live"]["jaccard"],
             "irr_merged": n_irr, "novel": c.get("novel", 0),
             "novel_metabolic": s.get("classes_novel_metabolic", 0),
             "interdependent": c.get("interdependent", 0), "juxtaposed": c.get("juxtaposed", 0),
             "lp_mode": s.get("lp_mode", "none"), "org_merged": n_org,
             "org_novel": org.get("novel"), "org_novel_metabolic": s.get("organizations_novel_metabolic"),
             "org_interdependent": org.get("interdependent"), "org_juxtaposed": org.get("juxtaposed"),
             "complete": s["host"]["complete"] and s["symbiont"]["complete"] and s["merged"]["complete"]}
        f = lambda a, b: round(a / b, 4) if b else 0.0
        r["nu_SSM"] = f(r["novel"], n_irr)
        r["nu_met_SSM"] = f(r["novel_metabolic"], n_irr)
        r["kappa_SSM"] = f(r["interdependent"], n_irr)
        r["sigma_SSM"] = round(r["nu_SSM"] + r["kappa_SSM"], 4)
        if r["lp_mode"] == "all" and n_org is not None:
            r["nu_SM"] = f(r["org_novel"] or 0, n_org)
            r["nu_met_SM"] = f(r["org_novel_metabolic"] or 0, n_org)
            r["kappa_SM"] = f(r["org_interdependent"] or 0, n_org)
            r["sigma_SM"] = round(r["nu_SM"] + r["kappa_SM"], 4)
        if "fates_host" in s:
            for side, key, n in (("host", "fates_host", s["host"].get("irr_organizations") or 0),
                                 ("symb", "fates_symb", s["symbiont"].get("irr_organizations") or 0)):
                fc = s[key]
                for fate in ("kept_autonomous", "kept_with_partner", "rescued", "lost", "undecided", "not_in_M"):
                    r[f"{side}_{fate}"] = fc.get(fate, 0)
                r[f"{side}_orgs"] = n
                r[f"loss_{side}"] = f(fc.get("lost", 0), n)
                r[f"kept_partner_{side}"] = f(fc.get("kept_with_partner", 0) + fc.get("rescued", 0), n)
            es = s["env_screen"]["merger"]
            hyb = {k: v for k, v in es["cytosol"].items() if k.split(":")[0] in ("novel", "interdependent")}
            n_h = sum(hyb.values())
            r["hybrid_nonSM"] = n_h
            r["hybrid_env_cytosol"] = f(sum(v for k, v in hyb.items() if k.endswith(":environment")), n_h)
            hx = {k: v for k, v in es["external"].items() if k.split(":")[0] in ("novel", "interdependent")}
            r["hybrid_env_external"] = f(sum(v for k, v in hx.items() if k.endswith(":environment")), n_h)
        rows.append(r)
    return rows


def write_csv(rows, path):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _scatter(ax, rows, xkey, k):
    for r in rows:
        if k not in r:
            continue
        color, marker, _ = style_of(r)
        ax.scatter(r[xkey], r[k], s=46, marker=marker, color=color, edgecolors="white",
                   linewidths=1.2, zorder=3)
        if r[k] > 0:            # selective labels: the points above zero
            ax.annotate(short(r["symbiont_label"]), (r[xkey], r[k]), xytext=(4, 3),
                        textcoords="offset points", fontsize=6.5, color=TEXT2)


def _axes_style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#cccccc")
    ax.tick_params(colors=TEXT2, labelsize=8)
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _legend(fig):
    handles = [Line2D([], [], marker=m, linestyle="", color=c, markersize=8, label=lab)
               for c, m, lab in list(HOST_STYLE.values()) + [OTHER_STYLE]]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9)


def _xlabel(xkey):
    return f"similarity of host and symbiont (Jaccard, {xkey.split('_')[1]} metabolites)"


def plot(rows, path, xkey="jaccard_live"):
    cols = [("nu_met", "metabolic novelty"), ("nu", "novelty"), ("kappa", "complementarity"),
            ("sigma", "synergy = novelty + complementarity")]
    fams = [("SSM", "share of Irr(M)"), ("SM", "share of Org(M)")]
    fig, axes = plt.subplots(2, 4, figsize=(21, 9.5), sharex=True)
    for i, (fam, ylab) in enumerate(fams):
        for j, (key, title) in enumerate(cols):
            ax = axes[i][j]
            _scatter(ax, rows, xkey, f"{key}_{fam}")
            ax.set_title(f"{fam}: {title}", loc="left", fontsize=10, color=TEXT)
            if j == 0:
                ax.set_ylabel(ylab, color=TEXT2, fontsize=9)
            if i == 1:
                ax.set_xlabel(_xlabel(xkey), color=TEXT2, fontsize=9)
            _axes_style(ax)
    _legend(fig)
    fig.suptitle("Emergence in the merger against the similarity of the partners "
                 "(labels: symbiont model)", fontsize=12, color=TEXT, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return path


def plot_gain_loss(rows, path, xkey="jaccard_live"):
    """Gains (emergent organizations) and losses (partner organizations no
    organization of the merger contains) against similarity."""
    rows = [r for r in rows if "loss_host" in r]
    panels = [("sigma_SM", "gained: emergent organizations", "share of Org(M)"),
              ("loss_host", "lost: host organizations", "share of the host's organizations"),
              ("loss_symb", "lost: symbiont organizations", "share of the symbiont's organizations"),
              ("kept_partner_host", "host organizations kept only with the symbiont",
               "share of the host's organizations")]
    fig, axes = plt.subplots(1, 4, figsize=(21, 5.4), sharex=True)
    for ax, (k, title, ylab) in zip(axes, panels):
        _scatter(ax, rows, xkey, k)
        ax.set_title(title, loc="left", fontsize=10, color=TEXT)
        ax.set_ylabel(ylab, color=TEXT2, fontsize=9)
        ax.set_xlabel(_xlabel(xkey), color=TEXT2, fontsize=9)
        _axes_style(ax)
    _legend(fig)
    fig.suptitle("Organizations gained and lost in the merger (irreducible organizations, LP)",
                 fontsize=12, color=TEXT, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 0.95))
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return path


def env_summary(path):
    """Sum env_species.csv over the runs: per metabolite and reading, hybrid
    conversions keeping / replacing the dependence, conversions in the
    partners alone, and the number of runs with a dependence-keeping
    conversion."""
    agg = {}
    for p in sorted(glob.glob(os.path.join(RUNS, "*", "env_species.csv"))):
        if os.path.getsize(p) == 0:
            continue
        run = os.path.basename(os.path.dirname(p))
        with open(p, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                a = agg.setdefault((r["metabolite"], r["reading"]),
                                   {"metabolite": r["metabolite"], "reading": r["reading"], "runs_keeps": 0,
                                    "hybrid_keeps": 0, "hybrid_replaces": 0, "juxtaposed": 0, "solo": 0,
                                    "hosts": set()})
                for k in ("hybrid_keeps", "hybrid_replaces", "juxtaposed", "solo"):
                    a[k] += int(r[k])
                if int(r["hybrid_keeps"]) > 0:
                    a["runs_keeps"] += 1
                    a["hosts"].add(run.split("__")[0])
    out = sorted(agg.values(), key=lambda a: (a["reading"], -a["runs_keeps"], -a["hybrid_keeps"]))
    for a in out:
        a["hosts"] = " ".join(sorted(a["hosts"]))
    if out:
        write_csv(out, path)
    return out


def main():
    xkey = "jaccard_all" if "--x" in sys.argv and sys.argv[sys.argv.index("--x") + 1] == "all" \
        else "jaccard_live"
    rows = collect()
    if not rows:
        print("no run with a similarity entry yet")
        return
    write_csv(rows, os.path.join(RUNS, "complementarity_index.csv"))
    p = plot(rows, os.path.join(RUNS, "complementarity_index.png"), xkey)
    print(f"{len(rows)} runs -> {p}")
    if any("loss_host" in r for r in rows):
        print("->", plot_gain_loss(rows, os.path.join(RUNS, "gain_loss.png"), xkey))
        env = env_summary(os.path.join(RUNS, "environment_summary.csv"))
        for rd in ("cytosol", "external"):
            top = [a for a in env if a["reading"] == rd][:12]
            print(f"  {rd}: " + ", ".join(f"{a['metabolite']}({a['runs_keeps']} runs)" for a in top))
    for r in sorted(rows, key=lambda r: (r["host"], r[xkey])):
        sm = f"  SM nu_met {r.get('nu_met_SM', '-')} nu {r.get('nu_SM', '-')} kappa {r.get('kappa_SM', '-')}" \
            if "nu_SM" in r else ""
        print(f"{r['host'][:22]:22} {r['symbiont'][:26]:26} J={r[xkey]:.3f}  SSM nu_met {r['nu_met_SSM']:.3f} "
              f"nu {r['nu_SSM']:.3f} kappa {r['kappa_SSM']:.3f}{sm}")


if __name__ == "__main__":
    main()
