"""Tables 2 and 3 of the paper, computed from the simulation outputs in outputs/modular/.

Table 2 (identity timescale)  <- identity_timescale.jsonl (medians over the instances), step7b_bits.jsonl
Table 3 (viability value of information, semantic information, affordances)
    Delta V_h, S                 <- step7b_bits.jsonl (phase-shift survival curve, periodic inflow)
    crossover / non-crossover    <- step1.jsonl, step2_kw.jsonl, step3a_kw.jsonl, step3b_kw.jsonl
    targeted scrambling losses   <- the same files (sigma = 0)
    affordances                  <- step7_affordances.jsonl (cells with criticality >= 1/2 / all cells)
Section 5.6 (presence and amount of semantic information against viability-critical affordances, Figure 5)
    Spearman correlations of Delta V_h and S with the number of critical pairs and with the number of windows
    at which the set of critical affordances changes, over the organizations with Delta V_h > 0

Usage:  python make_tables.py          prints both tables as LaTeX rows
        python make_tables.py --check  also compares every cell with paper/main_entropy.tex
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "outputs" / "modular"
TEX = HERE.parents[1] / "paper" / "main_entropy.tex"
PERIODIC, NOISY = "0.0|10.0", "0.05|100.0"


def load(name):
    return {r["key"]: r["result"] for r in (json.loads(l) for l in open(OUT / name)) if "result" in r}


# One row per organization of Table 3: (network, organization, setting, step7 key, step7 organization,
# file and key of the sigma = 0 experiment, organization in it, network label for the scrambling columns).
AB, PATH, COMPL, CUERM, CUE = r"$\modAB$", r"$\mods{ABC}{path}$", r"$\mods{ABC}{complete}$", \
    r"$\mods{AB}{cue,rm}$", r"$\mods{AB}{cue}$"
ROWS3 = [
    (AB, "$W$", "slow coupling", "mod1|slow1", "W", "step1.jsonl", "slow1|" + PERIODIC, "W"),
    (AB, "$W$", "I", "mod1|I", "W", "step1.jsonl", "c1|" + PERIODIC, "W"),
    (AB, "$W$", "II", "mod1|II", "W", "step1.jsonl", "c2|" + PERIODIC, "W"),
    (AB, "$W$", "III", "mod1|III", "W", "step1.jsonl", "c3|" + PERIODIC, "W"),
    (AB, "$W$", "IV", "mod1|IV", "W", "step1.jsonl", "c4|" + PERIODIC, "W"),
    (AB, "$W$", "V", "mod1|V", "W", "step1.jsonl", "c5|" + PERIODIC, "W"),
    (AB, "$W$", "VI", "mod1|VI", "W", "step1.jsonl", "c6|" + PERIODIC, "W"),
    (AB, "$W$", "$r=0.25$", "rvar|0.25", "W", "step2_kw.jsonl", "0.25|0.44|4.0|0.3|2.0|" + PERIODIC, "W"),
    (AB, "$W$", "$r=0.5$", "rvar|0.5", "W", "step2_kw.jsonl", "0.5|0.44|2.0|0.1|1.0|" + PERIODIC, "W"),
    (AB, "$W$", "$r=2$", "rvar|2.0", "W", "step2_kw.jsonl", "2.0|0.44|2.0|0.3|0.5|" + PERIODIC, "W"),
    (AB, "$W$", "$r=4$", "rvar|4.0", "W", "step2_kw.jsonl", "4.0|0.44|2.0|0.1|2.0|" + PERIODIC, "W"),
    (PATH, "$W_{AB}$", r"$\kappa=0.5$", "lattice|chain_0.5", "AB", None, None, None),
    (PATH, "$W_{ABC}$", r"$\kappa=0.5$", "lattice|chain_0.5", "ABC", "step3b_kw.jsonl",
     "chain|1.05|0.5|0.03|1.0|" + PERIODIC, "ABC"),
    (PATH, "$W_{ABC}$", r"$\kappa=1$", "lattice|chain_1", "ABC", "step3b_kw.jsonl",
     "chain|1.05|1.0|0.1|2.0|" + PERIODIC, "ABC"),
    (COMPL, "$W_{ABC}$", r"$\kappa=0.5$", "lattice|tri_0.5", "ABC", "step3b_kw.jsonl",
     "tri|1.05|0.5|0.03|1.0|" + PERIODIC, "ABC"),
    (COMPL, "$W_{ABC}$", r"$\kappa=1$", "lattice|tri_1", "ABC", "step3b_kw.jsonl",
     "tri|1.05|1.0|0.03|2.0|" + PERIODIC, "ABC"),
    (COMPL, "$W_{ABC}$", r"$\kappa=2$", "lattice|tri_2", "ABC", "step3b_kw.jsonl",
     "tri|1.05|2.0|0.1|2.0|" + PERIODIC, "ABC"),
    (CUERM, "$W$", r"VI, $\delta=0.56$", "cue|VI", "W", "step3a_kw.jsonl",
     "0.56|c6|-0.25|0.3|0.3|cue|" + PERIODIC, "W"),
    (CUERM, "$W$", r"slow coupling, $\delta=0.56$", "cue|slow", "W", "step3a_kw.jsonl",
     "0.56|slow|-0.25|0.3|0.3|cue|" + PERIODIC, "W"),
    (CUE, "$W$", r"VI, $\delta=0.6$", "cue|VI_0.6", "W", "step3a_kw.jsonl",
     "0.6|c6|0.5|0.3|0.0|cue|" + PERIODIC, "W"),
]

# Table 2: (network, organization, setting, identity_timescale setting, organization, step7 key)
ROWS2 = [
    (AB, "$W$", "slow coupling", "s1_slow1", "W", "mod1|slow1"),
    (AB, "$W$", "III", "s1_c3", "W", "mod1|III"),
    (AB, "$W$", "VI", "s1_c6", "W", "mod1|VI"),
    (AB, "$W$", "$r=0.25$", "s2_0.25_0.44_4.0_0.3_2.0", "W", "rvar|0.25"),
    (AB, "$W$", "$r=2$", "s2_2.0_0.44_2.0_0.3_0.5", "W", "rvar|2.0"),
    (PATH, "$W_{AB}$", r"$\kappa=0.5$", "s3b_chain_1.05_0.5_0.03_1.0", "AB", "lattice|chain_0.5"),
    (PATH, "$W_{ABC}$", r"$\kappa=0.5$", "s3b_chain_1.05_0.5_0.03_1.0", "ABC", "lattice|chain_0.5"),
    (PATH, "$W_{ABC}$", r"$\kappa=1$", "s3b_chain_1.05_1.0_0.1_2.0", "ABC", "lattice|chain_1"),
    (COMPL, "$W_{ABC}$", r"$\kappa=0.5$", "s3b_tri_1.05_0.5_0.03_1.0", "ABC", "lattice|tri_0.5"),
    (COMPL, "$W_{ABC}$", r"$\kappa=2$", "s3b_tri_1.05_2.0_0.1_2.0", "ABC", "lattice|tri_2"),
    (CUERM, "$W$", r"VI, $\delta=0.56$", "s3a_0.56_c6_-0.25_0.3_0.3", "W", "cue|VI"),
    (CUERM, "$W$", r"slow coupling, $\delta=0.56$", "s3a_0.56_slow_-0.25_0.3_0.3", "W", "cue|slow"),
    (CUE, "$W$", r"VI, $\delta=0.6$", "s3a_0.6_c6_0.5_0.3_0.0", "W", "cue|VI_0.6"),
]


def f2(x):
    return f"{x:.2f}".replace("-0.00", "0.00")


def scrambling(o):
    """-> (concentrations, inflows): losses of viability under targeted scrambling."""
    if "L_swap" in o:                                   # two modules: autocatalysts AB; coupling species K
        return f"{f2(o['L_swap']['AB'])}; {f2(o['L_swap']['K'])}", ""
    e = o["L_extra"]
    if "cue" in e:                                       # cue networks: AB, K; cue inflows, resource inflows
        return f"{f2(e['AB'])}; {f2(e['K'])}", f"{f2(e['cue'])}; {f2(e['R'])}"
    return f"{f2(e['modules'])}; {f2(e['couplers'])}", ""


def table3():
    bits, aff = load("step7b_bits.jsonl"), load("step7_affordances.jsonl")
    kw = {f: load(f) for f in ("step1.jsonl", "step2_kw.jsonl", "step3a_kw.jsonl", "step3b_kw.jsonl")}
    out, prev = [], None
    for net, org, sett, k7, o7, f, key, okw in ROWS3:
        b, a = bits[k7][o7], aff[k7][o7]
        crit = int((np.asarray(a["relevant"]) >= 0.5).sum())
        cells = int(np.asarray(a["relevant"]).size)
        if f is None:
            pairs = conc = infl = ""
        else:
            o = kw[f][key][okw]
            pr = o["pairs"]
            pairs = f"{pr['matching']}/{pr['complementarity']}"
            conc, infl = scrambling(o)
        cells_ = [net if net != prev else "", org, sett, f2(b["dV"]), f"{b['S_bits']:.0f}", pairs, conc, infl,
                  f"{crit}/{cells}"]
        prev = net
        out.append(cells_)
    return out


def table2():
    it, bits = load("identity_timescale.jsonl"), load("step7b_bits.jsonl")
    out, prev = [], None
    for net, org, sett, s, o, k7 in ROWS2:
        p, n = it[f"{s}|{PERIODIC}"][o], it[f"{s}|{NOISY}"][o]
        eta = p["eta_at_P"]["median"]
        cells_ = [net if net != prev else "", org, sett, f2(bits[k7][o]["dV"]),
                  "$<$0.001" if eta < 0.001 else f"{eta:.3f}",
                  f2(p["tau_periods"]["0.1"]["median"]), f2(p["tau_periods"]["0.2"]["median"]),
                  f2(p["pass_share"]["0.125"]["0.1"]), f2(n["tau_periods"]["0.1"]["median"])]
        prev = net
        out.append(cells_)
    return out


def affordance_statistics():
    from scipy.stats import spearmanr
    bits, aff = load("step7b_bits.jsonl"), load("step7_affordances.jsonl")
    pos, zero = [], []
    for r in ROWS3:
        b = bits[r[3]][r[4]]
        B = np.asarray(aff[r[3]][r[4]]["relevant"]) >= 0.5          # affordances x windows
        n_crit = int(B.sum())
        changes = sum(not np.array_equal(B[:, w], B[:, (w + 1) % B.shape[1]]) for w in range(B.shape[1]))
        (pos if b["dV"] > 0.005 else zero).append((b["dV"], b["S_bits"], n_crit, changes))
    print(f"% Section 5.6: {len(zero)} organizations with Delta V_h = 0, critical pairs {[z[2] for z in zero]}; "
          f"{len(pos)} with Delta V_h > 0, least number of critical pairs {min(p[2] for p in pos)}")
    dv, S, nc, ch = (np.array(c) for c in zip(*pos))
    for xn, x in (("critical pairs", nc), ("changes of the critical set", ch)):
        for yn, y in (("Delta V_h", dv), ("S", S)):
            r = spearmanr(y, x)
            print(f"%   Spearman {yn} vs {xn}: rho = {r.statistic:.2f}, p = {r.pvalue:.3f}")


def tex_rows(label):
    """Data rows of the tabular with the given label in the paper, as lists of cells."""
    s = TEX.read_text(encoding="utf8")
    i = s.index(r"\label{" + label + "}")
    body = s[s.index(r"\midrule", i) + len(r"\midrule"):s.index(r"\bottomrule", i)]
    body = re.sub(r"\\addlinespace\[[^]]*\]", "", body)
    return [[c.strip() for c in r.split("&")] for r in body.split(r"\\") if r.strip()]


def main():
    check = "--check" in sys.argv
    bad = 0
    for name, label, rows in (("Table 2", "tab:idscale", table2()), ("Table 3", "tab:modular", table3())):
        print(f"% {name} ({label})")
        for r in rows:
            print(" & ".join(r) + r"\\")
        if check:
            ref = tex_rows(label)
            for i, (r, t) in enumerate(zip(rows, ref)):
                for j, (x, y) in enumerate(zip(r, t)):
                    if j > 0 and x != y:                 # column 0: network label, typeset once per group
                        bad += 1
                        print(f"  MISMATCH {name} row {i + 1} col {j + 1}: computed {x!r}, paper {y!r}")
            if len(rows) != len(ref):
                bad += 1
                print(f"  MISMATCH {name}: {len(rows)} computed rows, {len(ref)} in the paper")
        print()
    affordance_statistics()
    if check:
        print("all cells agree with the paper" if bad == 0 else f"{bad} cells differ from the paper")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
