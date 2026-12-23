"""
convert_methanosarcina_tables.py -- convert the Methanosarcina acetivorans GEM
(supplementary Excel of the iVS941 reconstruction, Maranas lab, exported tab by
tab into one text file) into pyCOT's text format.

Input: a text file with the tabs of the Excel sheet one after the other, each
introduced by a title line ("REACTIONS TAB", "EXCHANGE REACTIONS TAB",
"BIOMASS COMPOSITION TAB", ...). Three tabs are used:

  REACTIONS TAB           id <TAB> name <TAB> equation <TAB> category <TAB> ref
  EXCHANGE REACTIONS TAB  id <TAB> name <TAB> "[e] : ac <==>"
  BIOMASS COMPOSITION TAB amount <TAB> species <TAB> type   (decimal comma)

The equations come in three notations, all handled here:
  (a) "[c] : (2) accoa --> aacoa + coa"         one compartment for all;
  (b) "ac[e] + h[e] <==> ac[c] + h[c]"           compartment per species;
  (c) "16 atp + 4 h2o <=> 8 C05359 + ..."        KEGG rows (R0xxxx), no
      compartment (read as cytosol), plain coefficients, KEGG C-numbers for
      compounds outside the BiGG namespace.
Arrows: "-->" irreversible, "<==>" and "<=>" reversible, "<--" right to left.

Output conventions (the same as the BiGG and ModelSEED translations, so that
all networks are read identically):
  * a reversible reaction X becomes X_fwd and X_rev;
  * every coefficient is explicit;
  * species are written in BiGG style, <id>_<compartment>: "-L/-D/-R/-S/-M"
    becomes "__L" etc., "-T/-C" and numeric suffixes become "_T", "_2",
    "(b)" becomes "_b", superoxide "o2-" becomes "o2s". When iAF692 (the
    M. barkeri BiGG model) uses a spelling, that spelling is taken, so the
    two methanogens share names for shared metabolites;
  * reaction ids are kept, with characters outside [A-Za-z0-9_] replaced by
    "_" ("GK (adp)" -> "GK_adp", "EX_ac(e)" -> "EX_ac_e");
  * exchanges "[e] : s <==>" become EX_s_e_fwd: s_e =>  and  EX_s_e_rev: => s_e
    (as in the BiGG files; the analyses replace inflows by food scenarios);
  * the biomass reaction is built from the composition tab. The tab gives
    "x + 0.2024 atp" and "x h2o" with x the growth-associated maintenance; x is
    not given, and is set to 30, the value of iAF692's BIOMASS_Mb_30, with
    x adp + x pi + x h as products (option --gam).

Source errors corrected (listed in FIXES below, each printed when applied):
  RNF     "mphen2"            -> "mphenh2"   (reduced methanophenazine, the
                                              species HDR consumes)
  R00197, R00297 "lac-l"      -> "lac-L"
  R04979  "h20"               -> "h2o"
  R00017  "2h2o2"             -> "2 h2o2"
  CAM     "CO2[e] -- > H2CO3" -> "co2[e] --> h2co3"
  MRP     "h+na1[e]-->h[e]+na1" -> "h[c] + na1[e] --> h[e] + na1[c]"
  R00381  "C00039(n)", "(m)", "(n+m)" -> C00039_n, C00039_m, C00039_nm

Usage:
  python convert_methanosarcina_tables.py SOURCE.txt OUT.txt [--bigg iAF692.txt] [--gam 30]
"""
from __future__ import annotations

import argparse
import re
from collections import Counter

FIXES = {
    "RNF": [("mphen2 ", "mphenh2 ")],
    "R00197": [("lac-l", "lac-L")],
    "R00297": [("lac-l", "lac-L")],
    "R04979": [("h20", "h2o")],
    "R00017": [("2h2o2", "2 h2o2")],
    "CAM": [("CO2[e] -- > H2CO3", "co2[e] --> h2co3")],
    "MRP": [("h+na1[e]-->h[e]+na1", "h[c] + na1[e] --> h[e] + na1[c]")],
    "R00381": [("C00039(n+m)", "C00039_nm"), ("C00039(n)", "C00039_n"),
               ("C00039(m)", "C00039_m")],
}
SPECIAL = {"o2-": "o2s"}
ARROW = re.compile(r"\s*(<==>|<=>|<--|-->)\s*")
NUM = re.compile(r"^\(?(\d+(?:\.\d+)?)\)?$")


def read_tabs(path: str) -> dict[str, list[str]]:
    tabs, cur = {}, None
    with open(path, encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n").rstrip("\r")
            if line.strip().endswith(" TAB") and "\t" not in line:
                cur = line.strip()
                tabs[cur] = []
            elif cur is not None and line.strip():
                tabs[cur].append(line)
    return tabs


class Namer:
    """Source species id -> BiGG-style id (without compartment)."""

    def __init__(self, bigg_species: set[str]):
        self.known = bigg_species  # BiGG ids without compartment
        self.used_known = set()

    def __call__(self, s: str) -> str:
        if s in SPECIAL:
            return SPECIAL[s]
        s = re.sub(r"\((\w+)\)", r"_\1", s)
        if "-" not in s:
            cands = [s]
        else:
            base, suf = s.rsplit("-", 1)
            cands = [f"{base}__{suf}", f"{base}_{suf}"]
        for c in cands:
            if c in self.known:
                self.used_known.add(c)
                return c
        if "-" in s:
            base, suf = s.rsplit("-", 1)
            return f"{base}__{suf}" if suf in {"L", "D", "R", "S", "M"} else f"{base}_{suf}"
        return s


def parse_side(text: str, default_comp: str, name) -> list[tuple[str, str]]:
    out = []
    if not text.strip():
        return out
    for term in re.split(r"\s+\+\s+", text.strip()):
        toks = term.split()
        coef = "1"
        if len(toks) == 2 and NUM.match(toks[0]):
            coef = NUM.match(toks[0]).group(1)
            sp = toks[1]
        elif len(toks) == 1:
            sp = toks[0]
        else:
            raise ValueError(f"cannot parse term {term!r}")
        m = re.match(r"^(.+?)\[(\w)\]$", sp)
        comp = default_comp
        if m:
            sp, comp = m.group(1), m.group(2)
        out.append((coef, f"{name(sp)}_{comp}"))
    return out


def parse_equation(eq: str, name):
    eq = eq.strip()
    m = re.match(r"^\[(\w)\]\s*:\s*(.*)$", eq)
    comp, body = (m.group(1), m.group(2)) if m else ("c", eq)
    parts = ARROW.split(body)
    if len(parts) != 3:
        raise ValueError(f"no single arrow in {eq!r}")
    lhs, arrow, rhs = parts
    L, R = parse_side(lhs, comp, name), parse_side(rhs, comp, name)
    if arrow == "<--":
        return R, L, False
    return L, R, arrow in ("<==>", "<=>")


def side_str(side):
    return " + ".join(f"{c} {s}" for c, s in side)


def rid(x: str) -> str:
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9_]", "_", x.strip())).strip("_")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source")
    ap.add_argument("out")
    ap.add_argument("--bigg", default=None, help="a BiGG pyCOT file whose species spellings are preferred")
    ap.add_argument("--gam", type=float, default=30.0)
    a = ap.parse_args()

    known = set()
    if a.bigg:
        with open(a.bigg, encoding="utf-8") as f:
            for line in f:
                body = line.split(";", 1)[0]
                for tok in re.findall(r"[A-Za-z0-9_]+_[a-z]\b", body.split(":", 1)[-1]):
                    known.add(tok.rsplit("_", 1)[0])
    name = Namer(known)
    tabs = read_tabs(a.source)
    lines, ids, fixes_done = [], Counter(), []

    def emit(r_id, comment, L, R, rev):
        if rev:
            lines.append(f"{r_id}_fwd: {side_str(L)} => {side_str(R)}; {comment}")
            lines.append(f"{r_id}_rev: {side_str(R)} => {side_str(L)}; {comment} (reverse)")
        else:
            lines.append(f"{r_id}: {side_str(L)} => {side_str(R)}; {comment}")

    for line in tabs["REACTIONS TAB"][1:]:
        cols = line.split("\t")
        src_id, rname, eq = cols[0].strip(), cols[1].strip(), cols[2]
        for old, new in FIXES.get(src_id, []):
            if old in eq:
                eq = eq.replace(old, new)
                fixes_done.append(f"{src_id}: {old!r} -> {new!r}")
        L, R, rev = parse_equation(eq, name)
        r_id = rid(src_id)
        ids[r_id] += 1
        emit(r_id, f"{src_id}: {rname}", L, R, rev)

    for line in tabs["EXCHANGE REACTIONS TAB"][1:]:
        cols = line.split("\t")
        if len(cols) < 3:  # a stray "B" line at the end of the tab
            print(f"skipped exchange-tab line {line!r}")
            continue
        src_id, rname, eq = cols[0].strip(), cols[1].strip(), cols[2]
        L, R, rev = parse_equation(eq, name)
        r_id = rid(src_id)
        ids[r_id] += 1
        emit(r_id, f"{src_id}: {rname}", L, R, rev)

    bio = []
    for line in tabs["BIOMASS COMPOSITION TAB"][1:]:
        cols = line.split("\t")
        amt, sp = cols[0].strip(), cols[1].strip()
        if sp == "atp":
            amt = f"{a.gam + float(amt.split('+')[1].strip()):g}"
        elif sp == "h2o":
            amt = f"{a.gam:g}"
        else:
            amt = f"{float(amt.replace(',', '.')):g}"
        bio.append((amt, f"{name(sp)}_c"))
    g = f"{a.gam:g}"
    lines.append(f"BIOMASS: {side_str(bio)} => {g} adp_c + {g} pi_c + {g} h_c; "
                 f"biomass from the composition tab (GAM x = {g}, as in iAF692)")
    ids["BIOMASS"] += 1

    dup = [k for k, v in ids.items() if v > 1]
    if dup:
        raise SystemExit(f"duplicate reaction ids: {dup}")
    with open(a.out, "w", encoding="utf-8") as f:
        f.write("# Methanosarcina acetivorans iVS941 (Maranas lab), converted by\n")
        f.write("# projects/COT_Endosymbiosis/real_data/convert_methanosarcina_tables.py\n")
        f.write("\n".join(lines) + "\n")

    species = set()
    for ln in lines:
        body = ln.split(";", 1)[0].split(":", 1)[1]
        species.update(re.findall(r"\b\d+(?:\.\d+)? (\S+)", body))
    print(f"table rows -> {len(lines)} pyCOT reactions; {len(species)} species "
          f"({sum(1 for s in species if s.endswith('_e'))} extracellular)")
    print(f"spellings taken from the BiGG reference: {len(name.used_known)}")
    print("fixes applied:")
    for x in fixes_done:
        print("   ", x)


if __name__ == "__main__":
    main()
