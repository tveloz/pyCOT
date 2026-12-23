"""
convert_modelseed_table.py -- convert a KBase/ModelSEED reaction table into
pyCOT's text format.

Input format (the file sent for Paracoccus denitrificans Pd1222, the GEM of
Bordel et al. 2024): it is NOT SBML. It is the tab-separated reaction table
that KBase exports, with old-Mac line endings (CR only) and four columns

    Reaction id <TAB> Reaction name <TAB> stoichiometry <TAB> Genes

where the stoichiometry is written in ModelSEED compound IDs, e.g.

    cpd00002_c0 + cpd00033_c0 --> cpd00008_c0 + 2.0 cpd00067_c0

with three direction symbols:
    -->   irreversible, left to right
    <=>   reversible (both directions in one line)
    <--   irreversible, right to left
and exchange reactions with an empty side ("cpd00106_e0 --> ").

Output conventions (the same as projects/Generative_Structure_Orgs/scripts/
bigg_to_pycot.py, so that BiGG and ModelSEED networks are read identically):
  * a reversible reaction  X: A <=> B  becomes two lines X_fwd: A => B and
    X_rev: B => A;
  * X: A <-- B  becomes one line X: B => A;
  * every coefficient is written explicitly ("1 cpd00002_c0"), because the
    pyCOT parser would otherwise read a leading digit of a species name as a
    coefficient (not an issue for cpd IDs, but kept for uniformity);
  * the comment after ';' is "<original id>: <reaction name>", with
    "(reverse)" for the _rev copy;
  * species names are kept exactly (ModelSEED IDs, plus the three tokens
    without compartment that the model uses: PHB, PHV, N2O).

The exchange directions are written as they stand in the table. They encode
the model's default medium (e.g. glucose is "cpd00027_e0 -->", export only);
the analyses never use them as food: they replace every inflow by an explicit
food scenario (endosymbiosis_irreducibles.py, food_scenarios.py).

If the ModelSEED alias table and the folder of compound shards are given
(both from github.com/ModelSEED/ModelSEEDDatabase: Biochemistry/Aliases/
Unique_ModelSEED_Compound_Aliases.txt and Biochemistry/compound_NN.tsv), a
species table <out>_species.tsv is also written: id, ModelSEED name, BiGG IDs
(from the alias table), compartment. It is needed to write interface
reactions between this network and BiGG networks, whose IDs differ.

Usage
-----
    python convert_modelseed_table.py IN.txt OUT.txt [ALIASES.txt COMPOUND_SHARD_DIR]
"""
from __future__ import annotations

import re
import sys

_DIRS = ("<=>", "-->", "<--")


def _fmt_coef(c: str) -> str:
    x = float(c)
    return str(int(x)) if x == int(x) else repr(x)


def _parse_side(side: str) -> list[tuple[str, str]]:
    out = []
    side = side.strip()
    if not side:
        return out
    for term in side.split(" + "):
        parts = term.split()
        if len(parts) == 1:
            out.append(("1", parts[0]))
        elif len(parts) == 2:
            out.append((_fmt_coef(parts[0]), parts[1]))
        else:
            raise ValueError(f"cannot parse term {term!r}")
    return out


def _fmt_side(terms) -> str:
    return " + ".join(f"{c} {s}" for c, s in terms)


def parse_table(path: str) -> list[dict]:
    with open(path, "r", encoding="utf-8", newline=None) as fh:  # CR -> \n
        lines = fh.read().split("\n")
    header = lines[0].split("\t")
    assert header[:3] == ["Reaction id", "Reaction name", "stoichiometry"], header
    rows = []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        rid, name, stoich, genes = (ln.split("\t") + ["", "", "", ""])[:4]
        found = [d for d in _DIRS if f" {d} " in f" {stoich} "]
        if len(found) != 1:
            raise ValueError(f"{rid}: direction not unique in {stoich!r}")
        d = found[0]
        lhs, rhs = stoich.split(d, 1)
        rows.append({"id": rid.strip(), "name": name.strip(), "dir": d,
                     "lhs": _parse_side(lhs), "rhs": _parse_side(rhs),
                     "genes": genes.strip().rstrip(";")})
    return rows


def to_pycot_lines(rows) -> list[str]:
    out = []
    for r in rows:
        rid, nm = r["id"], r["name"] or r["id"]
        if re.search(r"[:;\s]", rid):
            raise ValueError(f"reaction id {rid!r} not usable as a pyCOT name")
        if r["dir"] == "-->":
            out.append(f"{rid}: {_fmt_side(r['lhs'])} => {_fmt_side(r['rhs'])}; {rid}: {nm}")
        elif r["dir"] == "<--":
            out.append(f"{rid}: {_fmt_side(r['rhs'])} => {_fmt_side(r['lhs'])}; {rid}: {nm}")
        else:
            out.append(f"{rid}_fwd: {_fmt_side(r['lhs'])} => {_fmt_side(r['rhs'])}; {rid}: {nm}")
            out.append(f"{rid}_rev: {_fmt_side(r['rhs'])} => {_fmt_side(r['lhs'])}; {rid} (reverse): {nm}")
    return out


def species_table(rows, aliases_path: str, names_path: str) -> list[tuple[str, str, str, str]]:
    """(id, name, BiGG ids, compartment) for every species of the network."""
    bigg: dict[str, set[str]] = {}
    with open(aliases_path, encoding="utf-8") as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 3 and p[2].startswith("BiGG"):
                bigg.setdefault(p[0], set()).add(p[1])
    # canonical names: column "name" of the ModelSEEDDatabase compound shards
    # (Biochemistry/compound_NN.tsv); names_path is the folder holding them.
    import glob
    import os
    names: dict[str, str] = {}
    for shard in sorted(glob.glob(os.path.join(names_path, "compound_*.tsv"))):
        if shard.endswith(".provenance.tsv"):
            continue
        with open(shard, encoding="utf-8") as fh:
            cols = next(fh).rstrip("\n").split("\t")
            i_id, i_nm = cols.index("id"), cols.index("name")
            for ln in fh:
                p = ln.rstrip("\n").split("\t")
                if len(p) > i_nm:
                    names[p[i_id]] = p[i_nm]
    sp = sorted({s for r in rows for side in ("lhs", "rhs") for _, s in r[side]})
    out = []
    for s in sp:
        m = re.match(r"^(cpd\d{5})_([a-z])0$", s)
        if m:
            base, comp = m.group(1), m.group(2)
            out.append((s, names.get(base, ""), ",".join(sorted(bigg.get(base, ()))), comp))
        else:
            out.append((s, "", "", ""))
    return out


def main(argv):
    src, dst = argv[1], argv[2]
    rows = parse_table(src)
    lines = to_pycot_lines(rows)
    n_rev = sum(r["dir"] == "<=>" for r in rows)
    head = [f"# Converted by convert_modelseed_table.py from {src.replace(chr(92), '/').split('/')[-1]}",
            f"# {len(rows)} reactions in the table ({n_rev} reversible, split into _fwd/_rev): "
            f"{len(lines)} irreversible reactions.",
            "# Species are ModelSEED compound IDs (cpdNNNNN_c0 cytosol, _e0 extracellular);",
            "# see the _species.tsv file next to this one for names and BiGG IDs."]
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(head + lines) + "\n")
    print(f"wrote {dst}: {len(rows)} table reactions -> {len(lines)} pyCOT reactions "
          f"({n_rev} reversible split)")
    if len(argv) >= 5:
        tab = species_table(rows, argv[3], argv[4])
        sp_path = dst[:-4] + "_species.tsv"
        with open(sp_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("id\tname\tbigg\tcompartment\n")
            for t in tab:
                fh.write("\t".join(t) + "\n")
        print(f"wrote {sp_path}: {len(tab)} species, "
              f"{sum(1 for t in tab if t[1])} named, {sum(1 for t in tab if t[2])} with BiGG IDs")


if __name__ == "__main__":
    main(sys.argv)
