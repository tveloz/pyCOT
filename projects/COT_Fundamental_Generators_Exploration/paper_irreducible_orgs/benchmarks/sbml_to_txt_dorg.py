"""
sbml_to_txt_dorg.py -- converts BioModels SBML files into our .txt format
using the SBML reader of dorganalysis (reactionnetwork.SBML_to_RN, default
arguments, as in their iterate_over_DB.py), so that our algorithm and theirs
are run on exactly the same reactions: reactants and products of every SBML
reaction (modifiers ignored), plus a reverse reaction for every reversible one.

Missing SBML files are downloaded from BioModels
(https://www.ebi.ac.uk/biomodels/model/download/<ID>?filename=<ID>_url.xml).

Run with the interpreter that has python-libsbml, e.g. the dorganalysis venv:
  <venv-python> benchmarks/sbml_to_txt_dorg.py --dorg <dorganalysis/code>
        --sbml-dir <folder for .xml> --out-dir <folder for .txt> ID [ID ...]
"""
import argparse
import os
import sys
import urllib.request


def fmt(c):
    c = float(c)
    return str(int(c)) if c == int(c) else repr(c)


def side(species, stoich):
    return " + ".join(f"{fmt(c)} {s}" for s, c in zip(species, stoich))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dorg", required=True)
    ap.add_argument("--sbml-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("ids", nargs="+")
    a = ap.parse_args()
    sys.path.insert(0, a.dorg)
    from reactionnetwork import SBML_to_RN
    os.makedirs(a.sbml_dir, exist_ok=True)
    os.makedirs(a.out_dir, exist_ok=True)
    for mid in a.ids:
        xml = os.path.join(a.sbml_dir, f"{mid}.xml")
        if not os.path.exists(xml):
            url = f"https://www.ebi.ac.uk/biomodels/model/download/{mid}?filename={mid}_url.xml"
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
            except Exception as exc:
                print(f"{mid}: download failed ({exc})")
                continue
            with open(xml, "wb") as f:
                f.write(data)
        rn = SBML_to_RN(xml)
        if not rn or not getattr(rn, "reactions", None):
            print(f"{mid}: no reactions")
            continue
        out = os.path.join(a.out_dir, f"{mid}.txt")
        with open(out, "w", encoding="utf-8") as f:
            for r in rn.reactions:
                f.write(f"{r.defined_name}: {side(r.listOfReactants, r.reac_stoich)} => "
                        f"{side(r.listOfProducts, r.prod_stoich)};\n")
        print(f"{mid}: {len(rn.reactions)} reactions -> {out}", flush=True)


if __name__ == "__main__":
    main()
