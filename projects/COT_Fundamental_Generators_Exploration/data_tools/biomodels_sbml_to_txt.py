"""
biomodels_sbml_to_txt.py -- conversion of BioModels SBML files into the pyCOT
text format used by the networks in data/biochemical_databases/ (folders
biomodels_all_txt/ and BioMD_*/).

Restored from pyCOT/file_manipulation.py (extract_reactions_from_file, commit
3a264df, 2024-09-13), with the three formatting details of the files in the
repository: every reaction line ends with ';', stoichiometric coefficients
are written as integers ('2PGA_ch', not '2.00PGA_ch'), and the output is
UTF-8. `python biomodels_sbml_to_txt.py --check` verifies that
the conversion reproduces, byte for byte, the repository's .txt files of the
SBML files kept in data/biochemical_databases/biomodels_all/.

Conversion rules (they define the networks analysed in the paper):
  * species are written as "id (name)", with ';' and ':' in names replaced by '_';
  * reactions are numbered R0, R1, ... in SBML order; reversible reactions are
    kept as one (forward) reaction, as in the SBML file;
  * modifiers (catalysts, regulators) are added to BOTH sides of the reaction
    with their stoichiometry (default 1), so that a reaction needs its
    modifiers to fire and does not consume them;
  * stoichiometries come from the 'stoichiometry' attribute (default 1);
    coefficients <= 1 are written as 1, and larger ones are truncated to an
    integer (1.5 -> 1, 2.5 -> 2); this affects the stoichiometry, hence the
    linear programs of self-maintenance, of the few networks with fractional
    coefficients, and not their ERCs or semi-organizations;
  * a reaction with no reactant is an inflow reaction, one with no product an
    outflow reaction; kinetic laws, compartments, rules and events are ignored.

Usage:
  python biomodels_sbml_to_txt.py FILE.xml [FILE.xml ...] --out DIR
  python biomodels_sbml_to_txt.py --check
SBML files: https://www.ebi.ac.uk/biomodels/ (curated branch, BIOMD identifiers).
"""
import argparse
import glob
import os
import sys
import xml.etree.ElementTree as ET
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
DATA = os.path.join(REPO, "data", "biochemical_databases")


def _coef(count, species):
    if count > 1:
        return f"{int(count)}{species}"   # truncated to an integer, as in the repository's files
    return species


def sbml_to_lines(xml_file):
    """Reaction lines of one SBML file, in the pyCOT text format."""
    root = ET.parse(xml_file).getroot()
    ns = {"sbml": root.tag.split("}")[0].strip("{")} if "}" in root.tag else {}
    species = {}
    for sp in root.findall(".//sbml:listOfSpecies/sbml:species", ns):
        sid = sp.get("id")
        name = sp.get("name", sid)
        if sid and name:
            species[sid] = f"{sid} ({name.replace(';', '_').replace(':', '_')})"
    lines = []
    for idx, rx in enumerate(root.findall(".//sbml:listOfReactions/sbml:reaction", ns)):
        left, right = Counter(), Counter()
        for ref in rx.findall(".//sbml:listOfReactants/sbml:speciesReference", ns):
            if ref.get("species") in species:
                left[species[ref.get("species")]] += float(ref.get("stoichiometry", 1))
        for ref in rx.findall(".//sbml:listOfProducts/sbml:speciesReference", ns):
            if ref.get("species") in species:
                right[species[ref.get("species")]] += float(ref.get("stoichiometry", 1))
        for ref in rx.findall(".//sbml:listOfModifiers/sbml:modifierSpeciesReference", ns):
            if ref.get("species") in species:
                st = float(ref.get("stoichiometry", 1))
                left[species[ref.get("species")]] += st
                right[species[ref.get("species")]] += st
        if not left and not right:
            lhs, rhs = "No reactantes", "No productos"      # as in the original converter
        else:
            lhs = " + ".join(_coef(c, s) for s, c in left.items())
            rhs = " + ".join(_coef(c, s) for s, c in right.items())
        lines.append(f"R{idx}: {lhs} => {rhs};")
    return lines


def convert(xml_file, out_dir):
    out = os.path.join(out_dir, os.path.basename(xml_file).replace(".xml", ".txt"))
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write("".join(line + "\n" for line in sbml_to_lines(xml_file)))
    return out


def check():
    xmls = sorted(glob.glob(os.path.join(DATA, "biomodels_all", "*", "*.xml")))
    same = differ = 0
    for x in xmls:
        ref = os.path.join(DATA, "biomodels_all_txt", os.path.basename(x).replace(".xml", ".txt"))
        if not os.path.exists(ref):
            continue
        new = "".join(line + "\n" for line in sbml_to_lines(x))
        old = open(ref, encoding="utf-8").read().replace("\r\n", "\n")
        if new == old:
            same += 1
        else:
            differ += 1
            print("differs:", os.path.basename(ref))
    print(f"{same} identical, {differ} different, of {len(xmls)} SBML files")
    return differ == 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xml", nargs="*")
    ap.add_argument("--out", default=".")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.check:
        sys.exit(0 if check() else 1)
    os.makedirs(a.out, exist_ok=True)
    for x in a.xml:
        print(convert(x, a.out))


if __name__ == "__main__":
    main()
