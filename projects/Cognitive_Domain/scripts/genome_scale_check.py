"""
genome_scale_check.py — linear-programming layer of the cognitive-domain analysis
on a genome-scale BiGG model (paper, section "Genome scale").

For the maximal semi-organization X of the network it reports: whether X is
self-maintaining, the overproducible set F_X, the conserved core X \\ F_X, a cover
of the core by semipositive conservation laws, and whether the main cofactors
are overproducible.

HOW TO RUN
  python projects/Cognitive_Domain/scripts/genome_scale_check.py [iML1515]
(about 3 minutes for iML1515 on a laptop)
"""
import os, sys, time, warnings
_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
sys.path.insert(0, os.path.join(_repo, "src"))
sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
warnings.filterwarnings("ignore")

from pyCOT.io.functions import read_txt
from pyCOT.analysis.organizations import compute_organizations
from pyCOT.analysis.cognitive_domain import process_space, domain_witness, repertoire, conservation_laws

COFACTORS = ["atp_c", "adp_c", "nad_c", "nadh_c", "nadp_c", "coa_c", "q8_c", "fad_c", "thf_c"]

net = sys.argv[1] if len(sys.argv) > 1 else "iML1515"
rn = read_txt(os.path.join(_repo, "data", "biochemical_databases", "BiGG", f"bigg_{net}.txt"))
t = time.perf_counter()
res = compute_organizations(rn, enumerate_all=False, verify_organizations=False, time_budget_s=600)
print(f"network: {len(rn.species())} species, {len(rn.reactions())} reactions; "
      f"organizational computation {time.perf_counter() - t:.0f} s")
X = sorted(set(res.rn_data.bitset_to_names(res.max_semiorganization)) | set(res.inflow_closure))
sp = process_space(rn, X)
print(f"maximal semi-organization: {sp.n_species} species, {sp.n_reactions} reactions")
t = time.perf_counter()
print("self-maintaining:", domain_witness(sp) is not None)
rep = repertoire(sp)
laws = conservation_laws(sp)
print(f"|F| = {len(rep.overproducible)}, |X\\F| = {len(rep.conserved)}, "
      f"{len(laws)} conservation laws; LP layer {time.perf_counter() - t:.0f} s")
F = set(rep.overproducible)
for s in COFACTORS:
    print(f"  {s:8s} in X: {s in set(X)}  overproducible: {s in F}")
for law in sorted(laws, key=lambda l: -len(l.support))[:10]:
    print(f"  law with {len(law.support)} species: {str(law)[:160]}")
