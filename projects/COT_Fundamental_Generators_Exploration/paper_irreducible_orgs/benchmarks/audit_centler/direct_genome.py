"""Direct Algorithm I (centler_sos, connected=False), 300 s budget, on the two
genome-scale E. coli reconstructions of Table 2 (paths as in
benchmarks/ecoli_genome_check.py)."""
import os, sys, time, glob
BENCH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BENCH)
import org_lp
from compare_centler import load
from centler_constructive import centler_sos
REPO = org_lp.REPO
for name in sys.argv[1:]:
    p = glob.glob(os.path.join(REPO, "data", "biochemical_databases", "BiGG", f"*{name}*.txt"))[0]
    rn = load(p, name)
    t = time.perf_counter()
    r = centler_sos(rn, connected=False, time_budget_s=300)
    print(name, os.path.basename(p), "complete", r["complete"], "seconds", round(time.perf_counter() - t, 1),
          "closed_ssm_found", len(r["sos"]), flush=True)
