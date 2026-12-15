"""Faithful reimplementation (net stoichiometry) on the benchmark networks of
Centler et al. 2008 (supplement), compared with thesis Table 3.1 /
Bioinformatics 2008 Table 1. Budget per computation: argv[1] seconds."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from centler_faithful import run_direct, run_connected

# thesis Table 3.1: (semi-orgs, orgs) and connected (semi-orgs, orgs); Bioinformatics Table 1 org counts
REF = {"mars_dry_day": ((6, 6), (3, 3)), "mars_dry_night": ((22, 22), (7, 7)),
       "mars_day": ((1496, 1484), (14, 8)), "mars_night": ((1089330, 1088640), (41, 27)),
       "lambda": ((7, 7), (2, 2)), "central_ecoli": ((30, 4), (4, 1))}
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 120
rows = []
for name, ((so, o), (cso, co)) in REF.items():
    p = os.path.join(HERE, "centler2008_networks", name + ".txt")
    c = run_connected(p, budget)
    d = run_direct(p, budget) if name != "mars_night" else {"complete": False, "skipped": "9.2 days in 2008"}
    d.pop("orgs", None)
    row = dict(network=name, ref_sos=so, ref_orgs=o, ref_csos=cso, ref_corgs=co,
               sos=d.get("n_sos"), orgs=d.get("n_orgs"), direct_s=round(d.get("seconds", 0), 3),
               csos=c.get("n_csos"), corgs=c.get("n_corgs"), conn_s=round(c["seconds"], 3))
    row["match"] = (row["sos"], row["orgs"]) == (so, o) if d.get("complete") else None
    row["cmatch"] = (row["csos"], row["corgs"]) == (cso, co) if c.get("complete") else None
    print(json.dumps(row), flush=True)
    rows.append(row)
json.dump(rows, open(os.path.join(HERE, "validate_table31.json"), "w"), indent=1)
