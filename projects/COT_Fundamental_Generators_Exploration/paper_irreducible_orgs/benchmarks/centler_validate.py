"""
centler_validate.py -- checks the reimplementation of Centler et al. (2008)
Algorithm I and its supplement (centler_constructive.py) against the brute
force of the paper (bruteforce.py) on the correctness corpus (networks with
status "ok" in bruteforce_results.csv).

Per network, with a budget of BUDGET_S for each method (F = brute-force
members of J, E_empty removed):
  full_ok   Step 1 (SOsDirectlyAbove): its closed semi-self-maintaining sets
            with prod(R_X) = X equal F;
  conn_ok   connected variant (Supplement 1.2): its members of J that are
            connected in their sense equal the members of F connected in
            their sense;
  via_ok    all sets from the connected ones (Supplement 1.3): its members of
            J equal F;
  paper_conn_ok  (networks without inflow only, where the two notions of
            connectivity coincide) conn output = connected members of F in
            the sense of the paper.
A check is True/False only if both methods finished; None otherwise.

Run:  python benchmarks/centler_validate.py [max_networks]
Writes benchmarks/centler_validate.csv (networks already in it are skipped).
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
PROJ = os.path.dirname(PAPER)
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
sys.path[:0] = [HERE, PAPER, PROJ, os.path.join(REPO, "src")]

from pyCOT.io.functions import read_txt                                  # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata           # noqa: E402
from bruteforce import brute_force_sos, connected_fn                     # noqa: E402
from centler_constructive import (centler_sos, centler_via_connected,     # noqa: E402
                                  connected_centler, Network)

BUDGET_S = 30.0


def path_of(name, source):
    if source == "bpm":
        return os.path.join(REPO, "data", "synthetic", "binary_polymer", name + ".txt")
    import glob
    hits = glob.glob(os.path.join(REPO, "data", "biochemical_databases", "BioMD_*", name + ".txt"))
    return hits[0] if hits else None


def to_J(out, E0):
    return {C & ~E0 for C, (Sup, Prod) in out["sos"].items() if C != E0 and Prod == C}


def main():
    cap = int(sys.argv[1]) if len(sys.argv) > 1 else 10**9
    rows = [r for r in csv.DictReader(open(os.path.join(PAPER, "bruteforce_results.csv"), encoding="utf-8"))
            if r["status"] == "ok"]
    rows.sort(key=lambda r: int(r["n_reactions"]))
    out_path = os.path.join(HERE, "centler_validate.csv")
    fields = ["network", "source", "n_reactions", "inflow", "n_sos_bf", "n_conn_bf", "t_bf",
              "full_complete", "n_closed_ssm", "t_full", "full_ok",
              "conn_complete", "t_conn", "conn_ok", "paper_conn_ok",
              "via_complete", "t_via", "via_tested", "via_ok"]
    done = set()
    if os.path.exists(out_path):                       # resume
        done = {r["network"] for r in csv.DictReader(open(out_path, encoding="utf-8"))}
    else:
        with open(out_path, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=fields).writeheader()
    bad = 0
    for r in rows[:cap]:
        if r["network"] in done:
            continue
        p = path_of(r["network"], r["source"])
        if not p:
            continue
        rn = build_rndata(read_txt(p), network_id=r["network"])
        bf = brute_force_sos(rn, time_budget_s=BUDGET_S)
        isc = connected_fn(rn)
        E0 = rn.E0_mask
        net = Network(rn)
        full = centler_sos(rn, time_budget_s=BUDGET_S, net=net)
        conn = centler_sos(rn, connected=True, time_budget_s=BUDGET_S, net=net)
        via = centler_via_connected(rn, time_budget_s=BUDGET_S)
        F = bf["sos"]
        Fc = {X for X in F if isc(X)}
        ok_bf = bf["complete"]
        full_ok = (to_J(full, E0) == F) if (ok_bf and full["complete"]) else None
        conn_ok = paper_conn_ok = None
        if ok_bf and conn["complete"]:
            cc = {X for X in to_J(conn, E0) if connected_centler(net, X | E0)}
            conn_ok = cc == {X for X in F if connected_centler(net, X | E0)}
            if not net.inputs:
                paper_conn_ok = {X for X in to_J(conn, E0) if isc(X)} == Fc
        via_ok = (to_J(via, E0) == F) if (ok_bf and via["complete"]) else None
        checks = (full_ok, conn_ok, paper_conn_ok, via_ok)
        bad += sum(c is False for c in checks)
        row = dict(network=r["network"], source=r["source"], n_reactions=rn.n_reactions,
                   inflow=bool(net.inputs), n_sos_bf=len(F), n_conn_bf=len(Fc),
                   t_bf=round(bf["seconds"], 4),
                   full_complete=full["complete"], n_closed_ssm=len(full["sos"]),
                   t_full=round(full["seconds"], 4), full_ok=full_ok,
                   conn_complete=conn["complete"], t_conn=round(conn["seconds"], 4),
                   conn_ok=conn_ok, paper_conn_ok=paper_conn_ok,
                   via_complete=via["complete"], t_via=round(via["seconds"], 4),
                   via_tested=via["tested"], via_ok=via_ok)
        with open(out_path, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=fields).writerow(row)
        if any(c is False for c in checks):
            print("MISMATCH", row, flush=True)
    print("networks:", min(cap, len(rows)), "mismatches:", bad)


if __name__ == "__main__":
    t = time.time()
    main()
    print(f"{time.time() - t:.0f} s")
