"""
org_725.py -- organizations of BIOMD0000000725, the network of the
correctness corpus with the most semi-organizations (232,001), reported
apart in Table "correctness".  The semi-organizations are taken from the
brute-force reference (connected members of J; generating them from F by
overlapping joins, as org_corpus.py does, is quadratic in their number),
and every one of them is tested by the linear program of self-maintenance.
Writes benchmarks/org_725.csv (one row).
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402
from centler_validate import path_of                                             # noqa: E402
sys.path.insert(0, org_lp.PAPER)

NAME = "BIOMD0000000725"
OUT = os.path.join(HERE, "org_725.csv")


def main():
    from bruteforce import brute_force_sos, connected_fn
    rn_obj, rn = org_lp.load(path_of(NAME, "biomodels"), NAME)
    E0 = rn.E0_mask
    P = org_lp.pipeline(rn)
    t_pipe = P.t_ercs + P.t_search + P.t_irr
    B = brute_force_sos(rn)
    assert B["complete"]
    conn = connected_fn(rn)
    sos = [X for X in B["sos"] if conn(X)]
    irr = set(P.irr)
    assert irr <= set(sos)
    lp = org_lp.LP(rn_obj, rn)
    st_irr, _ = lp.many(P.irr)
    t_lp_irr = lp.seconds
    t0 = time.perf_counter()
    n_org = 0
    for i, X in enumerate(sos):
        n_org += lp(X)
        if i % 10000 == 0:
            print(f"{i}/{len(sos)} org={n_org} {time.perf_counter() - t0:.0f}s", flush=True)
    row = dict(network=NAME, n_reactions=rn.n_reactions, n_J_bf=len(B["sos"]), n_sos=len(sos),
               n_sos_org=n_org, n_irr=len(irr), n_irr_org=sum(st_irr.values()),
               n_elem=len(P.elem), n_red=len(sos) - len(irr),
               n_red_org=n_org - sum(st_irr.values()), t_pipeline=round(t_pipe, 5),
               t_lp_irr=round(t_lp_irr, 4), t_lp_sos=round(lp.seconds, 2))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        w.writeheader()
        w.writerow(row)
    print(row, flush=True)


if __name__ == "__main__":
    main()
