"""two_bases_detail.py -- the decomposition of the connected semi-organizations
listed by the constructive algorithm for BIOMD0000000109 (Section "The two
bases on one network"): for the reducible ones that are connected in the sense
of Definition 1, the smallest number of irreducibles whose join they are, the
number of reactions they fire that no irreducible inside fires, and their
organization status against that of the irreducibles they contain; for the
disconnected ones, the number of components and the organization status.
Writes benchmarks/two_bases_detail.csv (one row) and prints the irreducibles.
"""
import csv
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402
import two_bases_ops                                                             # noqa: E402

NAME = "BIOMD0000000109"


def main():
    from gen_v2.networks import discover_networks
    rn, irr, nodes, info = two_bases_ops.analyse(NAME)
    path = {n: p for n, p, _ in discover_networks(1, 10**7)}[NAME]
    rn_obj, _ = org_lp.load(path, NAME)
    lp = org_lp.LP(rn_obj, rn)
    E0 = rn.E0_mask
    R = lambda X: frozenset(i for i, s in enumerate(rn.supp_raw) if not s & ~X)
    for k, Z in enumerate(irr):
        print(f"I{k + 1}", "org" if lp(Z) else "non-org", rn.bitset_to_names(Z & ~E0))
    conn = [X for X in nodes if not info[X]["irr"] and info[X]["comp"] == 1]
    disc = [X for X in nodes if not info[X]["irr"] and info[X]["comp"] > 1]
    new_rx, status = [], Counter()
    for X in conn:
        inside = [Z for Z in irr if not Z & ~X]
        new_rx.append(len(R(X) - frozenset().union(*(R(Z) for Z in inside))))
        status[(all(lp(Z) for Z in inside), lp(X))] += 1
    m = Counter(info[X]["m"] for X in conn)
    dc = Counter((info[X]["comp"], lp(X)) for X in disc)
    row = dict(network=NAME, n_irr=len(irr), n_irr_org=sum(lp(Z) for Z in irr),
               irr_sizes=" ".join(str(org_lp.popcount(Z & ~E0)) for Z in irr),
               n_conn=len(conn), m2=m[2], m3=m[3], m4=m[4], m5=m[5],
               new_rx_min=min(new_rx), new_rx_max=max(new_rx),
               conn_allorg_org=status[(True, True)], conn_allorg_nonorg=status[(True, False)],
               conn_somenon_org=status[(False, True)], conn_somenon_nonorg=status[(False, False)],
               n_disc=len(disc), disc2=dc[(2, True)] + dc[(2, False)], disc2_org=dc[(2, True)],
               disc3=dc[(3, True)] + dc[(3, False)], disc3_org=dc[(3, True)])
    assert sum(m.values()) == len(conn) and row["disc2"] + row["disc3"] == len(disc)
    with open(os.path.join(HERE, "two_bases_detail.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        w.writeheader()
        w.writerow(row)
    print(row)


if __name__ == "__main__":
    main()
