"""Which irreducible semi-organizations are in O_init, the first part of the basis of the
constructive algorithm (connected semi-organizations of the network with its inflow, in the
connectivity of Centler et al., where the species produced by inflow are mutually adjacent)?

For each irreducible X not in O_init, prints whether X | E_empty is connected in their sense on the
network and whether X is connected in their sense on the network without inflow (where O_wo, the
second part of the basis, is computed). Used for central_ecoli in Section 4.4 / Table 4.

    python benchmarks/check_init_irr.py [path/to/network.txt]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE), os.path.dirname(os.path.dirname(HERE)),
                os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "src"))]
from compare_centler import load, _ours_once
from centler_constructive import centler_basis, connected_centler, Network

DEFAULT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "data", "biochemical_databases",
                                        "biomodels_interesting", "central_ecoli.txt"))

if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT
    name = os.path.splitext(os.path.basename(path))[0]
    rn = load(path, name)
    E0 = rn.E0_mask
    _, irr = _ours_once(path, name)
    N, Nw = Network(rn), Network(rn, drop_inflow=True)
    out = centler_basis(rn, time_budget_s=60)
    assert out["init_complete"], "O_init not completed"
    Oi = out["O_init"]
    reactive = sum(1 for C, (Sup, Prod) in Oi.items() if Prod == C and C & ~E0)
    inside = [X for X in irr if X in Oi or (X | E0) in Oi]
    print(f"{name}: |Irr| = {len(irr)}, |O_init| = {len(Oi)} ({reactive} reactive), Irr in O_init: {len(inside)}")
    for X in irr:
        if X in inside:
            continue
        print(f"  irreducible with {bin(X & ~E0).count('1')} species outside E_empty: "
              f"connected(network, X | E_empty) = {connected_centler(N, X | E0)}, "
              f"connected(network without inflow, X) = {connected_centler(Nw, X)}")
