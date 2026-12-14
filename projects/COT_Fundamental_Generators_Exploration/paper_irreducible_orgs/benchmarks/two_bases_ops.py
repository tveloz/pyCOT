"""two_bases_ops.py -- how the connected semi-organizations listed by the
constructive algorithm (O_init) arise from the irreducibles: for each reducible
one, the irreducibles it contains, the smallest number of them whose join it
is, whether that join is synergetic (fires a reaction that no irreducible
inside fires) and the number of components in the sense of Definition 1
(connectivity outside E0)."""
import functools
import itertools
import sys
from collections import Counter
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import org_lp                                                                    # noqa: E402
from centler_constructive import centler_basis                                   # noqa: E402


def analyse(name):
    from gen_v2.networks import discover_networks
    path = {n: p for n, p, _ in discover_networks(1, 10**7)}[name]
    rn_obj, rn = org_lp.load(path, name)
    E0 = rn.E0_mask
    P = org_lp.pipeline(rn)
    close = lambda m: P.close(m | E0) | E0
    irr = sorted({X | E0 for X in P.irr}, key=org_lp.popcount)
    Oi = centler_basis(rn)["O_init"]
    nodes = [C | E0 for C, (S, Pp) in Oi.items() if Pp == C and C & ~E0]
    R = lambda X: frozenset(i for i, s in enumerate(rn.supp_raw) if not s & ~X)

    def ncomp(X):
        sp = [i for i in range(rn.n_species) if X >> i & 1 and not E0 >> i & 1]
        par = {i: i for i in sp}

        def f(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        for r in R(X):
            b = [i for i in sp if (rn.supp_raw[r] | rn.prod_raw[r]) >> i & 1]
            for x in b[1:]:
                par[f(x)] = f(b[0])
        return len({f(i) for i in sp})

    info = {}
    for X in nodes:
        if X in irr:
            info[X] = dict(irr=True)
            continue
        I = [Z for Z in irr if not Z & ~X]
        assert close(functools.reduce(lambda a, b: a | b, I)) == X       # Theorem 1(a)
        m = next(k for k in range(1, len(I) + 1)
                 if any(close(functools.reduce(lambda a, b: a | b, c)) == X for c in itertools.combinations(I, k)))
        syn = R(X) > frozenset().union(*(R(Z) for Z in I))
        info[X] = dict(irr=False, k=len(I), m=m, syn=syn, comp=ncomp(X))
    return rn, irr, nodes, info


if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv) > 1 else "BIOMD0000000109"
    rn, irr, nodes, info = analyse(name)
    red = [v for v in info.values() if not v["irr"]]
    print(f"{name}: {len(nodes)} reactive sets of O_init, {len(irr)} irreducibles, {len(red)} reducible")
    print("by smallest number of irreducibles joined:", sorted(Counter(v["m"] for v in red).items()))
    print("synergetic:", sum(v["syn"] for v in red), " free:", sum(not v["syn"] for v in red))
    print("components (Def. 1):", sorted(Counter(v["comp"] for v in red).items()))
    print("free & connected:", sum(1 for v in red if not v["syn"] and v["comp"] == 1),
          " synergetic & connected:", sum(1 for v in red if v["syn"] and v["comp"] == 1),
          " disconnected:", sum(1 for v in red if v["comp"] > 1))
