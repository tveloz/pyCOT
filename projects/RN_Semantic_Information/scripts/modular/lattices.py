"""Lattices of organizations of the five networks of the paper (Section 5.1), by exhaustive search.

Every set of species is tested for closure (no reaction supported by the set produces a species outside it) and
for self-maintenance (feasibility of a flux v >= 1 on every reaction supported by the set with S_X v >= 0 on its
species, a linear program; occupancy.Checker). A reaction with rate constant 0 is absent from the network, so
mod_AB^cue is mod_cue2.txt without the removal reactions of the cues. The organizations are printed without
their inflow species (Ra, Rb, Rc, Qa, Qb), which every organization contains.

Usage:  python lattices.py
"""
from __future__ import annotations

import explore as E
import step3a_cue as S3a
import step3b_modules as S3b
from occupancy import Checker

V1 = "../../data/modular/mod_v1.txt"

NETWORKS = [
    ("mod_AB", lambda: E.make_net(V1, 0.46, 0.1, 1.0, 1.0),
     ["Ra", "Rb"]),
    ("mod_AB^{cue,rm}", lambda: S3a.net_of(0.56, "c6", 0.3, 0.3), S3a.INFL),
    ("mod_AB^{cue}", lambda: S3a.net_of(0.6, "c6", 0.3, 0.0), S3a.INFL),
    ("mod_ABC^{path}", lambda: S3b.net_of("chain", 0.5, 0.5, 0.03, 1.0), S3b.INFL),
    ("mod_ABC^{complete}", lambda: S3b.net_of("tri", 0.5, 0.5, 0.03, 1.0), S3b.INFL),
]


def organizations(net, infl):
    net.terms = [t for t in net.terms if t[0] > 0]       # structural network: drop reactions with rate 0
    ch = Checker(net)
    orgs = [code for code in range(1 << len(net.species)) if ch.kind(code) == "org"]
    return sorted((ch.label(c, infl) for c in orgs), key=lambda s: (s.count(","), s))


def main():
    for name, make, infl in NETWORKS:
        net = make()
        orgs = organizations(net, infl)
        print(f"{name}: {len(net.species)} species, {len(net.terms)} reactions, {len(orgs)} organizations")
        for o in orgs:
            print("   ", o)


if __name__ == "__main__":
    main()
