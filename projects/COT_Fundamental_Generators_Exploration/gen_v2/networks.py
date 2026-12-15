"""
networks.py -- the network corpus of the paper.

discover_networks(min_reactions, max_reactions) scans every .txt network under
data/biochemical_databases/ (BioModels and BiGG reconstructions in pyCOT's text
format), removes duplicates by name ('bigg_' prefix dropped, '_manyOrgs' test
variants skipped) and returns (name, path, number_of_reactions) for the
networks within the size range, sorted by number of reactions.

Used by corpus_scaling.py (corpus (ii): >= 300 reactions) and by the scripts in
paper_irreducible_orgs/benchmarks/. Moved unchanged from the former
gen_v2/compare_old_new.py.
"""
from __future__ import annotations

import os

_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
_DATA_ROOT = os.path.join(_repo, "data", "biochemical_databases")


def _cheap_reaction_count(path: str) -> int:
    n = 0
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("//"):
                continue
            if "=>" in line:
                n += 1
    return n


def discover_networks(min_reactions: int, max_reactions: int) -> list[tuple[str, str, int]]:
    """Full-corpus scan (every folder under data/biochemical_databases/,
    not just the curated category subset), deduplicated by basename."""
    seen: dict[str, tuple[str, int]] = {}
    for root, _dirs, files in os.walk(_DATA_ROOT):
        for fname in sorted(files):
            if not fname.endswith(".txt"):
                continue
            path = os.path.join(root, fname)
            name = os.path.splitext(fname)[0]
            if name.endswith("_manyOrgs"):
                continue
            if name.startswith("bigg_"):
                name = name[len("bigg_"):]
            if name in seen:
                continue
            try:
                n = _cheap_reaction_count(path)
            except Exception:
                continue
            if min_reactions <= n <= max_reactions:
                seen[name] = (path, n)
    return sorted(((n, p, r) for n, (p, r) in seen.items()), key=lambda t: t[2])
