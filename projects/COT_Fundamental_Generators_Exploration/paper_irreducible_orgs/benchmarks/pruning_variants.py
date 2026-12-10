"""
pruning_variants.py -- five implementations of the pruning of Algorithm 1
(line 4: remove from the label L(S) every seed contained in a known
semi-organization strictly inside S), measured on the same networks.

  all      the engine's current rule: for every seed e in L(S), scan the list
           of ALL semi-organizations found so far that contain e; on the
           first Y ⊆ S, remove every seed contained in Y.
  minimal  for every seed e in L(S), scan only the members of Min(e) found so
           far. Sufficient: if a semi-organization Y with e ⊆ Y ⊊ S exists, a
           minimal one Z ⊆ Y containing e exists; |Z| < |S| and states are
           taken in order of size, so Z was taken, and recorded in Min(e),
           before S. (The proof of Algorithm 1 is unchanged: a seed is
           removed only when a semi-organization containing it lies
           strictly inside S.)
  trie     the canonical generators E(Y) of all semi-organizations found are
           stored in a set-trie whose ERC indices are ordered by a linear
           extension of the ERC hierarchy (ERCs by size); one subset query per
           state returns the union of E(Y) over every stored Y ⊊ S, and all
           those seeds are removed from L(S) at once.
  mintrie  the set-trie of "trie", but storing only the semi-organizations
           recorded as a member of some Min(e) (label nonempty when taken).
           Sufficient by the argument of "minimal"; the trie stays small on
           metabolic networks, where most found sets are not minimal for any
           seed. (Measured: on metabolic networks nearly every set found is
           minimal for some seed, so the trie barely shrinks.)
  adaptive both structures of "minimal" and "mintrie"; per state, the cost
           of the list scans is estimated by the sum of |Min(e)| over the
           seeds e of L(S), the cost of the trie query by its number of
           nodes, and the cheaper one is used. Either is sufficient, so the
           result is the same.

Everything else is the engine's minimal_sos_shared, line by line (same
ClosureSystem.extend, same choice of required species, same sibling
dominance). Every variant must return the engine's Min(E) exactly; the script
stops if one does not.

The search uses no synergies, so the FundamentalGraph is replaced by the few
arrays the search reads (species/req/prod masks and the hierarchy), which
avoids computing synergies on the largest networks.

Per network and variant: time of the search (minimum over REPEATS), number of
subset tests in the pruning, time spent in the pruning (separate instrumented
run), and the number of states.

Run:  python benchmarks/pruning_variants.py [variant ...] [--out FILE]
      (default: all four variants, benchmarks/pruning_variants.csv)
Rows are appended to the CSV as each network finishes.
"""
import csv
import heapq
import os
import sys
import time
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
PROJ = os.path.dirname(PAPER)
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
sys.path[:0] = [PROJ, os.path.join(REPO, "src")]

from pyCOT.io.functions import read_txt                                        # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata                 # noqa: E402
from pyCOT.analysis.organizations.erc import compute_ercs                      # noqa: E402
from pyCOT.analysis.organizations.hierarchy import build_hierarchy             # noqa: E402
from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,  # noqa: E402
                                                     max_semiorganization_species)
from pyCOT.analysis.organizations.closure import ClosureSystem                 # noqa: E402
from gen_v2.engine import minimal_sos_shared, minimal_producers, _bits        # noqa: E402
from gen_v2.networks import discover_networks                                  # noqa: E402

REPEATS = 3
GENOME = ["iAF1260", "iML1515", "RECON1", "iMM1415", "iYS1720", "iCHOv1_DG44", "iCHOv1"]
N_BPM = 6            # binary polymer networks with the most states among the finished ones


# ---------------------------------------------------------------------------
# set-trie over ERC-index tuples (subset queries)
# ---------------------------------------------------------------------------
class SetTrie:
    """Stores sets of ERC indices as sorted paths; collect(P) returns the
    union of the stored masks whose index set is a subset of the bitmask P."""

    def __init__(self, rank):
        self.rank = rank                    # ERC index -> position in the linear extension
        self.root = {}                      # child dict; key -1 holds the stored mask at a node
        self.tests = 0
        self.nodes = 0

    def add(self, P_idx_sorted, mask):
        node = self.root
        for i in P_idx_sorted:
            if i not in node:
                node[i] = {}
                self.nodes += 1
            node = node[i]
        node[-1] = mask

    def collect(self, P, exclude):
        out = 0
        stack = [self.root]
        while stack:
            node = stack.pop()
            for k, child in node.items():
                self.tests += 1
                if k == -1:
                    if child != exclude:
                        out |= child
                elif P >> k & 1:
                    stack.append(child)
        return out


def search(g, cs, mp, seeds, dead, variant, instrument=False):
    masks = g.species_mask
    pop = lambda m: bin(m).count("1")
    rec, heap = {}, []
    for e in seeds:
        S, P, rho, pr = cs.extend(cs.EMPTY, 1 << e)
        if S & dead:
            continue
        r = rec.get(S)
        if r is None:
            rec[S] = [P, rho, pr, 1 << e]
            heapq.heappush(heap, (pop(S), S))
        else:
            r[3] |= 1 << e
    minimal = {e: set() for e in seeds}
    found_P, containing = [], {}                 # variant "all"
    minP = {e: [] for e in seeds}                # variant "minimal": (Y, P(Y)) of Min(e) found so far
    order = sorted(range(g.n), key=lambda i: (pop(masks[i]), i))
    trie = (SetTrie({i: k for k, i in enumerate(order)})
            if variant in ("trie", "mintrie", "adaptive") else None)
    n_trie_queries = 0
    tests, t_prune, states = 0, 0.0, 0
    while heap:
        _, S = heapq.heappop(heap)
        P, rho, pr, L = rec.pop(S)
        states += 1
        if instrument:
            t0 = time.perf_counter()
        if variant == "all":
            for e in _bits(L):
                if not (L >> e & 1):
                    continue
                for k in containing.get(e, ()):
                    Y, PY = found_P[k]
                    tests += 1
                    if Y & ~S == 0:
                        L &= ~PY
                        break
        elif variant == "minimal" or variant == "adaptive":
            use_trie = False
            if variant == "adaptive" and L:
                est = 0
                for e in _bits(L):
                    est += len(minP[e])
                use_trie = est > trie.nodes
            if use_trie:
                n_trie_queries += 1
                L &= ~trie.collect(P, exclude=P)
            else:
                for e in _bits(L):
                    if not (L >> e & 1):
                        continue
                    for Y, PY in minP[e]:
                        tests += 1
                        if Y & ~S == 0:
                            L &= ~PY
                            break
        else:                                   # trie: one query removes every seed below S
            if L:
                L &= ~trie.collect(P, exclude=P)
        if instrument:
            t_prune += time.perf_counter() - t0
        rq = rho & ~pr
        if not rq:
            if variant == "all":
                k = len(found_P)
                found_P.append((S, P))
                for j in _bits(P):
                    containing.setdefault(j, []).append(k)
            elif variant == "trie" or (variant in ("mintrie", "adaptive") and L):
                trie.add(sorted(_bits(P), key=trie.rank.__getitem__), P)
            for e in _bits(L):
                minimal[e].add(S)
                if variant in ("minimal", "adaptive"):
                    minP[e].append((S, P))
            continue
        if not L:
            continue
        best = None
        for s in _bits(rq):
            c = [m for m in mp.get(s, []) if masks[m] & ~S]
            if best is None or len(c) < len(best):
                best = c
                if len(best) <= 1:
                    break
        if not best:
            continue
        kids = []
        for w in best:
            Sn, Pn, rn_, pn = cs.extend((S, P, rho, pr), 1 << w)
            if not (Sn & dead):
                kids.append((Sn, Pn, rn_, pn))
        if len(kids) > 1:
            ks = [k[0] for k in kids]
            kids = [k for k in kids if not any(o != k[0] and o & ~k[0] == 0 for o in ks)]
        for Sn, Pn, rn_, pn in kids:
            r = rec.get(Sn)
            if r is None:
                rec[Sn] = [Pn, rn_, pn, L]
                heapq.heappush(heap, (pop(Sn), Sn))
            else:
                r[3] |= L
    if trie is not None:
        tests += trie.tests
    return minimal, {"tests": tests, "t_prune": t_prune, "states": states,
                     "trie_queries": n_trie_queries}


def prepare(path, name):
    rn = build_rndata(read_txt(path), network_id=name)
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    g = SimpleNamespace(n=len(ercs), species_mask=[e.species_mask for e in ercs],
                        req_mask=[e.req_mask for e in ercs], prod_mask=[e.prod_mask for e in ercs],
                        descendants=hier.descendants)
    act, _ = compute_max_semiorganization(ercs)
    am = max_semiorganization_species(ercs, act) | rn.E0_mask
    return rn, ercs, g, am


VARIANTS = ("all", "minimal", "trie", "mintrie", "adaptive")


def main():
    args = sys.argv[1:]
    out = os.path.join(HERE, "pruning_variants.csv")
    if "--out" in args:
        k = args.index("--out")
        out = os.path.abspath(args[k + 1])
        del args[k:k + 2]
    variants = tuple(args) or VARIANTS
    assert all(v in VARIANTS for v in variants), variants
    G = {n: p for n, p, _ in discover_networks(300, 10**7)}
    nets = [(n, G[n]) for n in GENOME if n in G]
    bpm = [r for r in csv.DictReader(open(os.path.join(PAPER, "scaling_bpm.csv"), encoding="utf-8"))
           if r["status"] == "ok" and r["states_ercwise"]]
    bpm = sorted(bpm, key=lambda r: -int(r["states_ercwise"]))
    bpm = [r for r in bpm if int(r["states_ercwise"]) <= 60000][:N_BPM]
    bdir = os.path.join(REPO, "data", "synthetic", "binary_polymer")
    nets += [(r["network"], os.path.join(bdir, r["network"] + ".txt")) for r in bpm]
    fields = ["network", "n_reactions", "n_ercs", "variant", "t_search", "states",
              "subset_tests", "trie_queries", "t_prune_instrumented", "same_min"]
    with open(out, "w", newline="", encoding="utf-8") as f:
        csv.DictWriter(f, fieldnames=fields).writeheader()
    for name, path in nets:
        rn, ercs, g, am = prepare(path, name)
        dead = ~am
        seeds = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
        cs = ClosureSystem(ercs, g)
        mp = minimal_producers(g, am)
        ref = minimal_sos_shared(g, ercs, alive_mask=am)["minimal"]
        for variant in variants:
            best = None
            for _ in range(REPEATS):
                t = time.perf_counter()
                M, st = search(g, cs, mp, seeds, dead, variant)
                dt = time.perf_counter() - t
                best = dt if best is None else min(best, dt)
            if M != ref:
                raise SystemExit(f"{name}: variant {variant} differs from the engine's Min(E)")
            _, sti = search(g, cs, mp, seeds, dead, variant, instrument=True)
            row = dict(network=name, n_reactions=rn.n_reactions, n_ercs=len(ercs), variant=variant,
                       t_search=round(best, 4), states=st["states"], subset_tests=st["tests"],
                       trie_queries=st["trie_queries"],
                       t_prune_instrumented=round(sti["t_prune"], 4), same_min=True)
            with open(out, "a", newline="", encoding="utf-8") as f:
                csv.DictWriter(f, fieldnames=fields).writerow(row)
            print(f"{name:26s} {variant:8s} t={best:8.3f}s states={st['states']:7d} "
                  f"tests={st['tests']:10d} prune={sti['t_prune']:7.3f}s", flush=True)
    print("wrote", out)


if __name__ == "__main__":
    main()
