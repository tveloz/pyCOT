"""
engine.py -- the search of the paper "Computing Irreducible Organizations in
Reaction Networks" (paper_irreducible_orgs/main.tex), and the reference
searches its results are cross-checked against.

The inputs (ERCs, ERC hierarchy, minimal producers, the FundamentalGraph that
holds species/requirement/product bitmasks per ERC) come from the pyCOT
library, src/pyCOT/analysis/organizations/ (erc.py, hierarchy.py, synergy.py,
complementarity.py, fundamental_graph.py, max_semiorg.py).

The algorithm of the paper
--------------------------
minimal_sos_shared      Algorithm 1 (Section 2.5): Min(E) for every live ERC E
                        in ONE search with shared states, seed labels, pruning
                        (line 4) and sibling dominance (line 9). The engine
                        also seeds E_0 (one extra state; Appendix B).
ClosureSystem           (pyCOT library, closure.py) the closure operator:
                        close(X) on species sets and extend(state, ERCs),
                        Proposition "Incremental completion", which adds
                        down-sets of the ERC hierarchy.
minimal_producers,      minprod(s) restricted to live ERCs; the branching
requirement_or_degrees  factor |minprod(s) ∩ live| of the search.
irreducible_sos         Corollary "Irreducibles from minimal semi-organizations":
                        Irr = {X in F : X_* != X}, X_* from F (Lemma "Lower
                        joins from F").
JoinTyper, join_lattice Section 2.6: types of joins (synergetic / coupled /
                        decoupled) and the semi-organizations generated from F
                        by joins of overlapping sets (Proposition
                        "Semi-organizations from F").

Reference searches (cross-checks only; not algorithms of the paper)
--------------------------------------------------------------------
minimal_sos_per_erc_reference  one independent search per ERC with a full
                        closure at every state (corpus_bruteforce.py, check
                        "min_alg1").
minimal_sos_lifted      the hierarchical exploration of earlier versions of
                        the paper; corpus_scaling.py and corpus_bruteforce.py
                        check that it returns the same Min(E) ("same_min",
                        "min_hier").
minimal_sos_per_erc     wrapper: method="shared" -> minimal_sos_shared,
                        method="reference" -> minimal_sos_per_erc_reference.
explore_requirement_directed   older explorer of all connected
                        semi-organizations (analyze_example.py cross-check).
present_ercs, req_prod_of, build_result, ExploreResult,
TraceLogger             helpers of the reference searches.

All functions work on bitmasks: bit i of a species mask is species i of
rn_data; bit j of an ERC mask is ERC j of the FundamentalGraph.
"""
from __future__ import annotations

import time
from collections import deque
from dataclasses import dataclass, field

from pyCOT.analysis.organizations.closure import ClosureSystem
from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph


# ---------------------------------------------------------------------------
# TraceLogger -- staged progress + rolling window of the last N resolved
# closed sets, for watching a search that is still running. Requested
# explicitly: a marker at each stage, an immediate uncapped print the
# moment any new semi-organization is found, and a bounded-memory trace of
# recent activity refreshed periodically, so "where is it right now" is
# answerable from the log at any point during a long run.
# ---------------------------------------------------------------------------

class TraceLogger:
    def __init__(self, n_log: int = 30, print_every: int = 500, network_label: str = ""):
        self.n_log = n_log
        self.print_every = print_every
        self.network_label = network_label
        self.buf: deque = deque(maxlen=n_log)
        self.step_count = 0
        self.so_count = 0
        self.t0 = time.perf_counter()

    def _prefix(self) -> str:
        return f"[{self.network_label}] " if self.network_label else ""

    def stage(self, msg: str) -> None:
        print(f"{self._prefix()}[STAGE t={time.perf_counter() - self.t0:7.1f}s] {msg}", flush=True)

    def resolved(self, S: int, is_so: bool, n_candidates: int, n_present: int,
                 depth: int, req_bits: int) -> None:
        self.step_count += 1
        req_info = "is SO" if is_so else f"req: {req_bits} species still missing"
        self.buf.append(
            f"{self._prefix()}step#{self.step_count:>8}  {'SO ' if is_so else '   '}  "
            f"{n_present:>4} ERCs present  {bin(S).count('1'):>4} species  "
            f"depth={depth:>3} (additions from seed)  {n_candidates:>3} candidates tried  {req_info}"
        )
        if self.step_count % self.print_every == 0:
            self.flush()

    def flush(self) -> None:
        elapsed = time.perf_counter() - self.t0
        print(f"{self._prefix()}  -- progress: {self.step_count} closed sets resolved, "
              f"{self.so_count} SOs found, t={elapsed:.1f}s -- last {len(self.buf)}:", flush=True)
        for line in self.buf:
            print("    " + line, flush=True)

    def landmark_so(self, S: int, n_present: int, depth: int) -> None:
        self.so_count += 1
        elapsed = time.perf_counter() - self.t0
        print(f"{self._prefix()}  *** NEW SO #{self.so_count:<5} {n_present} ERCs, "
              f"{bin(S).count('1')} species, reached via {depth} additions from its seed "
              f"(t={elapsed:.1f}s, step#{self.step_count})", flush=True)


def _bits(mask: int):
    m = mask
    while m:
        lsb = m & (-m)
        yield lsb.bit_length() - 1
        m &= m - 1


# ---------------------------------------------------------------------------
# Closed-set-dependent presence and requirement/production
# ---------------------------------------------------------------------------

def present_ercs(g: FundamentalGraph, S: int) -> list[int]:
    """
    Which ERCs are contained in the closed set S (species_mask[i] subset
    of S), computed directly from S -- never from a generator.

    CORRECTNESS NOTE (found 2026-10-04, while retesting BIOMD0000000109):
    an earlier version of this also returned a "maximal_present" subset
    (ERCs not properly contained in any OTHER present ERC), on the
    assumption that only those could have a meaningful lift move -- "a
    smaller ERC on the same hierarchy chain as an already-present bigger
    one has nothing new to climb to." That assumption is FALSE in
    general: the ERC hierarchy is not one chain per node. A single ERC
    can have several direct parents that are mutually INCOMPARABLE to
    each other (confirmed directly on this network: ERC3's direct
    parents include ERC4 and ERC12, and ERC4/ERC12 do not contain one
    another). So being dominated by one present ancestor (ERC12) says
    nothing about whether a DIFFERENT branch (via ERC4) is still open --
    filtering to "maximal" silently discarded exactly that branch and
    lost 2 genuine semi-organizations. Lift candidates are now computed
    from every present ERC's own direct parents (see lift_candidates),
    each individually checked for whether it's already covered -- which
    was already correct at the per-candidate level; the bug was only in
    pre-filtering which ERCs got asked at all.
    """
    return [i for i in range(g.n) if (g.species_mask[i] & ~S) == 0]


def req_prod_of(g: FundamentalGraph, all_present: list[int]) -> tuple[int, int]:
    """
    req(S) and prod(S), computed as the union of req_mask/prod_mask over
    every ERC contained in S.

    This is exact, not an approximation: S is always closed in this
    engine (every state reached is produced by erc_syn_close, which
    always returns a properly-closed species set), so every reaction
    active within S has support reducing to some present ERC (r active in
    S means ERC(r) = closure(supp(r)) is itself closed and subset of S,
    since S is closed and contains supp(r) -- so ERC(r) is present), and
    conversely every reaction in R_i for a present ERC i is active in S
    (supp(r) subset of species_mask[i] subset of S). So the union over
    present ERCs' own req/prod masks (each already correct for that ERC's
    own closure, by construction in erc.py) is exactly req(S)/prod(S) --
    with no dependency at all on which generator built S.
    """
    prod = 0
    req_raw = 0
    for i in all_present:
        prod |= g.prod_mask[i]
        req_raw |= g.req_mask[i]
    return req_raw & ~prod, prod


                              # checkpoint can be reported on without rebuilding anything to
                              # re-derive it. Older checkpoints saved before this field existed
                              # simply won't have the attribute at all after unpickling -- always
                              # read it via getattr(state, "network_label", "") defensively.


class _TimeBudgetExceeded(Exception):
    pass


# ---------------------------------------------------------------------------
# Memoized exploration
# ---------------------------------------------------------------------------

@dataclass
class ExploreResult:
    all_so_masks: list
    elementary_masks: list
    so_by_order: dict
    stats: dict = field(default_factory=dict)
    parent_of: dict = field(default_factory=dict)   # sp -> (prev_sp, move_erc_idx)
    complete: bool = True   # False if a time budget cut the search short


MAX_SOS_FOR_ORDERS = 20000   # above this, build_result skips the quadratic order pass


def _assign_orders(all_sp_masks: list[int]) -> dict[int, int]:
    sorted_masks = sorted(all_sp_masks, key=lambda m: bin(m).count('1'))
    so_order: dict[int, int] = {}
    for cl in sorted_masks:
        max_sub = -1
        for sub_cl, sub_ord in so_order.items():
            if sub_cl != cl and (sub_cl & cl) == sub_cl and sub_ord > max_sub:
                max_sub = sub_ord
        so_order[cl] = max_sub + 1
    return so_order


def build_result(discovered_sos: set, stats: dict, parent_of: dict, complete: bool,
                  logger: TraceLogger | None = None) -> ExploreResult:
    """
    Public on purpose: builds an ExploreResult purely from already-known
    state (discovered_sos/stats/parent_of), independent of HOW that state
    was obtained. explore() calls this internally, but a caller that only
    wants to know "is this network already fully done, and if so what did
    it find" can call load_checkpoint() + build_result() directly, with
    complete=True, and never construct a FundamentalGraph or run any of
    the ERC/hierarchy/synergy/complementarity pipeline at all.
    """
    all_sp = sorted(discovered_sos)
    if len(all_sp) > MAX_SOS_FOR_ORDERS:
        # _assign_orders is quadratic (every SO against every other); on
        # BIOMD0000000725 (>200k connected SOs) it ran for many minutes after
        # the search itself had stopped on budget. Orders are reporting only.
        so_order = {sp: -1 for sp in all_sp}
        stats["orders_skipped"] = True
        if logger:
            logger.stage(f"{len(all_sp)} SOs > MAX_SOS_FOR_ORDERS={MAX_SOS_FOR_ORDERS}: "
                         f"orders not computed (reported as -1)")
    else:
        so_order = _assign_orders(all_sp)
    so_by_order: dict[int, list[int]] = {}
    for sp, k in so_order.items():
        so_by_order.setdefault(k, []).append(sp)
    for k in so_by_order:
        so_by_order[k].sort()
    elementary = sorted(sp for sp, k in so_order.items() if k == 0)

    if logger:
        logger.stage(f"{'Done' if complete else 'Stopped (incomplete)'} -- "
                     f"{len(all_sp)} total semi-organizations, {len(elementary)} elementary, "
                     f"{max(so_by_order.keys(), default=0)} higher orders")

    return ExploreResult(
        all_so_masks=all_sp,
        elementary_masks=elementary,
        so_by_order=so_by_order,
        stats=stats,
        parent_of=parent_of,
        complete=complete,
    )


# ---------------------------------------------------------------------------
# Requirement-directed exploration (experimental, 2026-10-05)
# ---------------------------------------------------------------------------
#
# AND/OR view of the SO search. AND = forced: exact closure (ERCs whose
# generator is covered -- pairwise fundamental synergies are the special
# case of a generator split over two ERCs; see ClosureSystem in pyCOT's closure.py for why
# pairwise is not enough). OR = choice: a missing species must be supplied by
# one of its producers. explore() branches on every synergy partner and every
# producer of every species in req at once, so it visits every combination of
# simultaneous extensions -- tens of thousands of non-SSM closed sets on some
# networks with only a few hundred SOs. This variant completes req ONE species
# at a time (the most constrained one), DPLL-style:
#
#   non-SO state S : pick s ∈ req(S) with the fewest ⊆-minimal producers
#                    (minprod(s), inside alive_mask) not already in S; extend
#                    only by those (minimal productive complements of S on s).
#                    1 producer = forced step; 0 = dead end.
#   SO state Y     : branch on every alive ERC F that shares a species with
#                    Y and is not already contained in it (climb).
#
# Completeness, for the CONNECTED SOs that explore() and the oracle report:
#  * Let X be any connected SO and S ⊆ X a closed state. If s ∈ req(S), X is
#    SSM so some ERC P ⊆ X produces s, and P contains a ⊆-minimal producer
#    M of s; M ⊄ S (else s ∈ prod(S)) and closure(S ∪ M) ⊆ X. So one branch
#    always stays inside X. Branching on a single s suffices.
#  * Each ERC is connected (a reaction's support plus its closure chain), and
#    every reaction active in X lies in some ERC present in X, so X is
#    connected iff its present ERCs are connected by sharing species. Hence
#    for an SO Y ⊊ X some present ERC F ⊄ Y of X shares a species with Y:
#    the climb move toward X exists, and closure(Y ∪ F) ⊆ X.
#  * X contains some seed ERC E, closure(E) ⊆ X; induct on |X \ state|.
# Every state is reached by adding an ERC that shares a species with the
# current one (a producer of s contains s), so all SOs found are connected.

def minimal_producers(g: FundamentalGraph, alive_mask: int | None = None) -> dict[int, list[int]]:
    """
    species bit -> ⊆-minimal ERCs (among alive ones) whose prod_mask has it.
    These are the OR-alternatives for supplying that species.
    """
    dead = ~alive_mask if alive_mask is not None else 0
    alive = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
    producers: dict[int, list[int]] = {}
    for i in alive:
        for s in _bits(g.prod_mask[i]):
            producers.setdefault(s, []).append(i)
    out: dict[int, list[int]] = {}
    for s, ps in producers.items():
        out[s] = [i for i in ps
                  if not any(j != i and (g.species_mask[j] & ~g.species_mask[i]) == 0
                             and g.species_mask[j] != g.species_mask[i] for j in ps)]
    return out


def requirement_or_degrees(g: FundamentalGraph, alive_mask: int | None = None) -> dict[int, int]:
    """
    For every species that some alive ERC requires: how many ⊆-minimal alive
    producers it has (its OR-degree). 0 = can never be supplied (the ERCs
    requiring it are dead), 1 = forced, >1 = a genuine choice point.
    """
    dead = ~alive_mask if alive_mask is not None else 0
    mp = minimal_producers(g, alive_mask)
    required = 0
    for i in range(g.n):
        if not (g.species_mask[i] & dead):
            required |= g.req_mask[i]
    return {s: len(mp.get(s, [])) for s in _bits(required)}


def explore_requirement_directed(g: FundamentalGraph, ercs, *, alive_mask: int | None = None,
                                 time_budget_s: float | None = None,
                                 verbose: bool = False) -> ExploreResult:
    """
    Requirement-directed SO search (see the block comment above). Returns the
    same ExploreResult as explore(); stats additionally report forced steps,
    real branch points and dead ends. No checkpointing (experimental).

    ercs: the same ERC list g was built from -- needed for the exact
    closure (ClosureSystem.close); fundamental synergies alone are pairwise
    and miss joint ignition by three or more ERCs.
    """
    dead = ~alive_mask if alive_mask is not None else 0
    alive = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
    mp = minimal_producers(g, alive_mask)
    close = ClosureSystem(ercs, g).close
    stats = {"states_resolved": 0, "presence_scans": 0, "dead_pruned": g.n - len(alive),
             "forced_steps": 0, "branch_points": 0, "dead_ends": 0, "climb_moves": 0,
             "max_branching": 0}
    visited: set[int] = set()
    discovered_sos: set[int] = set()
    parent_of: dict[int, tuple] = {}
    t_start = time.perf_counter()
    complete = True

    try:
        for seed in alive:
            S0 = close(g.species_mask[seed])
            if S0 in visited or S0 & dead:
                continue
            stack = [S0]
            visited.add(S0)
            while stack:
                S = stack.pop()
                stats["states_resolved"] += 1
                if stats["states_resolved"] % 256 == 0 and time_budget_s is not None \
                        and time.perf_counter() - t_start > time_budget_s:
                    raise _TimeBudgetExceeded()
                present = present_ercs(g, S)
                stats["presence_scans"] += 1
                req, _prod = req_prod_of(g, present)

                if req:
                    best = None
                    for s in _bits(req):
                        cands = [m for m in mp.get(s, []) if g.species_mask[m] & ~S]
                        if best is None or len(cands) < len(best):
                            best = cands
                            if len(best) <= 1:
                                break
                    if not best:
                        stats["dead_ends"] += 1
                        continue
                    if len(best) == 1:
                        stats["forced_steps"] += 1
                    else:
                        stats["branch_points"] += 1
                        stats["max_branching"] = max(stats["max_branching"], len(best))
                    moves = best
                else:
                    discovered_sos.add(S)
                    moves = [f for f in alive
                             if g.species_mask[f] & S and g.species_mask[f] & ~S]
                    stats["climb_moves"] += len(moves)

                for w in moves:
                    S_next = close(S | g.species_mask[w])
                    if S_next & dead or S_next in visited:
                        continue
                    visited.add(S_next)
                    parent_of[S_next] = (S, w)
                    stack.append(S_next)
    except _TimeBudgetExceeded:
        complete = False

    if verbose:
        print(f"  [req-directed] {stats['states_resolved']} states, {len(discovered_sos)} SOs, "
              f"{stats['forced_steps']} forced / {stats['branch_points']} branch points "
              f"(max {stats['max_branching']}), {stats['dead_ends']} dead ends, "
              f"complete={complete}", flush=True)
    return build_result(discovered_sos, stats, parent_of, complete=complete)


# ---------------------------------------------------------------------------
# Irreducible semi-organizations (2026-10-06)
# ---------------------------------------------------------------------------
#
# The SO lattice (SOs under X ∨ Y = clos(X ∪ Y)) is generated by its
# join-irreducible elements: X is irreducible iff J(X) := ⋁{Y ∈ SO : Y ⊊ X}
# is strictly smaller than X. Elementary SOs (SO_0) are the irreducibles with
# J(X) = E_∅. Every SO is the join of the irreducibles below it, so the
# irreducibles are the whole structural content; the rest is joins.
#
# How they are found:
#  * F2: if X is irreducible and E ⊆ X is an ERC not in J(X) (its novelty),
#    X is the ⊆-minimal SO containing E. So it suffices to compute, for every
#    live ERC E, the minimal SOs containing E.
#  * Completion: from clos(E), while req ≠ ∅ pick s ∈ req with fewest minimal
#    producers and extend by each one (minimal productive complements); stop
#    at the first SO (req = ∅). Some branch always stays inside any SO X ⊇ E
#    (see the completeness note above explore_requirement_directed).
#  * Subsumption: states are expanded in increasing size; once an SO Y ∋ E is
#    known, every state ⊋ Y is cut (anything above it is a non-minimal SO
#    containing E). With size order this yields exactly the minimal SOs
#    containing E, and no others.
#  * F3: a minimal SO containing E that is reducible is a SYNERGETIC join of
#    the SOs below it (their join fires E's reaction, none of them does).
#    The irreducibility test is F4: X irreducible iff clos(∪ found SOs ⊊ X) ≠ X.


def minimal_sos_shared(g: FundamentalGraph, ercs, *, alive_mask: int | None = None,
                       time_budget_s: float | None = None, seeds=None,
                       dominance: bool = True) -> dict:
    """
    Min(E) for every seed ERC E, computed by ONE best-first completion search
    shared by all seeds (paper: Algorithm 1 with incremental completion and
    shared states).

    * Canonical states: every distinct closed set is ONE state, expanded at
      most once, in increasing size (ties by mask value). It carries a label
      L = bitmask of the seeds whose own search (Algorithm 1, lines 3-14)
      would handle it; a state produced by several parents gets the union.
      A child is always larger than its parent, so it is still pending when
      a later parent adds labels to it.
    * Pruning: when a state S is taken, a seed E is removed from L(S) if a
      semi-organization Y with E ⊆ Y ⊊ S is already known (found from any
      seed). Every SO reached from S then strictly contains Y, so it is not
      minimal for E. This prunes at least as much as the per-seed test
      "Y ∈ F_E, Y ⊊ S", and the correctness proof of Algorithm 1 applies
      verbatim (states are taken in size order; a minimal SO's own chain is
      never pruned for its seed).
    * Incremental completion: ClosureSystem.extend (pyCOT library).
    * Sibling dominance (dominance=True): of the completions of one state,
      only the ⊆-minimal ones are kept. If S ∨ E1 ⊊ S ∨ E2 ⊆ X for an SO X,
      the chain to X can go through S ∨ E1 instead, so no member of any
      Min(E) is lost (the proof of Algorithm 1 picks, at each step, a
      completion inside X; a minimal one inside X always exists).

    seeds: iterable of ERC indices (default: all live ERCs).
    Returns the same dict as minimal_sos_per_erc_reference.
    """
    import heapq
    dead = ~alive_mask if alive_mask is not None else 0
    alive = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
    seeds = alive if seeds is None else [i for i in seeds if i in set(alive)]
    mp = minimal_producers(g, alive_mask)
    cs = ClosureSystem(ercs, g)
    close = cs.close
    masks = g.species_mask
    pop = lambda m: bin(m).count("1")
    stats = {"states": 0, "forced_steps": 0, "branch_points": 0, "dead_ends": 0,
             "subsumed": 0, "seeds": len(seeds), "label_merges": 0, "dominated": 0,
             "closures": 0}
    rec: dict[int, list] = {}          # S -> [P, rho, pr, label]  (pending states)
    heap: list = []
    for e in seeds:
        S, P, rho, pr = cs.extend(cs.EMPTY, 1 << e)
        stats["closures"] += 1
        if S & dead:
            continue
        r = rec.get(S)
        if r is None:
            rec[S] = [P, rho, pr, 1 << e]
            heapq.heappush(heap, (pop(S), S))
        else:
            r[3] |= 1 << e
    minimal: dict[int, set] = {e: set() for e in seeds}
    found_P: list[tuple[int, int]] = []      # (Y, P(Y)) for every SO found
    containing: dict[int, list[int]] = {}    # ERC index -> indices into found_P of SOs containing it
    t0 = time.perf_counter()
    complete = True
    try:
        while heap:
            _, S = heapq.heappop(heap)
            P, rho, pr, L = rec.pop(S)
            stats["states"] += 1
            if time_budget_s is not None and stats["states"] % 256 == 0 \
                    and time.perf_counter() - t0 > time_budget_s:
                raise _TimeBudgetExceeded()
            # pruning: drop seeds contained in a known SO strictly inside S
            for e in _bits(L):
                if not (L >> e & 1):
                    continue
                for k in containing.get(e, ()):
                    Y, PY = found_P[k]
                    if Y & ~S == 0:            # Y ⊆ S, and Y != S (S not yet found)
                        L &= ~PY
                        break
            rq = rho & ~pr
            if not rq:                          # S is a semi-organization: record it for pruning
                k = len(found_P)
                found_P.append((S, P))
                for j in _bits(P):
                    containing.setdefault(j, []).append(k)
                for e in _bits(L):              # and as a member of Min(E) for its remaining seeds
                    minimal[e].add(S)
                if not L:
                    stats["subsumed"] += 1
                continue
            if not L:
                stats["subsumed"] += 1
                continue
            best = None
            for s in _bits(rq):
                c = [m for m in mp.get(s, []) if masks[m] & ~S]
                if best is None or len(c) < len(best):
                    best = c
                    if len(best) <= 1:
                        break
            if not best:
                stats["dead_ends"] += 1
                continue
            stats["forced_steps" if len(best) == 1 else "branch_points"] += 1
            kids = []
            for w in best:
                Sn, Pn, rn, pn = cs.extend((S, P, rho, pr), 1 << w)
                stats["closures"] += 1
                if not (Sn & dead):
                    kids.append((Sn, Pn, rn, pn))
            if dominance and len(kids) > 1:
                # keep only the ⊆-minimal completions of S (Lemma "Sibling dominance")
                ks = [k[0] for k in kids]
                kept = [k for k in kids
                        if not any(o != k[0] and o & ~k[0] == 0 for o in ks)]
                stats["dominated"] += len(kids) - len(kept)
                kids = kept
            for Sn, Pn, rn, pn in kids:
                r = rec.get(Sn)
                if r is None:
                    rec[Sn] = [Pn, rn, pn, L]
                    heapq.heappush(heap, (pop(Sn), Sn))
                else:
                    r[3] |= L
                    stats["label_merges"] += 1
    except _TimeBudgetExceeded:
        complete = False
    all_sos: set[int] = set()
    for v in minimal.values():
        all_sos |= v
    return {"minimal": minimal, "sos": all_sos, "close": close, "stats": stats,
            "complete": complete}


def minimal_sos_lifted(g: FundamentalGraph, ercs, *, alive_mask: int | None = None,
                       time_budget_s: float | None = None) -> dict:
    """
    Min(E) for every live ERC E, processing the ERCs level by level up the
    ERC hierarchy and LIFTING the start of each search (paper: Proposition
    "Lifting"):

      if E1 ⊊ E2 and Min(E1) = {Y}, every member of Min(E2) contains Y;
      hence the search for E2 may start from the generator
          {E2} ∪ {ERCs of Y : E1 ⊊ E2, Min(E1) = {Y}}
      whose join B = E2 ∨ ⋁Y is contained in every member of Min(E2).

    Within a level, the seeds share one best-first search exactly as in
    minimal_sos_shared (canonical states, seed labels, pruning by every known
    SO). Across levels, the children of every expanded state are cached
    (they depend on the state only), so a state re-entered by a higher level
    costs no closure computation.
    Returns the same dict as minimal_sos_per_erc_reference.
    """
    import heapq
    dead = ~alive_mask if alive_mask is not None else 0
    alive = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
    alive_set = set(alive)
    mp = minimal_producers(g, alive_mask)
    cs = ClosureSystem(ercs, g)
    close = cs.close
    masks = g.species_mask
    pop = lambda m: bin(m).count("1")
    lower = {i: [j for j in g.descendants[i] if j in alive_set] for i in alive}
    level: dict[int, int] = {}
    for i in sorted(alive, key=lambda i: len(lower[i])):
        level[i] = 1 + max((level[j] for j in lower[i]), default=-1)
    by_level: dict[int, list[int]] = {}
    for i in alive:
        by_level.setdefault(level[i], []).append(i)

    stats = {"states": 0, "forced_steps": 0, "branch_points": 0, "dead_ends": 0,
             "subsumed": 0, "seeds": len(alive), "label_merges": 0,
             "closures": 0, "cache_hits": 0, "lifted_seeds": 0}
    minimal: dict[int, set] = {e: set() for e in alive}
    found_P: list[tuple[int, int]] = []
    found_set: set[int] = set()
    P_of: dict[int, int] = {}
    containing: dict[int, list[int]] = {}
    children: dict[int, list] = {}           # expanded non-SO state -> [(Sn, Pn, rn, pn), ...]
    t0 = time.perf_counter()
    complete = True
    try:
        for lv in sorted(by_level):
            rec: dict[int, list] = {}
            heap: list = []
            for e in by_level[lv]:
                lift = 1 << e
                for j in lower[e]:
                    if len(minimal[j]) == 1:
                        Y = next(iter(minimal[j]))
                        lift |= P_of[Y]
                if lift != 1 << e:
                    stats["lifted_seeds"] += 1
                S, P, rho, pr = cs.extend(cs.EMPTY, lift)
                stats["closures"] += 1
                if S & dead:
                    continue
                r = rec.get(S)
                if r is None:
                    rec[S] = [P, rho, pr, 1 << e]
                    heapq.heappush(heap, (pop(S), S))
                else:
                    r[3] |= 1 << e
            while heap:
                _, S = heapq.heappop(heap)
                P, rho, pr, L = rec.pop(S)
                stats["states"] += 1
                if time_budget_s is not None and stats["states"] % 256 == 0 \
                        and time.perf_counter() - t0 > time_budget_s:
                    raise _TimeBudgetExceeded()
                for e in _bits(L):
                    if not (L >> e & 1):
                        continue
                    for k in containing.get(e, ()):
                        Y, PY = found_P[k]
                        if Y != S and Y & ~S == 0:
                            L &= ~PY
                            break
                if not (rho & ~pr):                      # S is a semi-organization
                    if S not in found_set:
                        found_set.add(S)
                        P_of[S] = P
                        k = len(found_P)
                        found_P.append((S, P))
                        for j in _bits(P):
                            containing.setdefault(j, []).append(k)
                    for e in _bits(L):
                        minimal[e].add(S)
                    if not L:
                        stats["subsumed"] += 1
                    continue
                if not L:
                    stats["subsumed"] += 1
                    continue
                kids = children.get(S)
                if kids is None:
                    rq = rho & ~pr
                    best = None
                    for s in _bits(rq):
                        c = [m for m in mp.get(s, []) if masks[m] & ~S]
                        if best is None or len(c) < len(best):
                            best = c
                            if len(best) <= 1:
                                break
                    kids = []
                    for w in best or ():
                        Sn, Pn, rn, pn = cs.extend((S, P, rho, pr), 1 << w)
                        stats["closures"] += 1
                        if not (Sn & dead):
                            kids.append((Sn, Pn, rn, pn))
                    if len(kids) > 1:                    # sibling dominance
                        ks = [k[0] for k in kids]
                        kids = [k for k in kids
                                if not any(o != k[0] and o & ~k[0] == 0 for o in ks)]
                    children[S] = kids
                    if not best:
                        stats["dead_ends"] += 1
                    else:
                        stats["forced_steps" if len(best) == 1 else "branch_points"] += 1
                else:
                    stats["cache_hits"] += 1
                for Sn, Pn, rn, pn in kids:
                    r = rec.get(Sn)
                    if r is None:
                        rec[Sn] = [Pn, rn, pn, L]
                        heapq.heappush(heap, (pop(Sn), Sn))
                    else:
                        r[3] |= L
                        stats["label_merges"] += 1
    except _TimeBudgetExceeded:
        complete = False
    all_sos: set[int] = set()
    for v in minimal.values():
        all_sos |= v
    return {"minimal": minimal, "sos": all_sos, "close": close, "stats": stats,
            "complete": complete}


def minimal_sos_per_erc(g: FundamentalGraph, ercs, *, alive_mask: int | None = None,
                        time_budget_s: float | None = None, method: str = "shared",
                        seeds=None) -> dict:
    """
    For every live ERC E: the ⊆-minimal semi-organizations containing E.
    method="shared" (default): minimal_sos_shared (incremental completion,
    one canonical state per closed set, pruning across seeds).
    method="reference": the original per-seed search with full closure at
    every state, kept for validation and timing comparisons.
    """
    if method == "shared":
        return minimal_sos_shared(g, ercs, alive_mask=alive_mask,
                                  time_budget_s=time_budget_s, seeds=seeds)
    if method == "lifted":
        return minimal_sos_lifted(g, ercs, alive_mask=alive_mask, time_budget_s=time_budget_s)
    if method != "reference":
        raise ValueError(f"unknown method {method!r}")
    return minimal_sos_per_erc_reference(g, ercs, alive_mask=alive_mask,
                                         time_budget_s=time_budget_s)


def minimal_sos_per_erc_reference(g: FundamentalGraph, ercs, *, alive_mask: int | None = None,
                                  time_budget_s: float | None = None) -> dict:
    """
    For every live ERC E: the ⊆-minimal semi-organizations containing E,
    by req-completion with subsumption pruning (see block comment above).
    Per-seed search, full closure and full ERC scan at every state.

    Returns {'minimal': {E: set of SO masks}, 'sos': set of all of them,
             'close': exact closure function, 'stats': {...}, 'complete': bool}.
    """
    import heapq
    dead = ~alive_mask if alive_mask is not None else 0
    alive = [i for i in range(g.n) if not (g.species_mask[i] & dead)]
    mp = minimal_producers(g, alive_mask)
    close = ClosureSystem(ercs, g).close
    pop = lambda m: bin(m).count("1")
    minimal: dict[int, set] = {}
    all_sos: set[int] = set()
    stats = {"states": 0, "forced_steps": 0, "branch_points": 0, "dead_ends": 0,
             "subsumed": 0, "seeds": len(alive)}
    t0 = time.perf_counter()
    complete = True
    try:
        for seed in alive:
            S0 = close(g.species_mask[seed])
            if S0 & dead:
                continue
            found: list[int] = []
            heap = [(pop(S0), S0)]
            seen = {S0}
            while heap:
                _, S = heapq.heappop(heap)
                stats["states"] += 1
                if time_budget_s is not None and stats["states"] % 256 == 0 \
                        and time.perf_counter() - t0 > time_budget_s:
                    raise _TimeBudgetExceeded()
                if any(Y & ~S == 0 and Y != S for Y in found):
                    stats["subsumed"] += 1          # contains a smaller SO ∋ seed
                    continue
                rq, _ = req_prod_of(g, present_ercs(g, S))
                if not rq:
                    found.append(S)                 # first SO on this branch: stop
                    continue
                best = None
                for s in _bits(rq):
                    c = [m for m in mp.get(s, []) if g.species_mask[m] & ~S]
                    if best is None or len(c) < len(best):
                        best = c
                        if len(best) <= 1:
                            break
                if not best:
                    stats["dead_ends"] += 1
                    continue
                stats["forced_steps" if len(best) == 1 else "branch_points"] += 1
                for w in best:
                    Sn = close(S | g.species_mask[w])
                    if not (Sn & dead) and Sn not in seen:
                        seen.add(Sn)
                        heapq.heappush(heap, (pop(Sn), Sn))
            minimal[seed] = set(found)
            all_sos.update(found)
    except _TimeBudgetExceeded:
        complete = False
    return {"minimal": minimal, "sos": all_sos, "close": close, "stats": stats,
            "complete": complete}


def irreducible_sos(sos, close, *, bottom: int = 0) -> dict:
    """
    Split the minimal SOs containing single ERCs into join-irreducible
    (elementary or not) and reducible ones (F4). For each irreducible X also
    return J(X), its unique lower cover inside the set.
    Must be given ALL minimal SOs (every irreducible below X must be present).

    bottom: the inflow closure E_∅ (rn_data.E0_mask). It is the bottom of the
    lattice, contained in every SO, and -- as in the paper -- neither
    elementary nor irreducible; the E_∅-only SO is dropped from the result.
    """
    order = sorted((m for m in sos if m & ~bottom), key=lambda m: bin(m).count("1"))
    irreducible, elementary, reducible, lower = [], [], [], {}
    for X in order:
        below = [Y for Y in order if Y != X and Y & ~X == 0]
        U = 0
        for Y in below:
            U |= Y
        J = close(U) if below else 0
        if J == X:
            reducible.append(X)
        else:
            irreducible.append(X)
            lower[X] = J
            if not below:
                elementary.append(X)
    return {"irreducible": irreducible, "elementary": elementary,
            "reducible": reducible, "lower_cover": lower}


class JoinTyper:
    """
    Classify the join of two SOs A, B (reaction level, E_∅ excluded):
      'nested'        : one contains the other
      'disjoint'      : no shared species and no new reaction (join not connected)
      'synergetic'    : R(A ∨ B) ⊋ R(A) ∪ R(B)  (new reactions fire; if A, B share
                        no species the new reactions bridge them)
      'coupled'       : free join, some shared species is consumed by A or B
      'decoupled'     : free join, every shared species is only produced
    and give the witness species set (shared species, or the products-side of
    the new reactions for synergetic joins). Organization status:
      decoupled  : ORG(A ∨ B) <=> ORG(A) and ORG(B)
      coupled    : ORG(A) and ORG(B) => ORG(A ∨ B)   (converse can fail: cooperation)
      synergetic : no inheritance
    """
    def __init__(self, rn_data, close):
        self.rn = rn_data
        self.close = close
        self.e0 = rn_data.E0_mask
        self._R: dict[int, frozenset] = {}

    def R(self, X: int) -> frozenset:
        if X not in self._R:
            Xe = X | self.e0
            self._R[X] = frozenset(r for r in range(self.rn.n_reactions)
                                   if self.rn.supp_raw[r] & ~Xe == 0)
        return self._R[X]

    def supp(self, X: int) -> int:
        m = 0
        for r in self.R(X):
            m |= self.rn.supp_raw[r]
        return m

    def classify(self, A: int, B: int) -> tuple[str, int, int]:
        """Returns (kind, join_mask, witness_mask)."""
        if A & ~B == 0 or B & ~A == 0:
            return "nested", A | B, 0
        Z = A & B & ~self.e0
        J = self.close(A | B)
        new = self.R(J) - (self.R(A) | self.R(B))
        if not Z and not new:
            return "disjoint", J, 0     # nothing shared, nothing bridges them
        if new:                          # includes bridging joins of species-disjoint SOs
            w = 0
            for r in new:
                w |= self.rn.supp_raw[r]
            return "synergetic", J, w
        consumed = Z & (self.supp(A) | self.supp(B))
        if consumed:
            return "coupled", J, consumed
        return "decoupled", J, Z


def join_lattice(generators, typer: JoinTyper, *, cap: int = 200000,
                 org_of=None) -> dict:
    """
    All connected SOs, as joins of `generators` = ALL minimal SOs containing
    single ERCs (minimal_sos_per_erc()['sos']), each new element being a ∨ b
    with b a generator sharing a (non-inflow) species with a.

    Why all minimal SOs and not only the irreducibles: the irreducibles
    generate the lattice algebraically, but a connected SO can be the join of
    irreducibles that share no species, bridged by a reaction needing all of
    them (Y = {a,b}, Z = {c,d} cycles + a + c -> a + c + e). The bridging SO
    is itself a minimal SO containing an ERC (here clos({a,c})), and inside
    any connected SO X the minimal SOs of its ERCs overlap whenever the ERCs
    do, so overlap-chains of generators reach every connected X.
    Stops at `cap` elements (then 'capped' = True).

    org_of: optional function mask -> bool (LP). When given, organization
    status is propagated by the inheritance rules and the LP is only called
    when a rule cannot decide; 'lp_calls' counts those.
    """
    gens = list(generators)
    L = {x: "generator" for x in gens}
    org: dict[int, bool] = {}
    lp_calls = 0
    if org_of is not None:
        for x in gens:
            org[x] = org_of(x); lp_calls += 1
    kinds = {"synergetic": 0, "coupled": 0, "decoupled": 0}
    frontier = list(gens)
    capped = False
    while frontier and not capped:
        nxt = []
        for a in frontier:
            for b in gens:
                if not (a & b & ~typer.e0) or a & ~b == 0 or b & ~a == 0:
                    continue
                J = typer.close(a | b)
                if J in L:
                    continue
                kind, J, _ = typer.classify(a, b)
                kinds[kind] = kinds.get(kind, 0) + 1
                L[J] = kind
                if org_of is not None:
                    if kind == "decoupled":
                        org[J] = org[a] and org[b]
                    elif kind == "coupled" and org[a] and org[b]:
                        org[J] = True
                    else:
                        org[J] = org_of(J); lp_calls += 1
                nxt.append(J)
                if len(L) >= cap:
                    capped = True
                    break
            if capped:
                break
        frontier = nxt
    return {"sos": set(L), "join_kind": L, "org": org, "lp_calls": lp_calls,
            "kinds": kinds, "capped": capped}
