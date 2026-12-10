"""
corpus_scaling.py -- Algorithm 1 of main.tex on the genome-scale networks
(corpus (ii), Section 3.3) and on the binary polymer networks (Section 3.4).

  "ercwise" columns  Algorithm 1: every live ERC is a seed and all seeds
                     share one search; gen_v2.engine.minimal_sos_shared.
                     These are the times, states, |F| and |Irr| reported in
                     the paper.
  "hier" columns     cross-check only: the hierarchical exploration of
                     earlier versions of the paper
                     (gen_v2.engine.minimal_sos_lifted); same_min records
                     that both return the same Min(E) for every live ERC.

Per network the script records structural features of the ERC hierarchy,
the time (minimum over REPEATS interleaved runs) and the number of states,
and computes |F|, |Irr| and the elementary semi-organizations
(gen_v2.engine.irreducible_sos). The fundamental synergies are computed for
descriptive statistics only (t_syn); Algorithm 1 does not use them.

Networks: every network found by discover_networks with at least
MIN_REACTIONS reactions; each is processed in its own process with a wall-
clock limit of NETWORK_TIMEOUT_S (ERC and synergy computation dominate on
the largest ones). The CSV is appended to as networks finish, and networks
already present in it are skipped, so an interrupted run can be resumed.

Run:  python corpus_scaling.py          metabolic networks, one at a time
      python corpus_scaling.py bpm      binary polymer networks of
                                        bpm_generate.py, BPM_WORKERS at a time,
                                        in increasing order of size. Each
                                        exploration gets BPM_S_PER_RXN seconds
                                        per reaction; a search that exceeds it
                                        is recorded as status search_timeout
                                        with the structural features and the
                                        number of minimal semi-organizations
                                        found so far, and the hierarchical
                                        exploration is not run when the
                                        ERC-wise one timed out. After
                                        BPM_STOP_AFTER consecutive timeouts no
                                        further network is started; the rest
                                        are recorded as not_run.
"""
from __future__ import annotations

import csv
import multiprocessing as mp
import os
import sys
import time

_here = os.path.dirname(os.path.abspath(__file__))
_proj = os.path.normpath(os.path.join(_here, ".."))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
for _p in (_proj, os.path.join(_repo, "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# -- CONFIG -----------------------------------------------------------------
MIN_REACTIONS = 300            # candidates; the analysis keeps networks with >= MIN_LIVE live ERCs
MAX_REACTIONS = 10**7
NETWORK_TIMEOUT_S = 3600.0     # per network, whole pipeline
SEARCH_BUDGET_S = 1800.0       # per search
REPEATS = 3                    # timed runs per strategy (interleaved); the minimum is kept
OUT_CSV = os.path.join(_here, "scaling_results.csv")
BPM_DIR = os.path.join(_repo, "data", "synthetic", "binary_polymer")
BPM_CSV = os.path.join(_here, "scaling_bpm.csv")
BPM_S_PER_RXN = 1.0           # search budget per exploration: seconds per reaction
BPM_WALL_BASE_S = 300.0       # whole-network limit: BPM_WALL_BASE_S + 3 s per reaction
BPM_STOP_AFTER = 20
BPM_WORKERS = 4
# ---------------------------------------------------------------------------

FIELDS = ["network", "status", "n_reactions", "n_species", "n_ercs_noE0", "n_live",
          "hier_depth", "hier_width", "live_levels",
          "n_fund_syn", "n_fund_comp", "syn_degree_mean", "syn_degree_max", "n_persistent",
          "minprod_mean", "minprod_max", "frac_unique_min", "mean_min_size",
          "lifted_frac", "n_minimal_sos", "n_irreducible", "n_elementary", "same_min",
          "t_ercs", "t_syn",
          "t_ercwise", "states_ercwise", "closures_ercwise",
          "t_hier", "states_hier", "closures_hier", "cache_hits_hier",
          "found_ercwise", "found_hier"]


def _levels(desc, idx):
    """Longest containment chain below each ERC in idx (restricted to idx)."""
    s = set(idx)
    lv = {}
    for i in sorted(idx, key=lambda i: len(desc[i])):
        lv[i] = 1 + max((lv[j] for j in desc[i] if j in s), default=-1)
    return lv


def process(name: str, path: str, q, search_budget: float | None = None,
            stop_on_timeout: bool = False) -> None:
    budget = SEARCH_BUDGET_S if search_budget is None else search_budget
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        from pyCOT.io.functions import read_txt
        from pyCOT.analysis.organizations.io_pyCOT import build_rndata
        from pyCOT.analysis.organizations.erc import compute_ercs
        from pyCOT.analysis.organizations.hierarchy import build_hierarchy
        from pyCOT.analysis.organizations.synergy import compute_synergies_basis_first
        from pyCOT.analysis.organizations.complementarity import compute_complementarities
        from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph
        from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                             max_semiorganization_species)
        from gen_v2.engine import (minimal_sos_shared, minimal_sos_lifted, irreducible_sos,
                                   requirement_or_degrees)
        row = {"network": name, "status": "ok"}
        rn = build_rndata(read_txt(path), network_id=name)
        t = time.perf_counter(); ercs = compute_ercs(rn, verify=False); row["t_ercs"] = round(time.perf_counter() - t, 2)
        hier = build_hierarchy(ercs)
        t = time.perf_counter(); syn = compute_synergies_basis_first(ercs, hier); row["t_syn"] = round(time.perf_counter() - t, 2)
        comp = compute_complementarities(ercs, hier, syn)
        g = FundamentalGraph(ercs, hier, syn, comp)
        n = g.n
        act, _ = compute_max_semiorganization(ercs)
        am = max_semiorganization_species(ercs, act) | rn.E0_mask
        e0 = [i for i in range(n) if rn.E0_mask and g.species_mask[i] == rn.E0_mask]
        alive = [i for i in range(n) if not (g.species_mask[i] & ~am)]
        live = [i for i in alive if i not in e0]
        desc = [g.descendants[i] for i in range(n)]
        lv_all = _levels(desc, list(range(n)))
        per_level = {}
        for i, v in lv_all.items():
            per_level[v] = per_level.get(v, 0) + 1
        lv_live = _levels(desc, alive)
        syn_deg = [len(g.syn_from.get(i, [])) for i in range(n)]
        deg = requirement_or_degrees(g, am)
        degv = [v for v in deg.values() if v > 0]
        row.update(n_reactions=rn.n_reactions, n_species=rn.n_species, n_ercs_noE0=n - len(e0),
                   n_live=len(live), hier_depth=max(lv_all.values(), default=0),
                   hier_width=max(per_level.values(), default=0),
                   live_levels=1 + max(lv_live.values(), default=-1),
                   n_fund_syn=len(syn.fundamental), n_fund_comp=len(comp.fundamental),
                   syn_degree_mean=round(sum(syn_deg) / n, 3) if n else 0, syn_degree_max=max(syn_deg, default=0),
                   n_persistent=sum(1 for e in ercs if e.is_persistent()),
                   minprod_mean=round(sum(degv) / len(degv), 3) if degv else 0,
                   minprod_max=max(degv, default=0))
        best = {"ercwise": None, "hier": None}
        res = {}
        timed_out = set()
        for _ in range(REPEATS):
            for key, fn in (("ercwise", minimal_sos_shared), ("hier", minimal_sos_lifted)):
                if key in timed_out or (stop_on_timeout and key == "hier" and "ercwise" in timed_out):
                    continue
                t = time.perf_counter()
                R = fn(g, ercs, alive_mask=am, time_budget_s=budget)
                dt = time.perf_counter() - t
                if not R["complete"]:
                    if not stop_on_timeout:
                        raise TimeoutError(f"{key} search exceeded {budget}s")
                    row[f"found_{key}"] = len(R["sos"])
                    row[f"states_{key}"] = R["stats"]["states"]
                    row["status"] = "search_timeout"
                    timed_out.add(key)
                    continue
                best[key] = dt if best[key] is None else min(best[key], dt)
                res[key] = R
        if row["status"] != "ok":
            q.put(row)
            return
        A, B = res["ercwise"], res["hier"]
        row["same_min"] = all(A["minimal"].get(e, set()) == B["minimal"].get(e, set())
                              for e in set(A["minimal"]) | set(B["minimal"]))
        sizes = [len(A["minimal"][e]) for e in live if e in A["minimal"]]
        row.update(frac_unique_min=round(sum(1 for s in sizes if s == 1) / len(sizes), 4) if sizes else 0,
                   mean_min_size=round(sum(sizes) / len(sizes), 3) if sizes else 0,
                   lifted_frac=round(B["stats"]["lifted_seeds"] / max(1, len(alive)), 4),
                   t_ercwise=round(best["ercwise"], 4), states_ercwise=A["stats"]["states"],
                   t_hier=round(best["hier"], 4), states_hier=B["stats"]["states"],
                   closures_hier=B["stats"]["closures"], cache_hits_hier=B["stats"]["cache_hits"])
        row["closures_ercwise"] = A["stats"]["closures"]
        I = irreducible_sos(A["sos"], A["close"], bottom=rn.E0_mask)
        row.update(n_minimal_sos=len(A["sos"]), n_irreducible=len(I["irreducible"]),
                   n_elementary=len(I["elementary"]))
        q.put(row)
    except Exception as exc:
        q.put({"network": name, "status": f"error: {exc!r}"[:200]})


def main():
    from gen_v2.networks import discover_networks
    nets = discover_networks(MIN_REACTIONS, MAX_REACTIONS)
    done = set()
    if os.path.exists(OUT_CSV):
        with open(OUT_CSV, newline="", encoding="utf-8") as fh:
            done = {r["network"] for r in csv.DictReader(fh)}
    else:
        with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS).writeheader()
    todo = [(n, p, r) for n, p, r in nets if n not in done]
    print(f"[scaling] {len(nets)} networks with >= {MIN_REACTIONS} reactions, {len(todo)} to do", flush=True)
    ctx = mp.get_context("spawn")
    for i, (name, path, nrx) in enumerate(todo, 1):
        q = ctx.Queue()
        p = ctx.Process(target=process, args=(name, path, q))
        t0 = time.perf_counter()
        p.start()
        row = None
        while p.is_alive() and time.perf_counter() - t0 < NETWORK_TIMEOUT_S:
            try:
                row = q.get(timeout=5)
                break
            except Exception:
                pass
        if row is None:
            try:
                row = q.get(timeout=1)
            except Exception:
                row = {"network": name, "status": f"timeout {NETWORK_TIMEOUT_S:.0f}s", "n_reactions": nrx}
        if p.is_alive():
            p.terminate()
        p.join()
        for attempt in range(60):
            try:
                with open(OUT_CSV, "a", newline="", encoding="utf-8") as fh:
                    csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore").writerow(row)
                break
            except PermissionError:
                time.sleep(0.5)
        print(f"  [{i}/{len(todo)}] {name} ({nrx} rxn): {row.get('status')} live={row.get('n_live')} "
              f"ercwise={row.get('t_ercwise')} hier={row.get('t_hier')} same={row.get('same_min')} "
              f"wall={time.perf_counter() - t0:.0f}s", flush=True)


def main_bpm():
    import glob
    nets = []
    for p in sorted(glob.glob(os.path.join(BPM_DIR, "bpm_*.txt"))):
        with open(p, encoding="utf-8") as fh:
            nrx = sum(1 for line in fh if ":" in line and not line.startswith("#"))
        nets.append((os.path.splitext(os.path.basename(p))[0], p, nrx))
    done = set()
    if os.path.exists(BPM_CSV):
        with open(BPM_CSV, newline="", encoding="utf-8") as fh:
            done = {r["network"] for r in csv.DictReader(fh)}
    else:
        with open(BPM_CSV, "w", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS).writeheader()
    todo = sorted((t for t in nets if t[0] not in done), key=lambda t: t[2])
    print(f"[scaling-bpm] {len(nets)} networks, {len(todo)} to do, {BPM_WORKERS} workers", flush=True)
    streak = 0
    ctx = mp.get_context("spawn")
    running = []          # (name, nrx, process, queue, t0)
    i = 0
    t_all = time.perf_counter()

    def finish(name, nrx, p, q, t0, row):
        nonlocal streak
        streak = streak + 1 if row.get("status") != "ok" else 0
        if p.is_alive():
            p.terminate()
        p.join()
        with open(BPM_CSV, "a", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore").writerow(row)
        print(f"  {name} ({nrx} rxn): {row.get('status')} live={row.get('n_live')} "
              f"ercwise={row.get('t_ercwise')} hier={row.get('t_hier')} found={row.get('found_ercwise')} "
              f"wall={time.perf_counter() - t0:.0f}s total={time.perf_counter() - t_all:.0f}s", flush=True)

    while todo or running:
        if streak >= BPM_STOP_AFTER and todo:
            print(f"[scaling-bpm] {streak} consecutive timeouts: {len(todo)} networks not run", flush=True)
            with open(BPM_CSV, "a", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
                for name, path, nrx in todo:
                    w.writerow({"network": name, "status": "not_run", "n_reactions": nrx})
            todo = []
        while todo and len(running) < BPM_WORKERS:
            name, path, nrx = todo.pop(0)
            q = ctx.Queue()
            p = ctx.Process(target=process, args=(name, path, q, BPM_S_PER_RXN * nrx, True))
            p.start()
            running.append((name, nrx, p, q, time.perf_counter()))
        time.sleep(0.5)
        still = []
        for name, nrx, p, q, t0 in running:
            row = None
            try:
                row = q.get_nowait()
            except Exception:
                pass
            wall = BPM_WALL_BASE_S + 3 * BPM_S_PER_RXN * nrx
            if row is None and time.perf_counter() - t0 > wall:
                row = {"network": name, "status": f"timeout {wall:.0f}s", "n_reactions": nrx}
            if row is None and not p.is_alive():
                try:
                    row = q.get(timeout=2)
                except Exception:
                    row = {"network": name, "status": "error: worker died", "n_reactions": nrx}
            if row is None:
                still.append((name, nrx, p, q, t0))
            else:
                finish(name, nrx, p, q, t0, row)
        running = still


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "bpm":
        main_bpm()
    else:
        main()
