"""
compare_centler.py -- head-to-head comparison with the constructive algorithm
of Centler et al. (2008) (reimplemented in centler_constructive.py, checked
by centler_validate.py), run in stages of increasing network size that stop
as soon as the difference is clear.

Stages (number of reactions): stage 0 = the correctness corpus (BioModels
networks with status "ok" in bruteforce_results.csv, MIN_RXN to 80 reactions); then the biochemical networks of the corpus with 81-250
reactions, and from there on doubling: 251-500, 501-1000, 1001-2000, ...
From every stage a random sample of SAMPLE networks (seed SEED; all of them if
fewer) is run.

Compared: the time from the reactions to a basis of the semi-organizations.

  ours      ERCs + hierarchy + X^max, Algorithm 1 (minimal_sos_shared), and the
            irreducible semi-organizations (irreducible_sos): the minimal
            basis Irr (every semi-organization is a join of irreducibles,
            and no irreducible is a join of others).
  centler   the constructive algorithm of Centler et al. (2008) by its two
            procedures, each in its own child process with the full budget:
            basis   Supplement 1.3 (steps 1-3): O_init u O_wo, the connected
                    semi-organizations of the network (connected variant,
                    Supplement 1.2) and of the network without inflow, from
                    whose organizations their basis is formed (it is not
                    minimal);
            direct  Algorithm I, Step 1 (computeSemiOrganizations): all closed
                    semi-self-maintaining sets, the procedure behind the
                    "Organizations" column of their Table 1.
            The comparison uses, for every network, the faster of the two
            (t_centler_best); see audit_centler/AUDIT.md.

Recorded besides the times: |Irr|, |O_basis| and its reactive members
(prod(R_X) = X in the network they were computed in; the others are
non-reactive sets such as single species on which no reaction
fires: closed and trivially semi-self-maintaining, so semi-organizations in
the 2008 sense, but not members of J), how many irreducibles appear in
O_basis (irr_in_centler), and the same quantities for O_init alone (the
"connected organizations" their tool reports; with inflow it is not a basis,
because components not reached from the inputs are missing), with its time
t_centler_init. The clarity rule uses t_centler_best.

Each side has a budget of BUDGET_S seconds (Algorithm 1 through its
time_budget_s; Centler in a child process killed at BUDGET_S + GRACE_S).
A run shorter than 1 s is repeated up to REPEATS times and the minimum kept.

Clarity rule. A network is decided for the side that finishes faster; if only
one side finishes, for that side (Centler: the faster of its two procedures); if neither finishes, or both take less than
1 ms (times are floored at 1 ms), it is undecided. A stage is CLEAR when at
least MIN_DECIDED networks are decided, the two-sided sign test on them gives
p < ALPHA, and the median ratio (slower / faster, infinite when only one side
finished) is at least MIN_RATIO. The run stops after the first clear stage, or
when no stage is left.

Rows: benchmarks/compare_centler.csv (resumable: networks in it are skipped);
stage summaries: benchmarks/compare_centler_stages.csv.

Run:  python benchmarks/compare_centler.py
"""
import csv
import multiprocessing as mp
import os
import sys
import time
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
PROJ = os.path.dirname(PAPER)
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
sys.path[:0] = [HERE, PAPER, PROJ, os.path.join(REPO, "src")]

BUDGET_S = 300.0
GRACE_S = 60.0
REPEATS = 3
SAMPLE = 30
SEED = 1
MIN_DECIDED = 10
ALPHA = 0.01
MIN_RATIO = 2.0
MIN_RXN = 5          # networks with fewer reactions are discarded (2026-12-12)
OUT = os.path.join(HERE, "compare_centler.csv")
OUT_STAGES = os.path.join(HERE, "compare_centler_stages.csv")
FIELDS = ["stage", "network", "n_reactions", "n_species", "n_E0", "inflow", "n_ercs", "n_live",
          "ours_complete", "t_ercs", "t_search", "t_irr", "t_ours", "n_min_sos", "n_irr",
          "centler_complete", "t_centler", "n_centler_basis", "n_centler_basis_reactive", "irr_in_centler",
          "centler_init_complete", "t_centler_init", "n_centler_init", "n_centler_init_reactive",
          "direct_complete", "t_direct", "n_direct", "n_direct_reactive",
          "centler_best_complete", "t_centler_best", "centler_best_route"]


def load(path, name):
    from pyCOT.io.functions import read_txt
    from pyCOT.analysis.organizations.io_pyCOT import build_rndata
    return build_rndata(read_txt(path), network_id=name)


def _centler_child(path, name, budget, irr, q):
    from centler_constructive import centler_basis
    rn = load(path, name)
    best = best_init = None
    for _ in range(REPEATS):
        out = centler_basis(rn, time_budget_s=budget)
        best = out["seconds"] if best is None else min(best, out["seconds"])
        if out["t_init"] is not None:
            best_init = out["t_init"] if best_init is None else min(best_init, out["t_init"])
        if out["seconds"] >= 1.0:
            break
    out["t_init"] = best_init
    res = dict(complete=out["complete"], seconds=best, n=None, nJ=None, irr_in=None,
               init_complete=out["init_complete"], t_init=out["t_init"], n_init=None, nJ_init=None)
    E0 = rn.E0_mask
    if out["init_complete"]:
        Oi = out["O_init"]
        res["n_init"] = len(Oi)
        res["nJ_init"] = sum(1 for C, (Sup, Prod) in Oi.items() if Prod == C and C & ~E0)
    if out["complete"]:
        B = out["basis"]
        res["n"] = len(B)
        res["nJ"] = sum(1 for C, (Sup, Prod) in B.items() if Prod == C and C & ~E0)
        res["irr_in"] = sum(1 for X in irr if (X | E0) in B or X in B)
    q.put(res)


def run_centler(path, name, irr):
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    p = ctx.Process(target=_centler_child, args=(path, name, BUDGET_S, irr, q))
    t = time.perf_counter()
    p.start()
    try:
        res = q.get(timeout=BUDGET_S + GRACE_S + 600)       # + time to read the network
    except Exception:
        res = None
    p.join(5)
    if p.is_alive():
        p.kill()
        p.join()
    if res is None:
        res = dict(complete=False, seconds=time.perf_counter() - t, n=None, nJ=None, irr_in=None,
                   init_complete=False, t_init=None, n_init=None, nJ_init=None)
    return res


def _direct_child(path, name, budget, q):
    from centler_constructive import centler_sos
    rn = load(path, name)
    best = None
    for _ in range(REPEATS):
        out = centler_sos(rn, connected=False, time_budget_s=budget)
        best = out["seconds"] if best is None else min(best, out["seconds"])
        if out["seconds"] >= 1.0 or not out["complete"]:
            break
    E0 = rn.E0_mask
    res = dict(complete=out["complete"], seconds=best, n=None, nJ=None)
    if out["complete"]:
        res["n"] = len(out["sos"])
        res["nJ"] = sum(1 for C, (Sup, Prod) in out["sos"].items() if Prod == C and C & ~E0)
    q.put(res)


def run_direct(path, name):
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    p = ctx.Process(target=_direct_child, args=(path, name, BUDGET_S, q))
    t = time.perf_counter()
    p.start()
    try:
        res = q.get(timeout=BUDGET_S + GRACE_S + 600)
    except Exception:
        res = None
    p.join(5)
    if p.is_alive():
        p.kill()
        p.join()
    if res is None:
        res = dict(complete=False, seconds=time.perf_counter() - t, n=None, nJ=None)
    return res


def ours(path, name):
    best = None
    for _ in range(REPEATS):
        row, irr = _ours_once(path, name)
        if best is None:
            best = (row, irr)
        else:
            for k in ("t_ercs", "t_search", "t_irr", "t_ours"):
                best[0][k] = min(best[0][k], row[k])
        if row["t_ours"] >= 1.0:
            break
    return best


def _ours_once(path, name):
    from pyCOT.analysis.organizations.erc import compute_ercs
    from pyCOT.analysis.organizations.hierarchy import build_hierarchy
    from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                         max_semiorganization_species)
    from gen_v2.engine import minimal_sos_shared, irreducible_sos
    rn = load(path, name)
    row = dict(n_reactions=rn.n_reactions, n_species=rn.n_species, n_E0=bin(rn.E0_mask).count("1"),
               inflow=any(sp == 0 for sp in rn.supp_raw))
    t0 = time.perf_counter()
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    g = SimpleNamespace(n=len(ercs), species_mask=[e.species_mask for e in ercs],
                        req_mask=[e.req_mask for e in ercs], prod_mask=[e.prod_mask for e in ercs],
                        descendants=hier.descendants)
    act, _ = compute_max_semiorganization(ercs)
    am = max_semiorganization_species(ercs, act) | rn.E0_mask
    t1 = time.perf_counter()
    R = minimal_sos_shared(g, ercs, alive_mask=am, time_budget_s=BUDGET_S)
    t2 = time.perf_counter()
    row.update(n_ercs=len(ercs),                     # n_live counts E_empty when it is nonempty
               n_live=sum(1 for m in g.species_mask if m and not (m & ~am)),
               ours_complete=R["complete"], t_ercs=round(t1 - t0, 4), t_search=round(t2 - t1, 4))
    if not R["complete"]:
        row.update(t_irr=None, t_ours=round(t2 - t0, 4))
        return row, []
    I = irreducible_sos(R["sos"], R["close"], bottom=rn.E0_mask)
    t3 = time.perf_counter()
    irr = [x for x in I["irreducible"] if x & ~rn.E0_mask]
    row.update(t_irr=round(t3 - t2, 4), t_ours=round(t3 - t0, 4),
               n_min_sos=len(R["sos"]), n_irr=len(irr))
    return row, irr


def stages():
    """[(stage, lo, hi, [(name, path, n_reactions)])] in increasing size."""
    import glob
    from gen_v2.networks import discover_networks
    out = []
    corpus = []
    for r in csv.DictReader(open(os.path.join(PAPER, "bruteforce_results.csv"), encoding="utf-8")):
        if r["status"] != "ok" or r["source"] != "biomodels" or int(r["n_reactions"]) < MIN_RXN:
            continue
        hits = glob.glob(os.path.join(REPO, "data", "biochemical_databases", "BioMD_*",
                                      r["network"] + ".txt"))
        p = hits[0] if hits else None
        if p:
            corpus.append((r["network"], p, int(r["n_reactions"])))
    out.append((0, 0, 80, corpus))
    nets = discover_networks(81, 10**7)
    lo, hi, k = 81, 250, 1
    while any(n >= lo for _, _, n in nets):
        out.append((k, lo, hi, [t for t in nets if lo <= t[2] <= hi]))
        lo, hi, k = hi + 1, 2 * hi, k + 1
    return out


def decide(rows):
    """Clarity rule of the module docstring on the rows of one stage."""
    from math import comb
    wins_ours = wins_centler = 0
    ratios = []
    for r in rows:
        ours_ok = r["ours_complete"] in (True, "True")
        t_o = max(float(r["t_ours"]), 1e-3) if ours_ok else None
        t_c = (max(float(r["t_centler_best"]), 1e-3)
               if r["centler_best_complete"] in (True, "True") else None)
        if (t_o is None and t_c is None) or (t_o is not None and t_o == t_c):
            continue                                   # undecided (equal: both below 1 ms)
        if t_c is None or (t_o is not None and t_o < t_c):
            wins_ours += 1
            ratios.append(float("inf") if t_c is None else t_c / t_o)
        else:
            wins_centler += 1
            ratios.append(-(float("inf") if t_o is None else t_o / t_c))   # negative: Centler faster
    n = wins_ours + wins_centler
    k = min(wins_ours, wins_centler)
    p = min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n) if n else 1.0
    med = None
    if n:
        srt = sorted(ratios)
        med = srt[n // 2] if n % 2 else (srt[n // 2 - 1] + srt[n // 2]) / 2
    winner = "ours" if wins_ours > wins_centler else ("centler" if wins_centler > wins_ours else "tie")
    clear = (n >= MIN_DECIDED and p < ALPHA and med is not None
             and ((winner == "ours" and med >= MIN_RATIO) or (winner == "centler" and med <= -MIN_RATIO)))
    return dict(decided=n, wins_ours=wins_ours, wins_centler=wins_centler, p_sign=p,
                median_ratio=med, winner=winner, clear=clear)


def run_network(stage, name, path):
    row, irr = ours(path, name)
    row.update(stage=stage, network=name)
    c = run_centler(path, name, irr)
    row.update(centler_complete=c["complete"], t_centler=round(c["seconds"], 4),
               n_centler_basis=c["n"], n_centler_basis_reactive=c["nJ"], irr_in_centler=c["irr_in"],
               centler_init_complete=c["init_complete"],
               t_centler_init=None if c["t_init"] is None else round(c["t_init"], 4),
               n_centler_init=c["n_init"], n_centler_init_reactive=c["nJ_init"])
    d = run_direct(path, name)
    row.update(direct_complete=d["complete"], t_direct=round(d["seconds"], 4),
               n_direct=d["n"], n_direct_reactive=d["nJ"])
    routes = [(row["t_centler"], "basis")] if c["complete"] else []
    routes += [(row["t_direct"], "direct")] if d["complete"] else []
    if routes:
        t, how = min(routes)
        row.update(centler_best_complete=True, t_centler_best=t, centler_best_route=how)
    else:
        row.update(centler_best_complete=False, t_centler_best=max(row["t_centler"], row["t_direct"]),
                   centler_best_route=None)
    return row


def main():
    import random
    done = {}
    if os.path.exists(OUT):
        for r in csv.DictReader(open(OUT, encoding="utf-8")):
            done[r["network"]] = r
    else:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    summaries = []
    for stage, lo, hi, nets in stages():
        rng = random.Random(SEED + stage)
        sample = sorted(rng.sample(nets, min(SAMPLE, len(nets))), key=lambda t: t[2])
        print(f"stage {stage}: {lo}-{hi} reactions, {len(nets)} networks, sample {len(sample)}", flush=True)
        rows = []
        for name, path, nrx in sample:
            if name in done:
                rows.append(done[name])
                continue
            try:
                row = run_network(stage, name, path)
            except Exception as exc:
                print(name, "error", repr(exc)[:200], flush=True)
                continue
            with open(OUT, "a", newline="", encoding="utf-8") as f:
                csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
            rows.append(row)
            print(f"  {name:28s} rx={nrx:6d} ours={row['t_ours']}s{'' if row['ours_complete'] else '(cut)'}"
                  f" |Irr|={row.get('n_irr')} centler={row['t_centler']}s"
                  f"{'' if row['centler_complete'] else '(cut)'} |basis|={row['n_centler_basis']}"
                  f" (reactive {row['n_centler_basis_reactive']}) O_init={row['t_centler_init']}s"
                  f" |O_init|={row['n_centler_init']}"
                  f" irr_in={row['irr_in_centler']} direct={row['t_direct']}s"
                  f"{'' if row['direct_complete'] else '(cut)'} best={row['centler_best_route']}", flush=True)
        d = decide(rows)
        d.update(stage=stage, lo=lo, hi=hi, n_networks=len(nets), n_sample=len(sample))
        summaries.append(d)
        with open(OUT_STAGES, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["stage", "lo", "hi", "n_networks", "n_sample", "decided",
                                              "wins_ours", "wins_centler", "p_sign", "median_ratio",
                                              "winner", "clear"])
            w.writeheader()
            w.writerows(summaries)
        print(f"stage {stage} summary: {d}", flush=True)
        if d["clear"]:
            print("clear: stop", flush=True)
            break
    else:
        print("no stage left", flush=True)


if __name__ == "__main__":
    main()
