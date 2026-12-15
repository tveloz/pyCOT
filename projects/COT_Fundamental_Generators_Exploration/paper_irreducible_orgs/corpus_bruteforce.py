"""
corpus_bruteforce.py -- correctness of Algorithm 1 and of the two
explorations of Algorithm 2 against the brute-force enumeration of
bruteforce.py (main.tex, Section "Correctness").

Corpus: every network with at most MAX_REACTIONS reactions among the
BioModels networks of data/biochemical_databases/BioMD_* and the binary
polymer networks of data/synthetic/binary_polymer (bpm_generate.py). No
hand-built example is included. The brute force enumerates all joins of
ERCs, whose number grows exponentially with the network; MAX_REACTIONS
keeps the corpus to networks on which it can finish within BF_BUDGET_S.

Per network, in this order:
  1. brute force (bruteforce.brute_force_sos) with a budget of BF_BUDGET_S;
     if it does not finish, the network is recorded as "bf_timeout" and
     nothing else is run;
  2. the ERCs, fundamental synergies and complementarities, X^max;
  3. Algorithm 1 (minimal_sos_per_erc_reference), the ERC-wise exploration
     (minimal_sos_shared) and the hierarchical exploration
     (minimal_sos_lifted), each with a budget of ALG_BUDGET_S;
  4. checks against the brute-force set F of semi-organizations:
       min_*   for every ERC E != E_empty, Min(E) equals the subset-minimal
               members of F containing E (one flag per algorithm);
       irr     the irreducibles computed from Min equal the join-irreducible
               members of F (when |F| <= IRR_MAX);
       enum    NextClosure over the irreducibles (Corollary "nextclosure")
               lists exactly F;
       conn    joining pairs of members of the family Fam (the union of
               the Min(E)) that share a species outside E_empty, starting
               from Fam, gives exactly the connected members of F;
       lp      organization status from Proposition "org" (with a linear
               program only where it does not decide) equals a linear
               program on every connected member of F (when there are at
               most LP_MAX of them).

Each network runs in a worker of a process pool; results are appended to
OUT_CSV and networks already in it are skipped, so a run can be resumed.

Run:  python corpus_bruteforce.py
      python corpus_bruteforce.py retry <budget_s> <source> [workers]
        reruns the networks of <source> (biomodels or bpm) recorded as
        bf_timeout with a brute-force budget of <budget_s> and replaces
        their rows.
"""
from __future__ import annotations

import csv
import glob
import multiprocessing as mp
import os
import sys
import time

_here = os.path.dirname(os.path.abspath(__file__))
_proj = os.path.normpath(os.path.join(_here, ".."))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))
for _p in (_here, _proj, os.path.join(_repo, "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# -- CONFIG -----------------------------------------------------------------
MAX_REACTIONS = 80
BF_BUDGET_S = 60.0
ALG_BUDGET_S = 120.0
IRR_MAX = 5000
LP_MAX = 2000
WORKERS = 6
OUT_CSV = os.path.join(_here, "bruteforce_results.csv")
# ---------------------------------------------------------------------------

FIELDS = ["network", "source", "status", "n_reactions", "n_species", "n_ercs", "n_live",
          "bf_closed", "bf_seconds", "n_sos", "n_conn", "n_min_sos", "n_irr", "n_elem",
          "min_alg1", "min_ercwise", "min_hier", "irr", "enum", "conn", "lp", "n_lp_sos",
          "states_alg1", "states_ercwise", "states_hier",
          "t_alg1", "t_ercwise", "t_hier",
          "j_synergetic", "j_coupled", "j_decoupled", "decoupled_both_org", "coop"]


def n_reactions_txt(path: str) -> int:
    with open(path, encoding="utf-8", errors="replace") as fh:
        return sum(1 for line in fh if ";" in line and not line.lstrip().startswith("#"))


def corpus(max_reactions: int = MAX_REACTIONS) -> list[tuple[str, str, str]]:
    nets = []
    for p in sorted(glob.glob(os.path.join(_repo, "data", "biochemical_databases", "BioMD_*", "*.txt"))):
        nets.append((os.path.splitext(os.path.basename(p))[0], "biomodels", p))
    for p in sorted(glob.glob(os.path.join(_repo, "data", "synthetic", "binary_polymer", "bpm_*.txt"))):
        nets.append((os.path.splitext(os.path.basename(p))[0], "bpm", p))
    return [t for t in nets if n_reactions_txt(t[2]) <= max_reactions]


def run_one(task):
    name, source, path = task[:3]
    global BF_BUDGET_S
    if len(task) > 3:
        BF_BUDGET_S = task[3]
    row = {"network": name, "source": source}
    try:
        from pyCOT.io.functions import read_txt
        from pyCOT.analysis.organizations.io_pyCOT import build_rndata
        from pyCOT.analysis.organizations.erc import compute_ercs
        from pyCOT.analysis.organizations.hierarchy import build_hierarchy
        from pyCOT.analysis.organizations.synergy import compute_synergies_basis_first
        from pyCOT.analysis.organizations.complementarity import compute_complementarities
        from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph
        from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,
                                                             max_semiorganization_species)
        from pyCOT.analysis.organizations.self_maintenance import check_self_maintenance
        from gen_v2.engine import (minimal_sos_per_erc_reference, minimal_sos_shared,
                                   minimal_sos_lifted, irreducible_sos, JoinTyper, join_lattice)
        from bruteforce import (brute_force_sos, minimal_containing, irreducibles, _closure_fn,
                                connected_fn, nextclosure_list)

        rn_obj = read_txt(path)
        rn = build_rndata(rn_obj, network_id=name)
        row.update(n_reactions=rn.n_reactions, n_species=rn.n_species)
        bf = brute_force_sos(rn, time_budget_s=BF_BUDGET_S)
        row.update(bf_closed=bf["n_closed"], bf_seconds=round(bf["seconds"], 3))
        if not bf["complete"]:
            row["status"] = "bf_timeout"
            return row
        F = bf["sos"]
        row["n_sos"] = len(F)

        ercs = compute_ercs(rn, verify=False)
        row["n_ercs"] = len(ercs)
        if not ercs:
            row["status"] = "no_ercs" if not F else "FAIL: no ERCs but SOs"
            return row
        hier = build_hierarchy(ercs)
        syn = compute_synergies_basis_first(ercs, hier)
        comp = compute_complementarities(ercs, hier, syn)
        g = FundamentalGraph(ercs, hier, syn, comp)
        act, _ = compute_max_semiorganization(ercs)
        am = max_semiorganization_species(ercs, act) | rn.E0_mask
        row["n_live"] = sum(1 for i in range(g.n) if g.species_mask[i] and not (g.species_mask[i] & ~am))

        is_conn = connected_fn(rn)
        Fc = {X for X in F if is_conn(X)}
        row["n_conn"] = len(Fc)
        ercm = [g.species_mask[i] for i in range(g.n)]
        ref_min = {i: minimal_containing(F, ercm[i]) for i in range(g.n)
                   if ercm[i] and ercm[i] != rn.E0_mask}
        res = {}
        for key, fn in (("alg1", minimal_sos_per_erc_reference), ("ercwise", minimal_sos_shared),
                        ("hier", minimal_sos_lifted)):
            t = time.perf_counter()
            R = fn(g, ercs, alive_mask=am, time_budget_s=ALG_BUDGET_S)
            row[f"t_{key}"] = round(time.perf_counter() - t, 4)
            row[f"states_{key}"] = R["stats"].get("states", R["stats"].get("states_resolved"))
            if not R["complete"]:
                row["status"] = f"{key}_timeout"
                return row
            row[f"min_{key}"] = all(R["minimal"].get(i, set()) == ref_min[i] for i in ref_min)
            res[key] = R
        A = res["ercwise"]
        gens = A["sos"]; close = A["close"]
        row["n_min_sos"] = len(gens)
        I = irreducible_sos(gens, close, bottom=rn.E0_mask)
        row.update(n_irr=len(I["irreducible"]), n_elem=len(I["elementary"]))
        close_raw, _ = _closure_fn(rn.supp_raw, rn.prod_raw)
        cq = lambda U: close_raw(U | rn.E0_mask) & ~rn.E0_mask
        if len(F) <= IRR_MAX:
            row["irr"] = irreducibles(F, cq) == set(I["irreducible"])
        L, done = nextclosure_list(I["irreducible"], cq, cap=len(F), time_budget_s=ALG_BUDGET_S)
        row["enum"] = (L == F) if done else (False if not L <= F else None)   # None: budget hit
        typer = JoinTyper(rn, close)
        direct = {}

        def SM(X):
            if X not in direct:
                names = set(rn.bitset_to_names(X | rn.E0_mask))
                direct[X] = bool(check_self_maintenance([s for s in rn_obj.species() if s.name in names],
                                                        rn_obj)[0])
            return direct[X]

        org_of = SM if len(Fc) <= LP_MAX else None
        gq = [x for x in gens if x & ~rn.E0_mask]
        JL = join_lattice(gq, typer, cap=max(10 * len(Fc), 1000), org_of=org_of)
        row["conn"] = (not JL["capped"]) and JL["sos"] == Fc
        for k in ("synergetic", "coupled", "decoupled"):
            row[f"j_{k}"] = JL["kinds"].get(k, 0)
        if org_of is not None:
            row["lp"] = all(JL["org"].get(X) == SM(X) for X in Fc)
            row["n_lp_sos"] = len(Fc)
            dec = coop = 0
            for a in gq:
                for b in gq:
                    if a < b:
                        kind, J, _ = typer.classify(a, b)
                        if kind == "decoupled" and SM(a) and SM(b):
                            dec += 1
                        if kind == "coupled" and SM(J) and not (SM(a) and SM(b)):
                            coop += 1
            row.update(decoupled_both_org=dec, coop=coop)
        flags = [row.get(k) for k in ("min_alg1", "min_ercwise", "min_hier", "irr", "enum", "conn", "lp")]
        row["status"] = "ok" if all(f is not False for f in flags) else "FAIL"
        return row
    except Exception as exc:
        row["status"] = f"error: {exc!r}"[:200]
        return row


def main():
    nets = corpus()
    done = set()
    if os.path.exists(OUT_CSV):
        with open(OUT_CSV, newline="", encoding="utf-8") as fh:
            done = {r["network"] for r in csv.DictReader(fh)}
    else:
        with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS).writeheader()
    todo = [t for t in nets if t[0] not in done]
    print(f"[bruteforce] {len(nets)} networks, {len(todo)} to do", flush=True)
    ctx = mp.get_context("spawn")
    t0 = time.perf_counter()
    with ctx.Pool(WORKERS, maxtasksperchild=20) as pool:
        for i, row in enumerate(pool.imap_unordered(run_one, todo), 1):
            with open(OUT_CSV, "a", newline="", encoding="utf-8") as fh:
                csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore").writerow(row)
            print(f"[{i}/{len(todo)}] {row['network']} {row.get('n_reactions')} rxn: {row['status']} "
                  f"SOs={row.get('n_sos')} closed={row.get('bf_closed')} "
                  f"({time.perf_counter() - t0:.0f}s)", flush=True)


def retry(budget: float, source: str, workers: int):
    with open(OUT_CSV, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    paths = {n: p for n, s, p in corpus(10**9)}
    todo = [(r["network"], source, paths[r["network"]], budget) for r in rows
            if r["source"] == source and r["status"] == "bf_timeout"]
    print(f"[retry] {len(todo)} networks of {source}, budget {budget}s, {workers} workers", flush=True)
    new = {}
    ctx = mp.get_context("spawn")
    t0 = time.perf_counter()
    with ctx.Pool(workers, maxtasksperchild=1) as pool:
        for i, row in enumerate(pool.imap_unordered(run_one, todo), 1):
            new[row["network"]] = row
            print(f"[{i}/{len(todo)}] {row['network']} {row.get('n_reactions')} rxn: {row['status']} "
                  f"SOs={row.get('n_sos')} closed={row.get('bf_closed')} "
                  f"({time.perf_counter() - t0:.0f}s)", flush=True)
    rows = [new.get(r["network"], r) for r in rows]
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "retry":
        retry(float(sys.argv[2]), sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else WORKERS)
    else:
        main()
