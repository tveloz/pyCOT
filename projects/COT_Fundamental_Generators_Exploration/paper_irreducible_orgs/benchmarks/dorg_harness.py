"""
dorg_harness.py -- runs the organization enumerator of Peter, Woitke, Dittrich
and Ibrahim (Sci. Rep. 13:17169, 2023; https://github.com/WoitkeL/dorganalysis)
on our network files, exactly as their own database script does
(code/iterate_over_DB.py, calculate_RN) up to the computation of the sets of
organizational reactions (SORs):

    RN.replace_inflow_by_selfreplication()   # their preprocessing of inflows
    Analysis(RN).get_ERCs()                  # their ERCs, 180 s CPU limit
    Analysis(RN).all_SORs()                  # one MILP, Gurobi solution pool,
                                             # PoolSolutions = 50000, TimeLimit = 300 s

Their code is NOT modified. The only thing added is a reader for our .txt
format, which builds their Reaction / ReactionNetwork objects directly
(their SBML reader is not used, so libsbml is replaced by an empty stub).
The distributed organizations (all_DOs) and the compartment analysis of their
script are not run: SORs are the organizations, the object comparable to ours.

Requirements (run with a separate interpreter, e.g. a venv):
    pip install gurobipy regex graphviz
Gurobi's pip licence is size-limited (2000 variables / 2000 constraints);
larger models need a full (e.g. academic) licence. A model that exceeds the
licence is recorded as status 'gurobi_size_limit'.

Run:  <venv-python> benchmarks/dorg_harness.py --dorg <path to dorganalysis/code>
          --out benchmarks/dorg_results.csv  NETWORK_TXT [NETWORK_TXT ...]
Each network runs in its own process with a wall-clock limit (--wall, s).
"""
import argparse
import csv
import multiprocessing as mp
import os
import re
import sys
import time
import types

FIELDS = ["network", "n_reactions", "n_species", "n_inflow", "status", "n_SORs", "pool_cap_hit",
          "milp_time_limit_hit", "t_erc_cpu", "t_milp", "n_constr", "wall_s"]


def parse_txt(path):
    """Our format: 'name: 2 a + b => c; comment'. Returns [(name, {sp: st}, {sp: st})]."""
    out = []
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#") or ":" not in line or "=>" not in line:
            continue
        name, rest = line.split(":", 1)
        rest = re.sub(r"\([^)]*\)", " ", rest.split(";", 1)[0])   # drop '(name)' annotations of BioModels files
        lhs, rhs = rest.split("=>", 1)

        def side(s):
            d = {}
            for term in s.split("+"):
                t = term.split()
                if not t:
                    continue
                if len(t) == 1:
                    c, sp = 1, t[0]
                else:
                    c, sp = t[0], t[1]
                c = float(c)
                d[sp] = d.get(sp, 0) + (int(c) if c == int(c) else c)
            return d
        out.append((name.strip(), side(lhs), side(rhs)))
    return out


def worker(path, dorg, q):
    try:
        sys.modules.setdefault("libsbml", types.ModuleType("libsbml"))   # SBML reader not used
        sys.path.insert(0, dorg)
        from reactionnetwork import Reaction, ReactionNetwork
        from Analysis import Analysis
        import gurobipy as gp
        rx = parse_txt(path)
        reactions, species = [], set()
        for name, l, r in rx:
            reactions.append(Reaction(name, list(l), list(r), list(l.values()), list(r.values())))
            species |= set(l) | set(r)
        row = {"n_reactions": len(reactions), "n_species": len(species),
               "n_inflow": sum(1 for _, l, _ in rx if not l)}
        RN = ReactionNetwork(reactions, species, os.path.basename(path))
        RN.replace_inflow_by_selfreplication()
        A = Analysis(RN)
        A.get_ERCs()
        if A.metadata.get("abort_run"):
            row["status"] = "erc_timeout_180s_cpu"
            q.put(row)
            return
        row["t_erc_cpu"] = round(A.metadata["Time_ERC"], 2)
        try:
            sors = A.all_SORs()
        except gp.GurobiError as e:
            row["status"] = "gurobi_size_limit" if "size-limited" in str(e).lower() or e.errno == 10010 else f"gurobi_error {e.errno}"
            q.put(row)
            return
        row["t_milp"] = round(A.metadata.get("Timer_LP", float("nan")), 2)
        row["n_constr"] = A.metadata.get("number_constr")
        n = len(sors) if isinstance(sors, list) else 0
        row["n_SORs"] = n
        row["pool_cap_hit"] = n >= 50000
        row["milp_time_limit_hit"] = row["t_milp"] >= 299
        row["status"] = "ok" if (n and not row["pool_cap_hit"] and not row["milp_time_limit_hit"]) else \
            ("incomplete" if n else "no_solution")
        q.put(row)
    except Exception as exc:
        q.put({"status": f"error: {exc!r}"[:200]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dorg", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--wall", type=float, default=1800.0)
    ap.add_argument("networks", nargs="+")
    a = ap.parse_args()
    new = not os.path.exists(a.out)
    ctx = mp.get_context("spawn")
    for path in a.networks:
        name = os.path.splitext(os.path.basename(path))[0].replace("bigg_", "")
        q = ctx.Queue()
        p = ctx.Process(target=worker, args=(path, a.dorg, q))
        t0 = time.perf_counter()
        p.start()
        row = None
        while p.is_alive() and time.perf_counter() - t0 < a.wall:
            try:
                row = q.get(timeout=2)
                break
            except Exception:
                pass
        if row is None:
            try:
                row = q.get(timeout=1)
            except Exception:
                row = {"status": f"wall_timeout_{a.wall:.0f}s"}
        if p.is_alive():
            p.terminate()
        p.join()
        row["network"] = name
        row["wall_s"] = round(time.perf_counter() - t0, 1)
        with open(a.out, "a", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
            if new:
                w.writeheader()
                new = False
            w.writerow(row)
        print(f"{name}: {row.get('status')} SORs={row.get('n_SORs')} erc={row.get('t_erc_cpu')} "
              f"milp={row.get('t_milp')} wall={row['wall_s']}s", flush=True)


if __name__ == "__main__":
    main()
