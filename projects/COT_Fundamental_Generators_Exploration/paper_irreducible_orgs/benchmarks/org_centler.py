"""
org_centler.py -- organizations on both sides of the comparison with the
constructive algorithm (networks of compare_centler.csv and
ecoli_genome_check.csv):
  ours    pipeline time (minimum of REPEATS runs when below 1 s), |Irr|,
          organizations among the irreducibles and the time of their linear
          programs;
  theirs  the connected semi-organizations of the network (O_init, budget
          BUDGET_S), how many of the reactive ones are organizations, and the
          time of those linear programs (budget BUDGET_S; a lower bound when
          not completed). The sets of the network without inflow (O_wo) are
          not closed in the network and are not tested.
Times of the basis of Centler et al. are taken from the two CSV files.
Writes benchmarks/org_centler.csv (resumable).
"""
import csv
import multiprocessing as mp
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402

BUDGET_S = 300
REPEATS = 3
OUT = os.path.join(HERE, "org_centler.csv")
FIELDS = ["network", "stage", "n_reactions", "t_ours", "t_lp_irr", "n_irr", "n_irr_org",
          "init_complete", "t_init", "n_init_reactive", "lp_init_complete", "n_init_tested", "n_init_org",
          "t_lp_init", "t_centler_basis", "centler_complete", "n_centler_basis"]


def child(name, path, q):
    from centler_constructive import centler_sos
    rn_obj, rn = org_lp.load(path, name)
    E0 = rn.E0_mask
    best = None
    for _ in range(REPEATS):
        P = org_lp.pipeline(rn)
        t = P.t_ercs + P.t_search + P.t_irr
        best = t if best is None else min(best, t)
        if t >= 1.0:
            break
    lp = org_lp.LP(rn_obj, rn)
    st, _ = lp.many(P.irr)
    row = dict(network=name, n_reactions=rn.n_reactions, t_ours=round(best, 5), t_lp_irr=round(lp.seconds, 5),
               n_irr=len(P.irr), n_irr_org=sum(st.values()))
    t0 = time.perf_counter()
    a = centler_sos(rn, connected=True, time_budget_s=BUDGET_S)
    row.update(init_complete=a["complete"], t_init=round(time.perf_counter() - t0, 4))
    if a["complete"]:
        init = [C | E0 for C, (S, Pp) in a["sos"].items() if Pp == C and C & ~E0]
        lp2 = org_lp.LP(rn_obj, rn)
        st2, ok = lp2.many(init, budget_s=BUDGET_S)
        row.update(n_init_reactive=len(init), lp_init_complete=ok, n_init_tested=len(st2),
                   n_init_org=sum(st2.values()), t_lp_init=round(lp2.seconds, 4))
    q.put(row)


def main():
    from gen_v2.networks import discover_networks
    G = {n: p for n, p, _ in discover_networks(1, 10**7)}
    todo = []
    for r in csv.DictReader(open(os.path.join(HERE, "compare_centler.csv"), encoding="utf-8")):
        todo.append((r["network"], r["stage"], r["t_centler"], r["centler_complete"], r["n_centler_basis"]))
    for r in csv.DictReader(open(os.path.join(HERE, "ecoli_genome_check.csv"), encoding="utf-8")):
        if r["network"] not in {t[0] for t in todo}:
            todo.append((r["network"], "ecoli", r["t_centler"], r["centler_complete"], r["n_centler_basis"]))
    done = set()
    if os.path.exists(OUT):
        done = {r["network"] for r in csv.DictReader(open(OUT, encoding="utf-8"))}
    else:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    ctx = mp.get_context("spawn")
    for name, stage, tc, cc_, nb in todo:
        if name in done or name not in G:
            continue
        q = ctx.Queue()
        p = ctx.Process(target=child, args=(name, G[name], q))
        p.start()
        try:
            row = q.get(timeout=3 * BUDGET_S + 600)
        except Exception:                                                        # noqa: BLE001
            row = dict(network=name)
        p.join(5)
        if p.is_alive():
            p.kill()
        row.update(stage=stage, t_centler_basis=tc, centler_complete=cc_, n_centler_basis=nb)
        with open(OUT, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
        print(name, {k: row.get(k) for k in ("t_ours", "t_lp_irr", "n_irr", "n_irr_org", "t_init",
                                             "n_init_reactive", "n_init_org", "t_lp_init")}, flush=True)


if __name__ == "__main__":
    main()
