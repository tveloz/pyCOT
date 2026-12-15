"""
org_scaling.py -- organization status of the irreducible semi-organizations
of the genome-scale networks (corpus (ii)): the pipeline of main.tex plus one
linear program per irreducible, timed. One process per network, wall limit
WALL_S; resumable. Writes benchmarks/org_scaling.csv.
"""
import csv
import multiprocessing as mp
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402

WALL_S = 1800
OUT = os.path.join(HERE, "org_scaling.csv")
FIELDS = ["network", "status", "n_reactions", "n_live", "t_ercs", "t_search", "t_irr", "n_irr", "n_elem",
          "n_irr_org", "n_elem_org", "t_lp_irr", "lp_calls"]


def child(name, path, q):
    try:
        rn_obj, rn = org_lp.load(path, name)
        P = org_lp.pipeline(rn)
        row = dict(network=name, status="ok", n_reactions=rn.n_reactions, n_live=P.n_live,
                   t_ercs=round(P.t_ercs, 4), t_search=round(P.t_search, 4), t_irr=round(P.t_irr, 4),
                   n_irr=len(P.irr), n_elem=len(P.elem))
        lp = org_lp.LP(rn_obj, rn)
        st, _ = lp.many(P.irr)
        row.update(n_irr_org=sum(st.values()), n_elem_org=sum(st[X] for X in P.elem),
                   t_lp_irr=round(lp.seconds, 4), lp_calls=lp.calls)
        q.put(row)
    except Exception as exc:                                                     # noqa: BLE001
        q.put(dict(network=name, status=f"error: {exc!r}"[:200]))


def main():
    from gen_v2.networks import discover_networks
    G = {n: (p, r) for n, p, r in discover_networks(1, 10**7)}
    names = [r["network"] for r in csv.DictReader(open(os.path.join(org_lp.PAPER, "scaling_results.csv"),
                                                       encoding="utf-8")) if r["status"] == "ok"]
    names.sort(key=lambda n: G[n][1])
    done = set()
    if os.path.exists(OUT):
        done = {r["network"] for r in csv.DictReader(open(OUT, encoding="utf-8"))}
    else:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    ctx = mp.get_context("spawn")
    for i, name in enumerate(names):
        if name in done:
            continue
        q = ctx.Queue()
        p = ctx.Process(target=child, args=(name, G[name][0], q))
        p.start()
        try:
            row = q.get(timeout=WALL_S)
        except Exception:                                                        # noqa: BLE001
            row = dict(network=name, status=f"timeout {WALL_S}s", n_reactions=G[name][1])
        p.join(5)
        if p.is_alive():
            p.kill()
        with open(OUT, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
        print(f"[{i + 1}/{len(names)}] {name}: {row.get('status')} irr={row.get('n_irr')} "
              f"org={row.get('n_irr_org')} t_ercs={row.get('t_ercs')} t_lp={row.get('t_lp_irr')}", flush=True)


if __name__ == "__main__":
    main()
