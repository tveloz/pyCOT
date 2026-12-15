"""Audit: direct Algorithm I of Centler et al. (all semi-organizations, no
connected basis) on the stage-1 networks of compare_centler.py, with the same
optimized code (centler_constructive.centler_sos, connected=False) and the
same 300 s budget. One network per process, 4 in parallel."""
import csv, os, sys, time
import multiprocessing as mp

BENCH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BENCH)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "direct_stage1.csv")
BUDGET = 300.0


def one(args):
    name, path, nrx = args
    sys.path.insert(0, BENCH)
    import org_lp  # noqa: F401
    from compare_centler import load
    from centler_constructive import centler_sos
    rn = load(path, name)
    t = time.perf_counter()
    r = centler_sos(rn, connected=False, time_budget_s=BUDGET)
    sec = time.perf_counter() - t
    E0 = rn.E0_mask
    nJ = sum(1 for C, (Sup, Prod) in r["sos"].items() if Prod == C and C & ~E0)
    return dict(network=name, n_reactions=nrx, direct_complete=r["complete"], direct_seconds=round(sec, 4),
                n_closed_ssm=len(r["sos"]), n_reactive=nJ, closures=r["closures"])


if __name__ == "__main__":
    import org_lp  # noqa: F401
    from compare_centler import stages
    st = [s for s in stages() if s[0] == 1][0]
    nets = st[3]
    print(len(nets), "networks", flush=True)
    with mp.get_context("spawn").Pool(4) as pool, open(OUT, "w", newline="") as f:
        w = None
        for res in pool.imap_unordered(one, nets):
            if w is None:
                w = csv.DictWriter(f, fieldnames=list(res))
                w.writeheader()
            w.writerow(res)
            f.flush()
            print(res, flush=True)
