"""
correct_unbounded.py -- completes the correctness corpus (main.tex, Section
"Correctness check") without any time budget or size cap.

corpus_bruteforce.py ran the brute force with a budget of 60 s, and the
checks with caps (irreducibles only when |J| <= 5,000). This script reruns,
without budget or cap,
  * the networks of corpus (i) on which the brute force did not finish
    (status bf_timeout in bruteforce_results.csv), and
  * the networks on which a check was skipped by a cap (BIOMD0000000725),
and, for each of them,
  1. the brute force (bruteforce.brute_force_sos, no budget); the members of
     J are cached in benchmarks/unbounded/<net>_bf.pkl;
  2. the checks of corpus_bruteforce.run_one with every budget and cap
     removed; the irreducibles check uses fast_irreducibles below, which is
     exactly bruteforce.irreducibles vectorised over 64-bit words (checked
     against it by `python correct_unbounded.py selftest`);
  3. the organization counts of org_corpus.py / org_725.py: Algorithm 1
     (org_lp.pipeline), the linear program on every irreducible and on every
     semi-organization of the brute force, with their times.
Each stage writes benchmarks/unbounded/<net>.json, so a run can be resumed.

Run:  python correct_unbounded.py <network>      one network (all stages)
      python correct_unbounded.py selftest       fast vs reference irreducibles
      python correct_unbounded.py merge          write the results into
                                                 bruteforce_results.csv and
                                                 org_corpus.csv
"""
import csv
import json
import os
import pickle
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402
sys.path.insert(0, org_lp.PAPER)
import bruteforce                                                                # noqa: E402
import corpus_bruteforce as cb                                                   # noqa: E402

OUT = os.path.join(HERE, "unbounded")
os.makedirs(OUT, exist_ok=True)
EXTRA = ["BIOMD0000000725"]          # finished, but the irreducibles check was capped


def log(name, msg):
    line = f"[{time.strftime('%H:%M:%S')}] {name}: {msg}"
    print(line, flush=True)
    with open(os.path.join(OUT, f"{name}.log"), "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def fast_irreducibles(F, close_q):
    """Same output as bruteforce.irreducibles: X in F is irreducible iff no
    member of F lies strictly below X, or the closure of the union of those
    members is not X. Members strictly below X have fewer species, so only
    the members preceding X in size order are scanned."""
    Fl = sorted(F, key=lambda x: (bin(x).count("1"), x))
    if not Fl:
        return set()
    nb = max(x.bit_length() for x in Fl)
    K = max(1, (nb + 63) // 64)
    M64 = (1 << 64) - 1
    A = np.array([[(x >> (64 * k)) & M64 for k in range(K)] for x in Fl], dtype=np.uint64)
    size = np.array([bin(x).count("1") for x in Fl])
    first = {}
    for i, s in enumerate(size):
        first.setdefault(int(s), i)
    out = set()
    for i, X in enumerate(Fl):
        j = first[int(size[i])]               # members 0..j-1 have fewer species
        if j == 0:
            out.add(X)
            continue
        Xw = np.array([(X >> (64 * k)) & M64 for k in range(K)], dtype=np.uint64)
        sub = np.all((A[:j] & ~Xw) == 0, axis=1)
        if not sub.any():
            out.add(X)
            continue
        Uw = np.bitwise_or.reduce(A[:j][sub], axis=0)
        U = 0
        for k in range(K):
            U |= int(Uw[k]) << (64 * k)
        if close_q(U) != X:
            out.add(X)
    return out


def paths():
    return {n: p for n, s, p in cb.corpus(10 ** 9) if s == "biomodels"}


def todo_networks():
    with open(cb.OUT_CSV, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    nets = [r["network"] for r in rows if r["source"] == "biomodels" and r["status"] == "bf_timeout"
            and int(r["n_reactions"]) >= 5]
    return nets + EXTRA


def run(name):
    jpath = os.path.join(OUT, f"{name}.json")
    res = json.load(open(jpath)) if os.path.exists(jpath) else {"network": name}
    path = paths()[name]
    rn_obj, rn = org_lp.load(path, name)
    E0 = rn.E0_mask

    # 1. brute force, no budget
    pk = os.path.join(OUT, f"{name}_bf.pkl")
    if os.path.exists(pk):
        bf = pickle.load(open(pk, "rb"))
        log(name, f"brute force cached: |J|={len(bf['sos'])}")
    else:
        log(name, f"brute force start ({rn.n_reactions} reactions, {rn.n_species} species)")
        bf = bruteforce.brute_force_sos(rn, time_budget_s=None)
        assert bf["complete"]
        pickle.dump(bf, open(pk, "wb"))
        log(name, f"brute force done: {bf['n_closed']} joins of ERCs, |J|={len(bf['sos'])}, "
                  f"{bf['seconds']:.0f}s")
    res.update(bf_closed=bf["n_closed"], bf_seconds=round(bf["seconds"], 3), n_J=len(bf["sos"]))
    json.dump(res, open(jpath, "w"))

    # 2. checks of corpus_bruteforce.run_one, no budget and no cap
    if "check_row" not in res:
        bruteforce.brute_force_sos = lambda rn_, time_budget_s=None: bf
        bruteforce.irreducibles = fast_irreducibles
        cb.ALG_BUDGET_S = None
        cb.IRR_MAX = float("inf")
        cb.LP_MAX = -1                     # the "lp" flag concerns a proposition no longer in the paper
        t = time.perf_counter()
        log(name, "checks start")
        row = cb.run_one((name, "biomodels", path))
        row["bf_seconds"] = round(bf["seconds"], 3)
        res["check_row"] = row
        log(name, f"checks done in {time.perf_counter() - t:.0f}s: status={row['status']} "
                  + " ".join(f"{k}={row.get(k)}" for k in ("min_alg1", "min_ercwise", "min_hier",
                                                            "irr", "enum", "conn")))
        json.dump(res, open(jpath, "w"))

    # 3. organizations: Algorithm 1, LP on the irreducibles and on every semi-organization
    if "org_row" not in res:
        conn = bruteforce.connected_fn(rn)
        sos = [X for X in bf["sos"] if conn(X)]
        P = org_lp.pipeline(rn)
        assert P.complete
        irr = set(P.irr)
        assert irr <= set(sos)
        lp = org_lp.LP(rn_obj, rn)
        st_irr, _ = lp.many(P.irr)
        t_lp_irr = lp.seconds
        lp.seconds = 0.0
        log(name, f"LP on {len(sos)} semi-organizations start")
        n_org = 0
        t0 = time.perf_counter()
        for i, X in enumerate(sos):
            n_org += lp(X)
            if i % 20000 == 0:
                log(name, f"  LP {i}/{len(sos)} organizations={n_org} {time.perf_counter() - t0:.0f}s")
        n_irr_org = sum(st_irr.values())
        res["org_row"] = dict(network=name, n_reactions=rn.n_reactions, n_J_bf=len(bf["sos"]),
                              n_conn_bf=len(sos), n_irr=len(P.irr), n_elem=len(P.elem),
                              n_irr_org=n_irr_org, n_elem_org=sum(st_irr[X] for X in P.elem),
                              sos_complete=True, n_sos=len(sos), sos_ok=True, n_sos_org=n_org,
                              n_red=len(sos) - len(P.irr), n_red_org=n_org - n_irr_org,
                              t_pipeline=round(P.t_ercs + P.t_search + P.t_irr, 5),
                              t_lp_irr=round(t_lp_irr, 5), t_lp_sos=round(lp.seconds + t_lp_irr, 5))
        log(name, f"organizations done: {res['org_row']}")
        json.dump(res, open(jpath, "w"))
    log(name, "all stages done")


def selftest(n=40):
    """fast_irreducibles == bruteforce.irreducibles on the n networks of the
    corpus with the largest |J| <= 5,000."""
    import pandas as pd
    d = pd.read_csv(cb.OUT_CSV)
    d = d[(d.status == "ok") & (d.n_sos <= 5000)].sort_values("n_sos", ascending=False).head(n)
    P = {**paths(), **{nm: p for nm, s, p in cb.corpus(10 ** 9)}}
    ok = True
    for name in d.network:
        _, rn = org_lp.load(P[name], name)
        bf = bruteforce.brute_force_sos(rn)
        close_raw, _ = bruteforce._closure_fn(rn.supp_raw, rn.prod_raw)
        cq = lambda U: close_raw(U | rn.E0_mask) & ~rn.E0_mask
        a, b = bruteforce.irreducibles(bf["sos"], cq), fast_irreducibles(bf["sos"], cq)
        ok &= a == b
        print(f"{name}: |J|={len(bf['sos'])} irreducible={len(a)} same={a == b}", flush=True)
    print("SELFTEST", "PASSED" if ok else "FAILED")


def merge():
    """Replace the rows of the networks run here in bruteforce_results.csv
    and org_corpus.csv (only networks whose stages are all done)."""
    done = {}
    for fn in os.listdir(OUT):
        if fn.endswith(".json"):
            r = json.load(open(os.path.join(OUT, fn)))
            if "check_row" in r and "org_row" in r:
                done[r["network"]] = r
    with open(cb.OUT_CSV, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    rows = [{**r, **{k: v for k, v in done[r["network"]]["check_row"].items() if k in cb.FIELDS}}
            if r["network"] in done and r["source"] == "biomodels" else r for r in rows]
    with open(cb.OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cb.FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    oc = os.path.join(HERE, "org_corpus.csv")
    with open(oc, newline="", encoding="utf-8") as fh:
        rdr = csv.DictReader(fh)
        fields = rdr.fieldnames
        orows = [r for r in rdr if r["network"] not in done]
    orows += [{k: done[n]["org_row"].get(k) for k in fields} for n in sorted(done)]
    with open(oc, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(orows)
    print(f"merged {len(done)} networks: {sorted(done)}")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    if arg == "selftest":
        selftest()
    elif arg == "merge":
        merge()
    elif arg == "list":
        print(todo_networks())
    else:
        run(arg)
