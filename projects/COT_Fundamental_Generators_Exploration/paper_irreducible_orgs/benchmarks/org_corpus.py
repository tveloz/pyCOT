"""
org_corpus.py -- organizations in the correctness corpus (BioModels networks
with at most 80 reactions on which the brute force finishes): irreducibles
and their organization status; all semi-organizations, generated from F by
joining overlapping members, and their organization status (when there are
at most SO_CAP of them); times of the pipeline and of the linear programs.
Checks |SO| against the brute force (bruteforce_results.csv, n_conn).
Writes benchmarks/org_corpus.csv (resumable).
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import org_lp                                                                    # noqa: E402
from centler_validate import path_of                                             # noqa: E402

SO_CAP = 5000
OUT = os.path.join(HERE, "org_corpus.csv")
FIELDS = ["network", "n_reactions", "n_J_bf", "n_conn_bf", "n_irr", "n_elem", "n_irr_org", "n_elem_org",
          "sos_complete", "n_sos", "sos_ok", "n_sos_org", "n_red", "n_red_org",
          "t_pipeline", "t_lp_irr", "t_lp_sos"]


def main():
    rows = [r for r in csv.DictReader(open(os.path.join(org_lp.PAPER, "bruteforce_results.csv"), encoding="utf-8"))
            if r["status"] == "ok" and r["source"] == "biomodels"]
    rows.sort(key=lambda r: int(r["n_reactions"]))
    done = set()
    if os.path.exists(OUT):
        done = {r["network"] for r in csv.DictReader(open(OUT, encoding="utf-8"))}
    else:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writeheader()
    I = lambda x: int(float(x)) if x not in ("", None) else None
    for r in rows:
        if r["network"] in done:
            continue
        rn_obj, rn = org_lp.load(path_of(r["network"], "biomodels"), r["network"])
        E0 = rn.E0_mask
        P = org_lp.pipeline(rn)
        lp = org_lp.LP(rn_obj, rn)
        st, _ = lp.many(P.irr)
        t_lp_irr = lp.seconds
        row = dict(network=r["network"], n_reactions=rn.n_reactions, n_J_bf=I(r["n_sos"]),
                   n_conn_bf=I(r["n_conn"]), n_irr=len(P.irr), n_elem=len(P.elem),
                   n_irr_org=sum(st.values()), n_elem_org=sum(st[X] for X in P.elem),
                   t_pipeline=round(P.t_ercs + P.t_search + P.t_irr, 5), t_lp_irr=round(t_lp_irr, 5))
        if (row["n_conn_bf"] or 0) <= SO_CAP:
            S, ok = org_lp.sos_from_F(P.F, P.close, E0, cap=SO_CAP)
            irr = set(P.irr)
            lp.seconds = 0.0
            st2, _ = lp.many(sorted(S))
            red = [X for X in S if X not in irr]
            row.update(sos_complete=ok, n_sos=len(S), sos_ok=len(S) == row["n_conn_bf"],
                       n_sos_org=sum(st2.values()), n_red=len(red), n_red_org=sum(st2[X] for X in red),
                       t_lp_sos=round(lp.seconds + t_lp_irr, 5))
        else:
            row.update(sos_complete=False)
        with open(OUT, "a", newline="", encoding="utf-8") as f:
            csv.DictWriter(f, fieldnames=FIELDS).writerow(row)
    print("done")


if __name__ == "__main__":
    main()
