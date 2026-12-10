"""
closure_refactor_check.py -- the engine before and after moving its closures
into the library (pyCOT.analysis.organizations.closure.ClosureSystem) must
return exactly the same results.

  before: projects/COT_Fundamental_Generators_Legacy/gen_v2/engine.py
          (make_exact_closure + IncrementalCloser; its functions are
          byte-identical to the paper's engine before the change)
  after:  gen_v2/engine.py (ClosureSystem.close / ClosureSystem.extend)

Per network, both engines run on the same ERCs and FundamentalGraph:
  minimal_sos_shared (Algorithm 1)           Min(E) for every live ERC, states
  irreducible_sos                            Irr, elementary, lower joins
  small networks also: minimal_sos_lifted, minimal_sos_per_erc_reference,
                       explore_requirement_directed
and times (minimum over REPEATS) of minimal_sos_shared and irreducible_sos.

Run:  python benchmarks/closure_refactor_check.py small   (correctness corpus sample)
      python benchmarks/closure_refactor_check.py large   (genome-scale sample, timings)
Writes benchmarks/closure_refactor_check_<mode>.csv
"""
import csv
import importlib.util
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
PROJ = os.path.dirname(PAPER)
REPO = os.path.normpath(os.path.join(PROJ, "..", ".."))
sys.path[:0] = [PROJ, os.path.join(REPO, "src")]

from pyCOT.io.functions import read_txt                                         # noqa: E402
from pyCOT.analysis.organizations.io_pyCOT import build_rndata                  # noqa: E402
from pyCOT.analysis.organizations.erc import compute_ercs                       # noqa: E402
from pyCOT.analysis.organizations.hierarchy import build_hierarchy              # noqa: E402
from pyCOT.analysis.organizations.synergy import compute_synergies_basis_first  # noqa: E402
from pyCOT.analysis.organizations.complementarity import compute_complementarities  # noqa: E402
from pyCOT.analysis.organizations.fundamental_graph import FundamentalGraph     # noqa: E402
from pyCOT.analysis.organizations.max_semiorg import (compute_max_semiorganization,  # noqa: E402
                                                     max_semiorganization_species)
import gen_v2.engine as new                                                     # noqa: E402
from gen_v2.networks import discover_networks                                   # noqa: E402

spec = importlib.util.spec_from_file_location(
    "engine_before", os.path.join(REPO, "projects", "COT_Fundamental_Generators_Legacy", "gen_v2", "engine.py"))
old = importlib.util.module_from_spec(spec)
sys.modules["engine_before"] = old          # dataclasses look their module up here
spec.loader.exec_module(old)

REPEATS = 3
LARGE = ["iAB_RBC_283", "iAF1260", "iML1515", "RECON1", "iMM1415", "iCHOv1_DG44", "iYS1720", "Recon3D"]


def prepare(path, name):
    rn = build_rndata(read_txt(path), network_id=name)
    ercs = compute_ercs(rn, verify=False)
    hier = build_hierarchy(ercs)
    syn = compute_synergies_basis_first(ercs, hier)
    comp = compute_complementarities(ercs, hier, syn)
    g = FundamentalGraph(ercs, hier, syn, comp)
    act, _ = compute_max_semiorganization(ercs)
    am = max_semiorganization_species(ercs, act) | rn.E0_mask
    return rn, ercs, g, am


def timed(f, *a, **k):
    best, out = None, None
    for _ in range(REPEATS):
        t = time.perf_counter()
        out = f(*a, **k)
        dt = time.perf_counter() - t
        best = dt if best is None else min(best, dt)
    return out, best


def compare(name, path, small):
    rn, ercs, g, am = prepare(path, name)
    row = {"network": name, "n_reactions": rn.n_reactions, "n_ercs": len(ercs)}
    A, row["t_shared_before"] = timed(old.minimal_sos_shared, g, ercs, alive_mask=am)
    B, row["t_shared_after"] = timed(new.minimal_sos_shared, g, ercs, alive_mask=am)
    row["same_min"] = A["minimal"] == B["minimal"]
    row["same_states"] = A["stats"] == B["stats"]
    IA, row["t_irr_before"] = timed(old.irreducible_sos, A["sos"], A["close"], bottom=rn.E0_mask)
    IB, row["t_irr_after"] = timed(new.irreducible_sos, B["sos"], B["close"], bottom=rn.E0_mask)
    row["same_irr"] = IA == IB
    row["n_F"], row["n_irr"] = len(B["sos"]), len(IB["irreducible"])
    if small:
        for key, fo, fn in (("lifted", old.minimal_sos_lifted, new.minimal_sos_lifted),
                            ("reference", old.minimal_sos_per_erc_reference, new.minimal_sos_per_erc_reference)):
            row[f"same_{key}"] = fo(g, ercs, alive_mask=am)["minimal"] == fn(g, ercs, alive_mask=am)["minimal"]
        ro = old.explore_requirement_directed(g, ercs, alive_mask=am)
        rn_ = new.explore_requirement_directed(g, ercs, alive_mask=am)
        row["same_reqdir"] = set(ro.all_so_masks) == set(rn_.all_so_masks)
    return row


def main(mode):
    small = mode == "small"
    if small:
        bf = [r for r in csv.DictReader(open(os.path.join(PAPER, "bruteforce_results.csv"), encoding="utf-8"))
              if r["status"] == "ok"]
        rnd = random.Random(0)
        bio = rnd.sample([r for r in bf if r["source"] == "biomodels"], 120)
        bpm = rnd.sample([r for r in bf if r["source"] == "bpm"], 40)
        P = {n: p for n, p, _ in discover_networks(1, 80)}
        bpm_dir = os.path.join(REPO, "data", "synthetic", "binary_polymer")
        nets = [(r["network"], P[r["network"]]) for r in bio if r["network"] in P] + \
               [(r["network"], os.path.join(bpm_dir, r["network"] + ".txt")) for r in bpm]
        nets.append(("example_network", os.path.join(PAPER, "example_network.txt")))
    else:
        P = {n: p for n, p, _ in discover_networks(300, 10**7)}
        nets = [(n, P[n]) for n in LARGE if n in P]
    out = os.path.join(HERE, f"closure_refactor_check_{mode}.csv")
    rows = []
    for i, (name, path) in enumerate(nets, 1):
        try:
            row = compare(name, path, small)
        except Exception as exc:
            row = {"network": name, "error": repr(exc)[:200]}
        rows.append(row)
        flags = {k: v for k, v in row.items() if k.startswith("same_")}
        print(f"[{i}/{len(nets)}] {name}: {flags} shared {row.get('t_shared_before', 0):.4f}->"
              f"{row.get('t_shared_after', 0):.4f}s irr {row.get('t_irr_before', 0):.4f}->"
              f"{row.get('t_irr_after', 0):.4f}s {row.get('error', '')}", flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    bad = [r["network"] for r in rows if "error" in r or not all(v for k, v in r.items() if k.startswith("same_"))]
    print(f"\n{len(rows)} networks; differing or failing: {bad if bad else 'none'}")
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "small")
