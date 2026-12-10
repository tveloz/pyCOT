"""
closed_medium.py -- stress test: the genome-scale corpus with every inflow
reaction removed, so that the inflow closure E0 is empty.

Why: in the original files the medium (the inflow reactions) determines E0,
and every species of E0 is absorbed into the bottom of the lattice. A small
search could be an artefact of a large E0 (Recon3D: 89% of its species are in
E0). With no inflow at all, E0 = {} and every ERC of a reaction with
reactants takes part in the search, the hardest structural setting for the
algorithm.

For every network of scaling_results.csv the variant file (all lines
"Rk:  => ..." removed) is written to a temporary folder outside Dropbox, and
corpus_scaling.process -- the very same worker used for the paper, with the
same per-network limit (NETWORK_TIMEOUT_S), search budget and REPEATS -- is
run on it. Results go to benchmarks/closed_medium_results.csv (same columns
as scaling_results.csv); an interrupted run resumes where it stopped.

Run:  python benchmarks/closed_medium.py            all networks
      python benchmarks/closed_medium.py NAME ...   only these networks (test)
"""
import csv
import multiprocessing as mp
import os
import re
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
sys.path.insert(0, PAPER)
sys.path.insert(0, os.path.join(PAPER, ".."))

import corpus_scaling as cs                                   # noqa: E402
from gen_v2.networks import discover_networks          # noqa: E402

OUT_CSV = os.path.join(HERE, "closed_medium_results.csv")
VARIANT_DIR = os.path.join(tempfile.gettempdir(), "cot_closed_medium")
INFLOW = re.compile(r"^[^:]+:\s*=>")
FIELDS = cs.FIELDS + ["n_inflow_removed", "wall_s"]


def write_closed_variant(src: str, name: str) -> tuple[str, int]:
    os.makedirs(VARIANT_DIR, exist_ok=True)
    dst = os.path.join(VARIANT_DIR, f"{name}_closed.txt")
    removed = 0
    with open(src, encoding="utf-8") as fi, open(dst, "w", encoding="utf-8") as fo:
        for line in fi:
            if INFLOW.match(line):
                removed += 1
                continue
            fo.write(line)
    return dst, removed


def run_one(name: str, path: str) -> dict:
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    p = ctx.Process(target=cs.process, args=(name, path, q))
    t0 = time.perf_counter()
    p.start()
    row = None
    while p.is_alive() and time.perf_counter() - t0 < cs.NETWORK_TIMEOUT_S:
        try:
            row = q.get(timeout=5)
            break
        except Exception:
            pass
    if row is None:
        try:
            row = q.get(timeout=1)
        except Exception:
            row = {"network": name, "status": f"timeout {cs.NETWORK_TIMEOUT_S:.0f}s"}
    if p.is_alive():
        p.terminate()
    p.join()
    row["wall_s"] = round(time.perf_counter() - t0, 1)
    return row


def main(only: list[str]) -> None:
    base = [r["network"] for r in csv.DictReader(open(os.path.join(PAPER, "scaling_results.csv"), encoding="utf-8"))]
    paths = {n: p for n, p, _ in discover_networks(300, 10**7)}
    todo = [n for n in base if not only or n in only]
    done = set()
    if os.path.exists(OUT_CSV) and not only:
        done = {r["network"] for r in csv.DictReader(open(OUT_CSV, encoding="utf-8"))}
    elif not os.path.exists(OUT_CSV):
        with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS).writeheader()
    todo = [n for n in todo if n not in done]
    print(f"[closed] {len(todo)} networks to do; variants in {VARIANT_DIR}", flush=True)
    for i, name in enumerate(todo, 1):
        vpath, removed = write_closed_variant(paths[name], name)
        row = run_one(name, vpath)
        row["n_inflow_removed"] = removed
        with open(OUT_CSV, "a", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore").writerow(row)
        print(f"  [{i}/{len(todo)}] {name}: {row.get('status')} inflows_removed={removed} live={row.get('n_live')} "
              f"Irr={row.get('n_irreducible')} F={row.get('n_minimal_sos')} t_search={row.get('t_ercwise')} "
              f"same={row.get('same_min')} wall={row['wall_s']}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
