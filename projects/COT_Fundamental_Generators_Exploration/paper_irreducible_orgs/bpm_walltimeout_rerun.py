"""
bpm_walltimeout_rerun.py -- re-runs the binary polymer networks whose row in
scaling_bpm.csv has status "timeout Ns" (whole-network wall limit of
corpus_scaling.py bpm, reached with REPEATS = 3 timed runs per exploration),
with one timed run per exploration, each stage logging its start and end,
and the same search budget (1 s per
reaction), to record at which stage they stop. Wall limit: 300 s + 3 s per
reaction, as in corpus_scaling.py. Writes scaling_bpm_walltimeout.csv.

Run:  python bpm_walltimeout_rerun.py
"""
import csv
import multiprocessing as mp
import os
import sys
import time

import corpus_scaling as cs

INDEXED = len(sys.argv) > 1 and sys.argv[1] == "indexed"
OUT = os.path.join(cs._here, "scaling_bpm_walltimeout_indexed.csv" if INDEXED else "scaling_bpm_walltimeout.csv")
WORKERS = 4


def irreducible_sos_indexed(minimal, erc_mask, close, *, bottom=0):
    """
    Same output as gen_v2.engine.irreducible_sos(F, close, bottom=bottom) for
    F = union of minimal.values() (minimal: ERC index -> Min(E) as species
    masks; erc_mask: ERC index -> species mask). irreducible_sos collects the
    members of F strictly below X by testing every member of F. Every Y in F
    belongs to Min(E) for an ERC E contained in Y, so Y strictly below X
    implies that E is contained in X: it suffices to test the members of
    Min(E) for the ERCs E contained in X. Checked identical (irreducible,
    elementary, reducible, lower covers) on bpm_0415, 0434, 0386, 0830, 0749.
    """
    sos = set()
    for v in minimal.values():
        sos |= v
    order = sorted((m for m in sos if m & ~bottom), key=lambda m: bin(m).count("1"))
    keys = [(erc_mask[e], [Y for Y in minimal[e] if Y & ~bottom]) for e in minimal]
    irreducible, elementary, reducible, lower = [], [], [], {}
    for X in order:
        U, any_below = 0, False
        for Em, Ys in keys:
            if Em & ~X:
                continue
            for Y in Ys:
                if Y != X and Y & ~X == 0:
                    U |= Y
                    any_below = True
        J = close(U) if any_below else 0
        if J == X:
            reducible.append(X)
        else:
            irreducible.append(X)
            lower[X] = J
            if not any_below:
                elementary.append(X)
    return {"irreducible": irreducible, "elementary": elementary, "reducible": reducible, "lower_cover": lower}


def run_one(name, path, q, budget):
    """cs.process with one timed run per exploration; each stage logs its start and end."""
    cs.REPEATS = 1
    import gen_v2.engine as eng
    import pyCOT.analysis.organizations.erc as erc_mod
    import pyCOT.analysis.organizations.synergy as syn_mod
    t0 = time.perf_counter()

    def logged(mod, fname):
        f = getattr(mod, fname)

        def w(*a, **k):
            print(f"    {name} {fname} start {time.perf_counter() - t0:.0f}s", flush=True)
            r = f(*a, **k)
            print(f"    {name} {fname} end {time.perf_counter() - t0:.0f}s", flush=True)
            return r
        setattr(mod, fname, w)
    for mod, fname in ((erc_mod, "compute_ercs"), (syn_mod, "compute_synergies_basis_first"),
                       (eng, "minimal_sos_shared"), (eng, "minimal_sos_lifted"), (eng, "irreducible_sos")):
        logged(mod, fname)
    if INDEXED:
        stash = {}
        shared = eng.minimal_sos_shared

        def shared_stash(g, *a, **k):
            R = shared(g, *a, **k)
            stash["g"], stash["R"] = g, R
            return R
        eng.minimal_sos_shared = shared_stash
        old_irr = eng.irreducible_sos

        def irr(sos, close, *, bottom=0):
            R, g = stash["R"], stash["g"]
            assert set(sos) == R["sos"]
            print(f"    {name} irreducible_sos_indexed start {time.perf_counter() - t0:.0f}s", flush=True)
            I = irreducible_sos_indexed(R["minimal"], g.species_mask, close, bottom=bottom)
            print(f"    {name} irreducible_sos_indexed end {time.perf_counter() - t0:.0f}s", flush=True)
            return I
        irr.__wrapped__ = old_irr
        eng.irreducible_sos = irr
    cs.process(name, path, q, budget, True)


if __name__ == "__main__":
    with open(cs.BPM_CSV, newline="", encoding="utf-8") as fh:
        todo = [(r["network"], int(r["n_reactions"])) for r in csv.DictReader(fh) if r["status"].startswith("timeout")]
    if INDEXED:
        with open(os.path.join(cs._here, "scaling_bpm_walltimeout.csv"), newline="", encoding="utf-8") as fh:
            wt = {r["network"] for r in csv.DictReader(fh) if r["status"] == "wall_timeout"}
        todo = [t for t in todo if t[0] in wt]
    todo.sort(key=lambda t: t[1])
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        csv.DictWriter(fh, fieldnames=cs.FIELDS).writeheader()
    ctx = mp.get_context("spawn")
    running = []
    print(f"[rerun] {len(todo)} networks", flush=True)
    while todo or running:
        while todo and len(running) < WORKERS:
            name, nrx = todo.pop(0)
            q = ctx.Queue()
            p = ctx.Process(target=run_one, args=(name, os.path.join(cs.BPM_DIR, name + ".txt"), q, cs.BPM_S_PER_RXN * nrx))
            p.start()
            running.append((name, nrx, p, q, time.perf_counter()))
        time.sleep(1)
        still = []
        for name, nrx, p, q, t0 in running:
            row = None
            try:
                row = q.get_nowait()
            except Exception:
                pass
            if row is None and time.perf_counter() - t0 > cs.BPM_WALL_BASE_S + 3 * cs.BPM_S_PER_RXN * nrx:
                row = {"network": name, "status": "wall_timeout", "n_reactions": nrx}
            if row is None and not p.is_alive():
                try:
                    row = q.get(timeout=2)
                except Exception:
                    row = {"network": name, "status": "error: worker died", "n_reactions": nrx}
            if row is None:
                still.append((name, nrx, p, q, t0))
                continue
            if p.is_alive():
                p.terminate()
            p.join()
            with open(OUT, "a", newline="", encoding="utf-8") as fh:
                csv.DictWriter(fh, fieldnames=cs.FIELDS, extrasaction="ignore").writerow(row)
            print(f"  {name} ({nrx} rxn): {row.get('status')} live={row.get('n_live')} t_ercwise={row.get('t_ercwise')} "
                  f"t_hier={row.get('t_hier')} found={row.get('found_ercwise')} wall={time.perf_counter() - t0:.0f}s", flush=True)
        running = still
