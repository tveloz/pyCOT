"""Resumable parallel job runner: each result is appended to a JSON-lines file as soon
as it is done; jobs whose key is already in the file are skipped, so an interrupted
run continues where it stopped."""
from __future__ import annotations

import json
import os
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def done_keys(path):
    p = Path(path)
    if not p.exists():
        return set()
    keys = set()
    for line in open(p):
        line = line.strip()
        if line:
            row = json.loads(line)
            if "error" not in row:              # failed jobs are retried
                keys.add(row["key"])
    return keys


def load(path):
    return [json.loads(l) for l in open(path) if l.strip()]


def _call(args):
    fn, key, kw = args
    warnings.filterwarnings("ignore")
    try:
        res = fn(**kw)
        return dict(key=key, **kw, result=res)
    except Exception as e:                       # record the failure, keep the run going
        return dict(key=key, **kw, error=repr(e))


def run_jobs(fn, jobs, path, workers=7, log=print):
    """jobs: list of (key, kwargs). fn must be a module-level function."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    have = done_keys(path)
    todo = [(fn, k, kw) for k, kw in jobs if k not in have]
    log(f"{path}: {len(jobs)} jobs, {len(jobs) - len(todo)} already done, {len(todo)} to run")
    if not todo:
        return
    with Pool(workers) as p, open(path, "a") as fh:
        for i, r in enumerate(p.imap_unordered(_call, todo), 1):
            fh.write(json.dumps(r, default=_default) + "\n")
            fh.flush()
            log(f"  [{i}/{len(todo)}] {r['key']}" + (f" ERROR {r['error']}" if "error" in r else ""))
