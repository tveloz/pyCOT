"""
bpm_generate.py -- a database of binary polymer model (BPM) reaction
networks (Kauffman 1986; Hordijk & Steel 2004) for main.tex, Section
"Results".

Model (one network):
  species   binary strings of length 1..L over {0,1}, written "x<string>";
  food      the strings of length <= 2 (6 species), each with an inflow
            reaction  => x<f>;
  ligation  A + B => AB for strings A, B with |AB| <= L;
  cleavage  AB => A + B, the reverse of a ligation, for a uniform sample of
            the sampled ligations (a fraction P_CLEAVE of them);
  catalysis every ligation is catalysed by 1 + Poisson(lam) species drawn
            uniformly from the non-food strings other than A, B and AB, and
            its cleavage by the same species; a catalyst c appears on both
            sides (A + B + c => AB + c), as in COT. Food species are not
            catalysts, so no reaction fires from the food alone and E_empty
            is the food set.

Size: the target number of reactions T is drawn log-uniformly in
[T_MIN, T_MAX], the catalysis level f (expected number of reactions
catalysed by a non-food string, the parameter of Hordijk & Steel) uniformly
in [F_MIN, F_MAX], and lam uniformly in [0, LAM_MAX]. With
n_lig = ceil((T - 6) / (1 + P_CLEAVE)) ligations and n_cle = T - 6 - n_lig
cleavages, L is the smallest length with at least n_lig ligations and at
least (T - 6)(1 + lam) / f non-food strings. The ligations are a uniform
sample without replacement of those of length <= L, so every network has
exactly T reactions. Everything is determined by SEED.

Output: OUT_DIR/bpm_XXXX.txt (pyCOT text format) and OUT_DIR/manifest.csv.

Run:  python bpm_generate.py
"""
from __future__ import annotations

import csv
import math
import os
import random

_here = os.path.dirname(os.path.abspath(__file__))
_repo = os.path.normpath(os.path.join(_here, "..", "..", ".."))

# -- CONFIG -----------------------------------------------------------------
N_NETWORKS = 1000
T_MIN, T_MAX = 20, 5000
P_CLEAVE = 0.5
LAM_MAX = 1.0
F_MIN, F_MAX = 0.5, 2.0
FOOD_MAX_LEN = 2
SEED = 20261119
OUT_DIR = os.path.join(_repo, "data", "synthetic", "binary_polymer")
# ---------------------------------------------------------------------------


def strings(L: int, min_len: int = 1) -> list[str]:
    return [format(i, f"0{n}b") for n in range(min_len, L + 1) for i in range(2 ** n)]


def n_ligations(L: int) -> int:
    return sum((n - 1) * 2 ** n for n in range(2, L + 1))


def ligations(L: int) -> list[tuple[str, str]]:
    return [(p[:j], p[j:]) for p in strings(L, 2) for j in range(1, len(p))]


def poisson(rng: random.Random, lam: float) -> int:
    k, p, t = 0, 1.0, math.exp(-lam)
    while True:
        p *= rng.random()
        if p <= t:
            return k
        k += 1


def generate(T: int, lam: float, f: float, rng: random.Random) -> tuple[str, dict]:
    food = strings(FOOD_MAX_LEN)
    n_lig = max(1, math.ceil((T - len(food)) / (1 + P_CLEAVE)))
    n_cle = T - len(food) - n_lig
    need_cat = (T - len(food)) * (1 + lam) / f
    L = FOOD_MAX_LEN + 1
    while n_ligations(L) < n_lig or 2 ** (L + 1) - 2 ** (FOOD_MAX_LEN + 1) < need_cat:
        L += 1
    pool = ligations(L)
    chosen = sorted(rng.sample(range(len(pool)), n_lig))
    rev = set(rng.sample(range(n_lig), n_cle))
    cat_pool = strings(L, FOOD_MAX_LEN + 1)
    lines = [f"# binary polymer model: L={L} food=strings of length <= {FOOD_MAX_LEN} "
             f"ligations={n_lig}/{len(pool)} cleavages={n_cle} lam={lam:.4f} f={f:.4f}"]
    for s in food:
        lines.append(f"in_{s}:  => x{s};")
    n_cat = []
    for k, idx in enumerate(chosen):
        a, b = pool[idx]
        ab = a + b
        excl = {a, b, ab}
        m = 1 + poisson(rng, lam)
        cats = set()
        while len(cats) < m:
            c = rng.choice(cat_pool)
            if c not in excl:
                cats.add(c)
        cats = sorted(cats)
        n_cat.append(len(cats))
        ct = "".join(f" + x{c}" for c in cats)
        left = f"x{a} + x{b}" if a != b else f"2 x{a}"
        lines.append(f"lig_{k}: {left}{ct} => x{ab}{ct};")
        if k in rev:
            lines.append(f"cle_{k}: x{ab}{ct} => {left}{ct};")
    n_assign = sum(n_cat) + sum(n_cat[k] for k in rev)
    meta = dict(L=L, n_lig=n_lig, n_lig_possible=len(pool), n_cleave=n_cle,
                n_reactions=len(food) + n_lig + n_cle, lam=round(lam, 4), f_target=round(f, 4),
                f_realised=round(n_assign / len(cat_pool), 4),
                mean_catalysts=round(sum(n_cat) / len(n_cat), 3))
    return "\n".join(lines) + "\n", meta


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    for old in os.listdir(OUT_DIR):
        if old.startswith("bpm_") and old.endswith(".txt"):
            os.remove(os.path.join(OUT_DIR, old))
    rng = random.Random(SEED)
    rows = []
    for i in range(N_NETWORKS):
        T = round(math.exp(rng.uniform(math.log(T_MIN), math.log(T_MAX))))
        lam = rng.uniform(0.0, LAM_MAX)
        f = rng.uniform(F_MIN, F_MAX)
        txt, meta = generate(T, lam, f, rng)
        name = f"bpm_{i:04d}"
        with open(os.path.join(OUT_DIR, name + ".txt"), "w", encoding="utf-8") as fh:
            fh.write(txt)
        rows.append({"network": name, "target": T, **meta})
    with open(os.path.join(OUT_DIR, "manifest.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    nr = [r["n_reactions"] for r in rows]
    Ls = [r["L"] for r in rows]
    print(f"{len(rows)} networks, reactions {min(nr)}-{max(nr)}, median {sorted(nr)[len(nr)//2]}, "
          f"L {min(Ls)}-{max(Ls)}")


if __name__ == "__main__":
    main()
