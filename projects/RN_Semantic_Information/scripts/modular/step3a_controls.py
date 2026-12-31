"""Step 3a controls (mod_cue2; the three settings selected in step3a_cue.select()).

  noise  step3a_noise.jsonl  why is the noisy cue worse than the uninformative one?
                             Level noise sigma_Q on the cue supplies only, with
                             - independent paths on Qa and Qb (sigma_Q 0.1, 0.2, 0.5),
                             - one common path on Qa and Qb (sigma_Q 0.5),
                             - either, mean-corrected: kbar_Q exp(-sigma_Q^2 / 2), so the
                               mean cue supply equals the noise-free one.
                             Environment classes sigma = 0 and sigma = 0.05, theta = 100;
                             same supplies as step3a_kw (same seeds).
  lam    step3a_lam.jsonl    width of the timing window: periodic supply, cue lead lam on a
                             grid of 16 values over the period, delta 0.56 and 0.6, couplers
                             c6 and slow, q in {0.1, 0.3, 1}, q2 in {0, 0.3}."""
from __future__ import annotations

import itertools
import sys

import numpy as np

import affordance as A
import step3a_cue as S
from jobs import run_jobs

OUT = "../../outputs/modular/"
VARIANTS = {"ind_0.1": (0.1, False, False), "ind_0.2": (0.2, False, False), "ind_0.5": (0.5, False, False),
            "common_0.5": (0.5, True, False), "ind_0.5_mc": (0.5, False, True), "common_0.5_mc": (0.5, True, True)}
ENVS = [(0.0, 10.0), (0.05, 100.0)]
LAMS = [k / 16 for k in range(-7, 9)]           # -7/16 ... 1/2


def noise_job(delta, coupler, lam, q, q2, variant, sigma, theta, N):
    sq, common, mc = VARIANTS[variant]
    net = S.net_of(delta, coupler, q, q2)
    kq = float(np.exp(-sq ** 2 / 2)) if mc else 1.0
    seed = A.seed_of(sigma, theta)
    env = A.sample_env2(np.random.default_rng(seed), N, [1, 1, kq, kq], 0.95, S.offsets(lam),
                        [sigma, sigma, sq, sq], theta, 26 * A.P, common=[(2, 3)] if common else ())
    return A.measure_orgs(net, env, S.ORGS, S.INFL, seed=seed, supply_swaps={"cue": [2, 3], "R": [0, 1]},
                          state_swaps={"AB": ["A", "B"], "K": ["Ka", "Kb"]})


def noise():
    jobs = []
    for x in S.select():
        for (sg, th), v in itertools.product(ENVS, VARIANTS):
            key = f"{x['delta']}|{x['coupler']}|{x['lam']}|{x['q']}|{x['q2']}|{v}|{sg}|{th}"
            jobs.append((key, dict(delta=x["delta"], coupler=x["coupler"], lam=x["lam"], q=x["q"], q2=x["q2"],
                                   variant=v, sigma=sg, theta=th, N=300 if sg == 0 else 600)))
    run_jobs(noise_job, jobs, OUT + "step3a_noise.jsonl")


def lam():
    jobs = [(f"{d}|{c}|{l}|{q}|{q2}", dict(delta=d, coupler=c, lam=l, q=q, q2=q2))
            for d, c, l, q, q2 in itertools.product([0.56, 0.6], ["c6", "slow"], LAMS, [0.1, 0.3, 1.0], [0.0, 0.3])]
    run_jobs(S.scan_job, jobs, OUT + "step3a_lam.jsonl")


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("noise", "all"):
        noise()
    if stage in ("lam", "all"):
        lam()
