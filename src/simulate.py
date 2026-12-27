"""Run water through thousands of possible undergrounds (about 45 minutes on two cores).

python src/simulate.py [runs per hole]
"""
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from multiprocessing import Pool  # noqa: E402

import numpy as np  # noqa: E402

from logs import NZ, RESULTS, fit, logs, positions, screen  # noqa: E402
from model import NX, Field, run  # noqa: E402

RATES = [5, 14, 30, 60, 143]           # pumping from the brown sand, mm of water per year over the land
QUANT = np.array([1, 2, 5, 10, 15, 17.5, 20, 25, 30, 40, 50, 60, 70, 80, 90, 95])
BINS = 25


def job(a):
    h, lam, draws, seed = a
    clay, brown = logs()
    xy = positions()
    rng = np.random.default_rng(seed)
    order = [h] + [i for i in range(5) if i != h]
    F, k, out = Field(lam, xy[order] - xy[h]), screen(clay[h], brown[h]), []
    flat = np.repeat(clay[h], NX * NX).reshape(NZ, NX, NX).astype(np.int32)
    for n, (th, y) in enumerate(draws):
        c = F.draw(th, y[order], rng)
        kc, ks = 10 ** rng.uniform(-9, -7), 10 ** rng.uniform(np.log10(3e-5), -3)
        ani, por = 10 ** rng.uniform(-1, 0), rng.uniform(0.2, 0.3)
        kd, src = 10 ** rng.uniform(0, 1), rng.uniform(240, 415)
        T, i = run(c, k, ks, ani, kc, por, RATES, npart=200)
        row = [h, lam, th[3], th[2], kc, ks, ani, por, kd, src, i["background_mm"], i["balance"], c[25:k].mean()]
        q = np.percentile(T, QUANT, axis=1, method="higher").T
        flatq, flat_bg, openq = np.full_like(q, np.nan), np.nan, np.full_like(q, np.nan)
        if n % 3 == 0:                 # the same case with the drilled layers continuing for ever
            T2, i2 = run(flat, k, ks, ani, kc, por, RATES, npart=200)
            flatq, flat_bg = np.percentile(T2, QUANT, axis=1, method="higher").T, i2["background_mm"]
        if n % 6 == 0:                 # the same case with water also allowed in from below
            openq = np.percentile(run(c, k, ks, ani, kc, por, RATES, open_base=True, npart=200)[0], QUANT, axis=1, method="higher").T
        out.append((row + [flat_bg] + list(i["drawdown"]), q, flatq, openq))
    return out


if __name__ == "__main__":
    per = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    clay, _ = logs()
    fits = [fit(clay, positions(), seed=s, keep=1500) for s in (11, 12)]
    th, Y = (np.concatenate([f[i] for f in fits]) for i in (0, 1))
    order = np.argsort(th[:, 4])
    jobs, rng = [], np.random.default_rng(3)
    for h in range(5):
        for b, ids in enumerate(np.array_split(order, BINS)):
            pick = rng.choice(ids, per // BINS)
            jobs.append((h, float(np.median(th[ids, 4])), [(th[n, :4], Y[n]) for n in pick], 1000 * h + b))
    res = []
    with Pool(2) as p:
        for n, r in enumerate(p.imap_unordered(job, jobs)):
            res += r
            if n % 10 == 9:
                print(n + 1, "of", len(jobs), flush=True)
    names = "hole lam w l kc ks ani por kd src background balance clay_above flat_background".split() + [f"drawdown_{r}" for r in RATES]
    np.savez_compressed(os.path.join(RESULTS, "runs.npz"), names=names, rates=RATES, quant=QUANT,
                        table=np.array([r[0] for r in res]), gaps=np.array([r[1] for r in res], np.float32),
                        flat=np.array([r[2] for r in res], np.float32), open=np.array([r[3] for r in res], np.float32))
