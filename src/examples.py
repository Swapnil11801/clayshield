"""Save a few of the possible undergrounds, to draw on the results page."""
import json
import os

import numpy as np

from logs import RESULTS, fit, logs, positions, screen
from model import WI, Field, run

N = 6
clay, brown = logs()
xy = positions()
th, Y = fit(clay, xy, seed=11, keep=1500)
rng = np.random.default_rng(42)
out = {}
for h in range(5):
    order, k, got = [h] + [i for i in range(5) if i != h], screen(clay[h], brown[h]), []
    while len(got) < N:
        n = rng.integers(len(th))
        c = Field(th[n, 4], xy[order] - xy[h]).draw(th[n, :4], Y[n][order], rng)
        kc, ks = 10 ** rng.uniform(-9, -7), 10 ** rng.uniform(np.log10(3e-5), -3)
        T, i = run(c, k, ks, 10 ** rng.uniform(-1, 0), kc, 0.25, [14, 143])
        if i["background_mm"] <= 176:
            t = np.percentile(T, 12.86, axis=1, method="higher")
            got.append(dict(rows=["".join(map(str, r)) for r in c[:, WI]], years=[float(v) if np.isfinite(v) else None for v in t]))
    out[str(h + 1)] = dict(screen=int(k), cases=got)
json.dump(out, open(os.path.join(RESULTS, "examples.json"), "w"), separators=(",", ":"))
print({h: [c["years"] for c in v["cases"]] for h, v in out.items()})
