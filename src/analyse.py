"""Turn the simulated runs into the numbers on the results page."""
import itertools
import json
import os

import numpy as np

from logs import DZ, RESULTS, beds, fit, logs, positions, screen
from model import K0

BUDGET = 176                           # all groundwater pumped in Matlab, mm/year (von Bromssen et al., 2014)
BACK, LIMIT = 9.0, 50.0                # usual arsenic in brown-sand wells and the Bangladesh limit, ug/L
YEARS = [10, 20, 30, 50, 75, 100, 150, 200, 300, 500, 1000]


def time_at(q, T, f):
    """Years until a share f of the well's water has come from above 38 m."""
    out = np.full(T.shape[:2], np.inf)
    for i in range(len(T)):
        for r in range(T.shape[1]):
            t = T[i, r]
            if np.isnan(t[0]):
                out[i, r] = np.nan
                continue
            a = np.interp(f[i] * 100, q, np.where(np.isfinite(t), np.log(np.maximum(t, 1e-6)), 60))
            out[i, r] = np.exp(a) if a < 40 else np.inf
    return out


def ranks(x):
    r = np.empty(len(x))
    r[np.argsort(x, kind="stable")] = np.arange(len(x))
    return r


def main(budget=BUDGET, save=True):
    d = np.load(os.path.join(RESULTS, "runs.npz"))
    t = {n: d["table"][:, i] for i, n in enumerate(d["names"])}
    rates, q = d["rates"].tolist(), d["quant"]
    f = (LIMIT - BACK) / (t["src"] - BACK)
    R = 1 + 2.65 * (1 - t["por"]) * t["kd"] / t["por"]
    ok = t["background"] <= budget
    hole = t["hole"].astype(int)
    clay, brown = logs()
    t["hole_clay"] = np.array([clay[h, K0:screen(clay[h], brown[h])].sum() * DZ for h in range(5)])[hole]
    W = {k: time_at(q, d[k], f) for k in ("gaps", "flat", "open")}
    by_hole = lambda x, m: float(np.mean([x[m & (hole == h)].mean() for h in range(5)]))

    def risk(T, m, r):
        return [[by_hole(T[:, j] * r <= y, m) for y in YEARS] for j in range(len(rates))]

    one = np.ones(len(ok))
    has_flat, has_open = ~np.isnan(W["flat"][:, 0]), ~np.isnan(W["open"][:, 0])
    out = dict(n=len(ok), n_kept=int(ok.sum()), rates=rates, years=YEARS, budget=budget,
               share_needed=np.percentile(f, [0, 50, 100]).tolist(), retardation=np.percentile(R, [5, 50, 95]).tolist())
    out["risk"] = {"water": risk(W["gaps"], ok, one), "arsenic": risk(W["gaps"], ok, R),
                   "water_flat": risk(W["flat"], ok & has_flat, one), "arsenic_flat": risk(W["flat"], ok & has_flat, R),
                   "water_open": risk(W["open"], ok & has_open, one), "arsenic_open": risk(W["open"], ok & has_open, R),
                   "water_unfiltered": risk(W["gaps"], ok | True, one), "arsenic_unfiltered": risk(W["gaps"], ok | True, R)}
    out["risk_by_hole"] = {str(h + 1): {"water": [[float((W["gaps"][ok & (hole == h), j] <= y).mean()) for y in YEARS] for j in range(len(rates))],
                                        "arsenic": [[float((W["gaps"][ok & (hole == h), j] * R[ok & (hole == h)] <= y).mean()) for y in YEARS]
                                                    for j in range(len(rates))], "n": int((ok & (hole == h)).sum())} for h in range(5)}
    pct = lambda x: [None if not np.isfinite(v) else float(v) for v in np.percentile(x, [5, 25, 50, 75, 95], method="lower")]
    out["water_years"] = {str(r): pct(W["gaps"][ok, j]) for j, r in enumerate(rates)}
    out["water_years_flat"] = {str(r): pct(W["flat"][ok & has_flat, j]) for j, r in enumerate(rates)}
    m = ok & has_flat
    out["flat_over_gaps"] = {str(r): pct(W["flat"][m, j] / W["gaps"][m, j]) for j, r in enumerate(rates)}
    out["background"] = dict(kept=pct(t["background"][ok]), all=pct(t["background"]), flat=pct(t["flat_background"][has_flat]))
    out["drawdown"] = {str(r): pct(t[f"drawdown_{r}"][ok]) for r in rates}
    out["kept_by_width"] = []
    for l in np.unique(t["lam"]):
        g = t["lam"] == l
        out["kept_by_width"].append([float(l), float(ok[g].mean()), float(np.median(W["gaps"][g & ok, 1])) if (g & ok).any() else None])
    lab = {"kc": "How easily clay lets water through", "lam": "How far clay beds reach sideways", "w": "Clay shared across the area",
           "ks": "How easily sand lets water through", "ani": "Up-down against sideways flow in sand", "clay_above": "Clay in the wider area, 38 m to the screen", "hole_clay": "Clay in the drill hole, 38 m to the screen",
           "por": "Pore space"}
    lab2 = dict(lab, kd="How strongly sand holds arsenic", src="Arsenic in the shallow water")
    out["drivers"] = {}
    for nm, T, L in (("water", W["gaps"], lab), ("arsenic", W["gaps"] * R[:, None], lab2)):
        for j, r in enumerate(rates):
            y = ranks(np.where(np.isfinite(T[ok, j]), T[ok, j], 1e30))
            X = np.stack([ranks(t[k][ok]) for k in L], 1)
            X, y = (X - X.mean(0)) / X.std(0), (y - y.mean()) / y.std()
            b = np.linalg.lstsq(X, y, rcond=None)[0]
            out["drivers"][f"{nm}_{r}"] = dict(r2=float(1 - ((y - X @ b) ** 2).mean()), effect={L[k]: float(v) for k, v in zip(L, b)})
    if not save:
        return out
    # the same answers with a stricter limit on the natural downward flow
    out["stricter"] = {}
    for b in (100, 50, 25):
        x = main(b, save=False)
        out["stricter"][str(b)] = dict(n_kept=x["n_kept"], risk=x["risk"])
    # the drill logs themselves
    xy = positions()
    rng = np.random.default_rng(0)
    c = clay[:, 10:]
    pairs = list(itertools.combinations(range(5), 2))
    agree = np.mean([(c[i] == c[j]).mean() for i, j in pairs])
    null = []
    for _ in range(20000):
        e = [np.roll(k, rng.integers(c.shape[1])) for k in c]
        null.append(np.mean([(e[i] == e[j]).mean() for i, j in pairs]))
    th = fit(clay, xy, seed=11, keep=1500)[0]
    out["logs"] = dict(agree=float(agree), chance=float(np.mean(null)), p=float(np.mean(np.array(null) >= agree - 1e-12)),
                       distances=sorted(float(np.linalg.norm(xy[i] - xy[j])) for i, j in pairs),
                       width=np.percentile(th[:, 4], [5, 50, 95]).tolist(), shared=np.percentile(th[:, 3], [5, 50, 95]).tolist(),
                       holes=[dict(screen=screen(clay[h], brown[h]) * DZ, clay=float(clay[h, K0:screen(clay[h], brown[h])].sum() * DZ),
                                   thickest=max(beds(clay[h, K0:screen(clay[h], brown[h])]) or [0]) * DZ) for h in range(5)])
    json.dump(out, open(os.path.join(RESULTS, "summary.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    o = main()
    print(json.dumps({k: v for k, v in o.items() if k not in ("risk_by_hole",)}, indent=None)[:6000])
