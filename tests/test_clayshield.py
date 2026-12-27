"""python tests/test_clayshield.py"""
import ctypes
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from logs import DZ, NZ, RESULTS, fit, lib, logs, positions, screen  # noqa: E402
from model import K0, WI, YEAR, Field, run  # noqa: E402

KS, ANI, KC, POR, N, DX = 3e-4, 0.3, 1e-8, 0.25, 9, 62.5


def small(col, k, steps, hb, q, np_=4000, every=False):
    """A 9 x 9 column box with the same layers everywhere."""
    nl = len(col)
    clay = np.repeat(np.asarray(col, np.int32), N * N).copy()
    top, num = np.full((N, N), -1, np.int32), np.zeros((N, N), np.int32)
    at = (slice(None), slice(None)) if every else (4, 4)
    top[at], num[at] = k, steps
    Q, out, info = np.array([q], float), np.zeros((1, np_)), np.zeros(9)
    p, D = (lambda a: a.ctypes.data_as(ctypes.c_void_p)), ctypes.c_double
    lib("flow", "-ffast-math", "-fno-finite-math-only").run(N, N, nl, D(DX), D(DZ), p(clay), D(KS), D(ANI), D(KC), D(POR), p(top), p(num), 4, 4,
                                                            D(hb), 0, 1, p(Q), np_, p(out), p(info))
    return out[0], info


def test_travel_time_through_layers_is_exact():
    clay, brown = logs()
    col, k = clay[0, K0:], screen(clay[0], brown[0]) - K0
    kv = np.where(col, KC, KS * ANI)
    q = 0.5333 / (DZ / kv).sum()
    t, info = small(col, k, 2, -0.5333, q * DX ** 2 * 1e-3)
    assert abs(np.median(t) / (POR * k * DZ / q) - 1) < 1e-3
    assert abs(info[3] / (N * N * DX ** 2) / q - 1) < 1e-6


def test_drop_in_water_level_is_exact():
    clay, brown = logs()
    col, k = clay[0, K0:], screen(clay[0], brown[0]) - K0
    r = DZ / np.where(col, KC, KS * ANI)
    _, info = small(col, k, 1, 0.0, 1e-6, every=True)
    assert abs(-info[5] / ((r[:k].sum() + r[k] / 2) / DX ** 2) - 1) < 1e-6


def test_mean_age_times_pumping_is_the_water_volume():
    col = (np.arange(35) == 3).astype(int)
    t, _ = small(col, 10, 2, 0.0, 1e-4, 64000)
    assert abs(t.mean() * 1e-4 / (POR * (N * DX) ** 2 * 35 * DZ) - 1) < 0.02


def test_simulated_ground_matches_the_drill_hole():
    clay, brown = logs()
    xy = positions()
    th, Y = fit(clay, xy, burn=2000, keep=50)
    F = Field(0.5, xy - xy[0])
    c = F.draw(th[-1, :4], Y[-1], np.random.default_rng(0))
    assert (c[:, WI, WI] == clay[0]).all()
    _, i = run(c, screen(clay[0], brown[0]), KS, ANI, KC, POR, [14, 143])
    assert abs(i["balance"] - 1) < 1e-6


def test_logs_are_complete():
    clay, brown = logs()
    assert clay.shape == (5, NZ) and [round(screen(clay[h], brown[h]) * DZ, 1) for h in range(5)] == [53.3, 62.5, 59.4, 45.7, 67.1]


def test_results_support_the_claims_on_the_page():
    s = json.load(open(os.path.join(RESULTS, "summary.json")))
    y, r = s["years"].index, s["rates"].index
    k = s["risk"]
    assert s["logs"]["p"] > 0.05
    assert k["water"][r(14)][y(50)] > 4 * k["water_flat"][r(14)][y(50)]
    assert k["arsenic"][r(14)][y(50)] < 0.05 < 0.2 < k["arsenic"][r(143)][y(100)]
    risk = [s["risk_by_hole"][h]["arsenic"][r(14)][y(100)] for h in "31425"]
    assert risk == sorted(risk)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
