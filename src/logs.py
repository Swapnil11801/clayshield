"""Read the drill logs and fit the clay/sand model to them."""
import csv
import ctypes
import itertools
import math
import os
import subprocess
import tempfile

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA, RESULTS = os.path.join(ROOT, "data"), os.path.join(ROOT, "results")
NZ, DZ, ZS = 60, 1.524, 7.62           # the logs are in 5-foot steps down to 300 feet
LMIN, LMAX = 0.1, 5.0                  # prior range of the sideways correlation length, km
Z = (np.arange(NZ) + 0.5) * DZ


def lib(name, *flags):
    """Compile a C file once and load it."""
    src = os.path.join(ROOT, "src", name + ".c")
    so = os.path.join(tempfile.gettempdir(), f"clayshield_{name}_{os.getuid()}.so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", *flags, src, "-o", so + str(os.getpid()), "-lm"], check=True)
        os.replace(so + str(os.getpid()), so)
    return ctypes.CDLL(so)


def rows(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def logs():
    """clay[hole, step] and brown_sand[hole, step] for the five holes."""
    clay, brown = np.zeros((5, NZ), int), np.zeros((5, NZ), int)
    for r in rows("drill_logs.csv"):
        a, b = round(float(r["top_m"]) / DZ), round(float(r["base_m"]) / DZ)
        h, d = int(r["hole"]) - 1, r["description"].lower()
        clay[h, a:b] = 1 - int(r["is_sand"])
        brown[h, a:b] = int(r["is_sand"] == "1" and "brown" in d)
    return clay, brown


def positions():
    """Hole positions in km."""
    p = np.array([[float(r["lon"]), float(r["lat"])] for r in rows("drill_holes.csv")])
    c = p.mean(0)
    return (p - c) * [111.32 * math.cos(math.radians(c[1])), 110.8]


def fit(clay, xy, burn=20000, keep=2000, thin=100, seed=1, lmin=LMIN, lmax=LMAX):
    """Posterior draws of (a, b, l, w, lam) and the latent field at the holes."""
    clay = np.ascontiguousarray(clay, np.int32)
    n = len(clay)
    D = np.ascontiguousarray(np.linalg.norm(xy[:, None] - xy[None], axis=2), float)
    out = np.zeros((keep, 5 + n * NZ))
    f = lib("litho").fit
    f(ctypes.c_int(n), clay.ctypes.data_as(ctypes.c_void_p), D.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(burn),
      ctypes.c_int(keep), ctypes.c_int(thin), ctypes.c_ulonglong(seed), ctypes.c_double(lmin), ctypes.c_double(lmax),
      out.ctypes.data_as(ctypes.c_void_p))
    return out[:, :5], out[:, 5:].reshape(keep, n, NZ)


def beds(col, value=1):
    return [len(list(g)) for v, g in itertools.groupby(col) if v == value]


def screen(clay, brown):
    """First step of the first brown sand at least two steps (3 m) thick."""
    ok = [k for k in range(NZ - 1) if brown[k] and brown[k + 1]]
    return ok[0]
