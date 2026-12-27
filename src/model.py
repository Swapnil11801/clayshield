"""Build one possible underground around a drill hole and run water through it."""
import ctypes

import numpy as np

from logs import DZ, NZ, Z, ZS, lib

NX, DX = 64, 62.5                      # a 4 km square of 62.5 m columns
K0 = 25                                # the model starts at 38.1 m, the depth of the shallowest brown sand
NL = NZ - K0
WI = 28                                # the drilled column; wells stand every 8 columns (500 m)
AREA = (8 * DX) ** 2                   # land served by one well, m2
YEAR = 365.25 * 86400
GRADIENT = 0.01                        # measured downward gradient in Matlab
NP = 400


def grid_xy():
    """Column centres in km, relative to the drilled column."""
    a = (np.arange(NX) - WI) * DX / 1000
    return np.stack([np.tile(a, NX), np.repeat(a, NX)], 1)


class Field:
    """Random clay fields for one sideways correlation length and one drill hole."""

    def __init__(self, lam, others):
        """others: positions (km) of all holes relative to the drilled one, which comes first."""
        self.lam, self.n = lam, len(others)
        p = np.concatenate([others, grid_xy()]).astype(np.float32)
        d = np.sqrt(((p[:, None] - p[None]) ** 2).sum(2))
        self.d = d[:, :self.n].astype(float)
        c = np.exp(-d / lam)
        c[np.diag_indices(len(c))] += 1e-5
        self.L = np.linalg.cholesky(c)

    def draw(self, th, y, rng):
        """Clay (1) or sand (0) in every cell, given the latent values y at the holes."""
        a, b, l, w = th
        lz = np.linalg.cholesky(np.exp(-np.abs(Z[:, None] - Z[None]) / l))
        g = np.sqrt(1 - w) * (self.L @ rng.standard_normal((len(self.L), NZ), np.float32)) + np.sqrt(w) * rng.standard_normal(NZ)
        g = g @ lz.T
        c = w + (1 - w) * np.exp(-self.d / self.lam)
        c[np.arange(self.n), np.arange(self.n)] = 1.0
        W = np.linalg.solve(c[:self.n], c.T).T                    # kriging weights, exact for this covariance
        m = a + b * np.exp(-Z / ZS)
        f = m + g + W @ (y - m - g[:self.n])
        return (f[self.n:] > 0).astype(np.int32).T.reshape(NZ, NX, NX)


def wells(clay, k):
    """A well every 500 m, screened in the two sand steps nearest to step k."""
    top, num = np.full((NX, NX), -1, np.int32), np.zeros((NX, NX), np.int32)
    for j in range(4, NX, 8):
        for i in range(4, NX, 8):
            s = clay[K0:, j, i] == 0
            pair = np.flatnonzero(s[:-1] & s[1:])
            if j == WI and i == WI:
                top[j, i], num[j, i] = k - K0, 2
            elif len(pair):
                top[j, i], num[j, i] = pair[np.argmin(np.abs(pair - (k - K0)))], 2
            elif s.any():
                one = np.flatnonzero(s)
                top[j, i], num[j, i] = one[np.argmin(np.abs(one - (k - K0)))], 1
    return top, num


def run(clay, k, ks, ani, kc, por, rates, open_base=False, gradient=GRADIENT, npart=NP):
    """Travel times (years) from 38.1 m depth to the drilled well for each pumping rate (mm/year)."""
    c = np.ascontiguousarray(clay[K0:], np.int32)
    top, num = wells(clay, k)
    Q = np.array(rates, float) / 1000 * AREA / YEAR
    out, info = np.zeros((len(Q), npart)), np.zeros(8 + len(Q))
    p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    D = ctypes.c_double
    lib("flow", "-ffast-math", "-fno-finite-math-only").run(NX, NX, NL, D(DX), D(DZ), p(c), D(ks), D(ani), D(kc), D(por), p(top), p(num), WI, WI,
                    D(-gradient * NL * DZ), int(open_base), len(Q), p(Q), npart, p(out), p(info))
    t = np.sort(np.where(out > 1e299, np.inf, out / YEAR), 1)
    return t, dict(iters=info[:2], n_wells=int(info[2]), background_mm=info[3] / (NX * DX) ** 2 * YEAR * 1000,
                   balance=info[4] / info[2], kv=info[6], drawdown=-info[5] * Q, drawdown_mean=-info[7] * Q, inflow=info[8:])
