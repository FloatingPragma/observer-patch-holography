"""Independent prediction by the weighted contact network alone."""

import numpy as np

from . import run


def network(site):
    p = np.full(20, np.exp((np.sqrt(5) - 4) / 32))
    p[[0, site]] *= np.exp(-0.25)
    lap = np.zeros((20, 20))
    for i, adj in enumerate(run.run.layout()[0]):
        for j in adj:
            if i < j:
                g = 2 / (3 * (1 / p[i] + 1 / p[j]))
                lap[i, i] += g
                lap[j, j] += g
                lap[i, j] = lap[j, i] = -g
    return p, lap


def response(w, site):
    p, lap = network(site)
    t = (w / 64) ** 2
    norm = sum(1 / p)
    c = sum(p) / norm
    zeta = p - c / p
    static = zeta @ np.linalg.solve(lap + np.ones_like(lap) / 20, zeta) / norm
    f = 1 / np.sqrt(p * norm)
    proj = np.outer(f, f)
    Q = np.eye(20) - proj
    b = Q @ (f * p**2)
    a = lap * np.sqrt(p[:, None] * p) + t * np.diag(p**2)
    lo, hi = 0, t * c
    for _ in range(52):
        value = (lo + hi) / 2
        correction = b @ np.linalg.solve(Q @ a @ Q - value * Q + proj, b)
        if value > t * c - t**2 * correction:
            hi = value
        else:
            lo = value
    return 2 * np.arcsin(np.sqrt(value) / 2), static, correction


def spectrum(w, site):
    p, lap = network(site)
    vals, y = np.linalg.eigh(lap * np.sqrt(p[:, None] * p) + np.diag((w * p / 64) ** 2))
    weights = (y.T @ (1 / np.sqrt(p))) ** 2 / sum(1 / p)
    return 2 * np.arcsin(np.sqrt(vals) / 2), weights


if __name__ == "__main__":
    for w in (16, 32):
        for site in run.SITES:
            print(w, site, *response(w, site))
