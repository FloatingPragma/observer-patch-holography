"""Discrete causal dipole response, including the second Floquet contour."""

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.special import kv, roots_legendre

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous import (
    response as lines,
)

HERE = Path(__file__).parent
U = lines.g.U
C = lines.g.C
H = 1 / 3
KAPPA = 18
Q = 4
GAMMA = 1.5
AREA = np.sqrt(3) / 2
X = (lines.S + 1) / 2
A = (1 - 1 / lines.S) / 2
GAIN = Q**2 * H / KAPPA
SCALE = AREA / (2 * np.pi * GAMMA)
DIRECTIONS = U @ lines.g.B


def footprint():
    """Dual edge endpoints of the mid and high transitions, divided by q."""
    points = []
    pairs = np.zeros((6, 2, 4))
    for i, e in enumerate(U):
        offset = U[(i + 1) % 6]
        points.append([[0, 0], e, offset, offset + e])
        pairs[i, 0] = np.array([1, -1, 1, -1]) * np.sqrt(A) / 2
        pairs[i, 1] = np.array([1, -1, -1, 1]) * np.sqrt(A * (1 - A)) / 2
    return np.array(points), pairs


@lru_cache(None)
def sites(R):
    coords, q = footprint()
    offsets = coords[None, :, None, :, :] - coords[:, None, :, None, :] + [0, R]
    pts, order = np.unique(offsets.reshape(-1, 2), axis=0, return_inverse=True)
    return pts, order.reshape(6, 6, 4, 4), q


@lru_cache(None)
def mesh(n, R):
    assert n % 2 == 0 and 5 <= R < n / 2 - 4
    pts, lookup, q = sites(R)
    k = np.arange(n // 2 + 1)
    u = 2 * np.pi * k / n
    # Partial Fourier transform parallel to the first lattice coordinate.
    phase = np.cos(u[:, None] * (pts[None, :, 0] + pts[None, :, 1] / 2)) * 2 / n
    phase[[0, -1]] /= 2
    mult = 1 - 2 * (k % 2)
    ys, inverse = np.unique(pts[:, 1], return_inverse=True)
    return u, mult, ys[None, :], inverse, phase, lookup, q


def kernel(n, R, s):
    """Electric impulse Laplace sum, s=2(±cosh ξ−1). Both real contours."""
    u, mult, j, back, phase, lookup, q = mesh(n, R)
    a = s / H**2 + 4 + 4 * np.sin(u / 2) ** 2
    b = 4 * np.cos(u / 2)
    if s <= -4:
        # Fourier–Green kernel beyond the upper edge of the mode band.
        z = np.arccosh(-a / b)[:, None]
        d = np.sqrt(a * a - b * b)[:, None]
        parity = mult[:, None]
        table = (
            -((-1.0) ** j)
            * (np.exp(-j * z) + parity * np.exp(-(n - j) * z))
            / (d * (1 - parity * np.exp(-n * z)))
        )
        G = np.einsum("ki,ki->i", phase, table[:, back])
        return -np.einsum("abij,ati,buj->abtu", G[lookup], q, q)
    assert s >= 0
    d = np.sqrt((s / H**2 + 8 * np.sin(u / 4) ** 2 + 4 * np.sin(u / 2) ** 2) * (a + b))
    t = np.arccosh(1 + (s / H**2 + 8 * np.sin(u / 4) ** 2 + 4 * np.sin(u / 2) ** 2) / b)
    t[0] = 2 * np.arcsinh(np.sqrt(s / 8) / H)
    d[0] = np.sqrt((s / H**2) * (s / H**2 + 8))
    # Separate the zero wavenumber. A common constant cancels between endpoints.
    z = t[1:, None]
    parity = mult[1:, None]
    table = np.empty((len(u), j.shape[1]))
    table[1:] = (np.exp(-j * z) + parity * np.exp(-(n - j) * z)) / (
        d[1:, None] * (1 - parity * np.exp(-n * z))
    )
    if s:
        table[0] = (
            np.expm1(-j * t[0])
            * np.expm1(-(n - j) * t[0])
            / (d[0] * np.expm1(-n * t[0]))
        )
    else:
        table[0] = -j * (n - j) / (4 * n)
    G = np.einsum("ki,ki->i", phase, table[:, back])
    return -np.einsum("abij,ati,buj->abtu", G[lookup], q, q)


def continuum(u):
    """Leading continuum tensor at separation along U[1], without SCALE/R²."""
    nr = DIRECTIONS @ DIRECTIONS[1]
    tang = 1 if u == 0 else u * kv(1, u)
    radial = 0 if u == 0 else u * u * kv(0, u)
    return np.outer(nr, nr) * (radial + 2 * tang) - (DIRECTIONS @ DIRECTIONS.T) * tang


def sample(n, R, order):
    # Scale out C/R and SCALE/R². Split to resolve both the material and field lines.
    x, w = roots_legendre(order)
    edges = [0, 0.04, 0.15, 0.7, 3, 10, 30]
    u = np.concatenate([(x + 1) * (b - a) / 2 + a for a, b in zip(edges, edges[1:])])
    wt = np.concatenate([w * (b - a) / 2 for a, b in zip(edges, edges[1:])])
    xi = u * C / R
    s = 4 * np.sinh(xi / 2) ** 2
    ker = np.array([kernel(n, R, k) for k in s]) * R**2 / SCALE
    # Use ξ itself, not u=ξR/c for the second contour.
    edge = -4 * np.cosh(u / 2) ** 2
    neg = np.array([kernel(n, R, k) for k in edge])
    point = np.array([continuum(k) for k in u])
    static = kernel(n, R, 0) * R**2 / SCALE
    table = []
    for z in (0.08, 1.0, 6.0, X * 0.02 * R / C):
        gap = z * C / R
        lineshape = gap * np.array([1, lines.S / X])
        weights = 2 * np.sin(lineshape) / (s[:, None] + 4 * np.sin(lineshape / 2) ** 2)
        free = (2 * gap / (gap**2 + xi**2)) ** 2
        factor = (GAIN * SCALE / R**2) ** 2 * C / (2 * np.pi * R)
        terms = factor * np.einsum("iabtu,it,iu,i->abtu", ker**2, weights, weights, wt)
        off = 2 * np.sin(lineshape) / (edge[:, None] + 4 * np.sin(lineshape / 2) ** 2)
        correction = (GAIN**2 / (2 * np.pi)) * np.einsum(
            "iabtu,it,iu,i->abtu", neg**2, off, off, wt
        )
        terms -= correction
        lead = factor * A**2 * np.einsum("iab,i,i->ab", point**2, free, wt)
        strength = terms.sum(axis=(2, 3))
        near = (GAIN * A * SCALE / R**2) ** 2 / (4 * gap)
        # Uniform six-direction averages at both ends.
        far = factor * A**2 * (2 / gap) ** 2 * (171 * np.pi**2 / 2048)
        table.append(
            dict(
                z=z,
                gap=gap,
                strength=strength.mean(),
                continuum=lead.mean(),
                ratio=strength.mean() / lead.mean(),
                zone_fraction=correction.sum() / terms.sum(),
                near=lead.mean() / near,
                far=lead.mean() / far,
                even_fraction=1 - terms[:, :, 0, 0].mean() / strength.mean(),
                parallel=strength[1, 1],
                oblique=strength[0, 2],
            )
        )
    return dict(R=R, static=static[:, :, 0, 0].tolist(), readings=table)


def run():
    data = [sample(2048, r, 20) for r in [8, 16, 32, 64]]
    for small, large in zip(data, data[1:]):
        a, b = (x["readings"][-1]["strength"] for x in (small, large))
        small.update(
            fixed_g_power=np.log2(a / b), fixed_g_inward_secant=(a - b) / small["R"]
        )
    return data


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    out = HERE / "readings.json"
    data = run()
    if arg.parse_args().verify:
        for row, ref in zip(data, json.loads(out.read_text()), strict=True):
            for x in row.keys() - {"readings"}:
                np.testing.assert_allclose(
                    row[x], ref[x], rtol=1e-7, atol=1e-10 if x == "static" else 1e-25
                )
            for a, b in zip(row["readings"], ref["readings"], strict=True):
                for x in a:
                    np.testing.assert_allclose(a[x], b[x], rtol=1e-7, atol=1e-25)
    else:
        out.write_text(json.dumps(data, indent=2) + "\n")
