"""Two-pitch interference of free charged pairs on a supplied repeated guide."""

from functools import cache
import json
from math import pi, sin, cos, hypot
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import eigs

from . import spatial_gap as sg

OUT = Path(__file__).with_suffix(".json")
G = pi / 4
R = 96
CENTRE = 106
Z = np.array([1, 1j, -1, -1j])
OFFSETS = np.r_[-R:0, 1 : R + 1]


def source(field):
    packet = json.loads(sg.INPUT.read_bytes())
    assert packet["packet_sha256"] == sg.SOURCE and packet["manifest"] == sg.PIN
    src = next(row for row in packet["sources"] if row["entry"] == 1235)
    setting = next(
        x for x in src["settings"] if x["pattern"] == "uniform" and x["f"] == field
    )
    sector, order = sg.guide(src, setting)
    sites = src["path"][-8:]
    links = [sector.edges.index(edge) for edge in zip(sites, sites[1:])]
    assert [sector.fluxes[order[0]][j] for j in links] == [field, -3 - field] * 3 + [
        field
    ]
    return sites, sector, order[0]


def gates(f):
    b = (2 * f + 3) / 72
    om = hypot(G, b)
    h = cos(om) + 1j * b * sin(om) / om
    t = 1j * G * sin(om) / om
    return np.exp(-1j * (G + b)) * np.array([[h, t], [t, h.conjugate()]]), np.exp(
        -1j * G
    ) * np.array([[cos(G), 1j * sin(G)], [1j * sin(G), cos(G)]])


@cache
def lines(f, q):
    K = pi + q
    a, b = gates(f)
    basis = {
        (x, x + j): n
        for n, (x, j) in enumerate(
            (x, j) for x in (0, 1) for j in range(-R, R + 1) if j
        )
    }

    def outputs(x, y, parity):
        xx = x + 1 - 2 * ((x - parity) % 2)
        yy = y + 1 - 2 * ((y - parity) % 2)
        for i in (x, xx):
            for h in (y, yy):
                if i != h:
                    yield i, h, a[i % 2, x % 2] * (b[h % 2, y % 2] if xx != y else 1)

    mat = np.zeros((4 * R, 4 * R), complex)

    for (x, y), n in basis.items():
        for i, h, u in outputs(x, y, 0):
            for j, k, v in outputs(i, h, 1):
                idx = (j % 2, k - 2 * (j // 2))
                if idx in basis:
                    mat[basis[idx], n] += u * v * np.exp(-1j * K * (j // 2))
    centre = np.exp(-1j * (0.925 + (2 * f + 3) / 36))
    z, V = eigs(csc_matrix(mat), k=2, sigma=centre, v0=np.ones(len(mat)))
    off = -np.angle(z * np.exp(1j * (2 * f + 3) / 36))
    ix = np.flatnonzero((abs(off) < 0.98) & (abs(z) > 1 - 1e-8))
    ix = ix[np.argsort(off[ix])]
    assert len(ix) == 2
    V = V[:, ix]
    V *= np.exp(-1j * np.angle(V[R]))
    return off[ix], V


def turn(v, field, parity):
    """Update finite arrays indexed by lower then upper. Both arms evolve freely."""
    lower, upper = gates(field)
    n = len(v)
    e, o = np.arange(parity, n - 1, 2), np.arange(parity + 1, n, 2)
    if parity:
        e, o = o, e
        v[-1] *= np.exp(-1j * (2 * field + 3) / 36)  # lower waits at odd right end
    shared = (v[e, o], v[o, e])

    def mix(a, b, gate):
        return gate[0, 0] * a + gate[0, 1] * b, gate[1, 0] * a + gate[1, 1] * b

    v[:, e], v[:, o] = mix(v[:, e], v[:, o], upper)
    v[e], v[o] = mix(v[e], v[o], lower)
    v[e, o], v[o, e] = mix(*shared, lower)
    v[np.diag_indices(n)] = 0


def ports(f, q, branch):
    # The two columns are launch arms, never monitored en route.
    v = np.zeros((CENTRE * 2, CENTRE * 2, 2), complex)
    for col, k in enumerate((0, q)):
        ray = lines(f, k)[1][:, branch].reshape(2, -1)
        for x in range(-4, 6):
            v[CENTRE + x, CENTRE + x + OFFSETS, col] = (
                np.exp(1j * (pi + k) * (x // 2)) * ray[x % 2] / np.sqrt(5)
            )

    def intensity(rows):
        return (abs(rows[..., 0, None] + Z * rows[..., 1, None]) ** 2).sum(axis=(0, 1))

    norms = intensity(v)
    neighbour = intensity(v[CENTRE + 2 : CENTRE + 4]) / norms
    rates = []
    for n in range(3):
        if n:
            for parity in (0, 1):
                turn(v, f, parity)
        rates.append(intensity(v[CENTRE : CENTRE + 2]) / norms)
    a, b, _ = [Z.conj() @ (norms * p) / 4 for p in rates]
    held = (0.4 + 2 * (Z * b * b / a).real) / norms
    angle = np.angle(b / a)
    return dict(
        norms=norms.tolist(),
        rates=np.array(rates).tolist(),
        neighbour=neighbour.tolist(),
        held=held.tolist(),
        angle=angle,
    )


def report():
    panels = []
    for f in (-1, 0):
        sites, _, _ = source(f)
        for q in (0.03, 0.06, -0.03, -0.06):
            raw = [ports(f, q, j) for j in range(2)]
            panels.append(
                dict(field=f, q=q, x=raw[0]["angle"], y=-raw[1]["angle"], ports=raw)
            )
    return dict(manifest=sg.PIN, sites=sites, div=1, panels=panels)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
