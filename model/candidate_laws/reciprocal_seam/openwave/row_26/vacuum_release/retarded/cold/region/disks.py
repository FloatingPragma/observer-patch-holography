"""Joint magnetic reports. First entropy variations at nested face disks."""

from pathlib import Path
import argparse
import json
import numpy as np
from scipy.fft import irfft2
from scipy.linalg import cholesky, solve_triangular
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    C,
    U,
    window,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.ruler import (
    check,
)

HERE = Path(__file__).resolve().parent
R = 55
WAITS = (334, 392)
Q = 4
OFFSETS = np.array([[0, 0], U[1]])


def grid(size):
    w = np.pi * np.arange(size) / size
    a, b = w[:, None], w[: size // 2 + 1][None]
    lam = 4 * (np.sin(a) ** 2 + np.sin(b) ** 2 + np.sin(a - b) ** 2)
    lam[0, 0] = 1
    g = 1 / (36 * np.sqrt(lam * (1 - lam / 36)))
    g[0, 0] = 0
    return irfft2(lam * g), irfft2(g)


def rings(radius):
    rows = sorted(
        (u * u + u * v + v * v, u, v)
        for u in range(1, radius + 1)
        for v in range(radius)
        if u * u + u * v + v * v <= radius * radius
    )
    r, p, q = np.asarray(rows).T
    rotated = []
    for _ in range(6):
        rotated.append(np.array([p, q]).T)
        p, q = -q, p + q
    return r, np.array(rotated)


def arms(g, xy, steps):
    reach = steps + int(np.max(abs(xy))) + 3
    assert 2 * reach + 1 < len(g)
    labels = np.arange(-reach, reach + 1)
    first = g[np.ix_(labels, labels)]
    first -= g[np.ix_(labels - 1, labels)]

    def step(t):
        return (
            t[:-2, 1:-1]
            + t[2:, 1:-1]
            + t[1:-1, :-2]
            + t[1:-1, 2:]
            + t[:-2, 2:]
            + t[2:, :-2]
            - 6 * t[1:-1, 1:-1]
        ) / 9

    def read(t):
        p = xy + len(t) // 2
        return t[p[..., 0], p[..., 1]]

    a = first
    b = first[1:-1, 1:-1] + step(first) / 2
    c = np.zeros_like(a)
    d = np.zeros_like(b)
    d[reach - 1, reach - 1] = 1 / 108
    d[reach, reach - 1] = -1 / 108
    out = np.empty((2, *xy.shape[:-1], steps + 1))
    out[0, ..., 0], out[1, ..., 0] = read(a), 0.0
    for n in range(1, steps + 1):
        out[0, ..., n] = read(b)
        out[1, ..., n] = read(d)
        if n < steps:
            a, b = b, 2 * b[1:-1, 1:-1] - a[2:-2, 2:-2] + step(b)
            c, d = d, 2 * d[1:-1, 1:-1] - c[2:-2, 2:-2] + step(d)
    return out


def block(blank, rays, m):
    centre = int(m == 0)
    k = rays.shape[1] + centre
    dtype = float if m in (0, 3) else complex
    phases = np.exp(-2j * np.pi * m * np.arange(6) / 6)
    if dtype is float:
        phases = phases.real.round()
    V = np.zeros((k, k), dtype=dtype, order="F")
    x, y = rays[0].T
    if centre:
        V[0, 0] = blank[0, 0]
        V[0, 1:] = V[1:, 0] = np.sqrt(6) * blank[x, y]
    for phase, points in zip(phases, rays, strict=True):
        u, v = points.T
        V[centre:, centre:] += phase * blank[u[:, None] - x, v[:, None] - y]
    return V, phases / np.sqrt(6)


def read(size, radius=R, waits=WAITS, band=32):
    blank, g = grid(size)
    r, rays = rings(radius)
    steps = max(waits)
    cap = np.searchsorted(r, np.arange(radius + 1) ** 2, side="right")
    # Six rotated copies have identical scalar derivatives on these disks.
    positions = np.vstack([np.zeros((1, 2), dtype=int), rays.reshape(-1, 2)])
    values = arms(g, positions[None] - OFFSETS[:, None], steps)
    weights = window((np.array(waits)[:, None] - np.arange(steps + 1)) * C / (2 * band))
    slots = np.zeros((len(waits), len(OFFSETS), len(r) + 1))
    for m in range(4):
        V, phase = block(blank, rays, m)
        chol = cholesky(V, lower=True, overwrite_a=True)
        del V
        for h in range(len(OFFSETS)):
            coords = []
            for a in values[:, h]:
                f = np.einsum("i,ijk->jk", phase, a[1:].reshape(6, len(r), -1))
                if m == 0:
                    f = np.vstack([a[0], f])
                coords.append(solve_triangular(chol, f, lower=True))
            scale = (1 if m in (0, 3) else 2) * 2 * Q**2
            slots[:, h, int(m != 0) :] += scale * (
                weights @ (coords[0] * coords[1].conj()).real.T
            )
        del chol
    return 1 + 6 * cap, np.cumsum(slots, axis=2)[:, :, cap]


def projection(a, b, v):
    return (b * v[..., b] - a * v[..., a]) / (b * b - a * a)


def data():
    out = {}
    for size in (1024, 2048):
        counts, v = read(size)
        out[str(size)] = dict(
            counts=counts.tolist(),
            waits=list(WAITS),
            slopes=v.tolist(),
            projected={
                f"{a}-{b}": projection(a, b, v).tolist()
                for a, b in ((10, 20), (20, 40), (42, 48), (48, 55), (42, 55))
            },
        )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = data()
    if args.verify:
        check(result, json.loads((HERE / "disks.json").read_text()))
        print("Verified the nested flux entropies on both grids.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
