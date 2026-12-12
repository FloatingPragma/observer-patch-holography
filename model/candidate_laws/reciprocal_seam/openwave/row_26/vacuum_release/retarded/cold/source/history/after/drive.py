"""The two-sign discriminator on the driven source, with and without a charge report."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history import (
    monitor as a,
)

m, k = a.m, a.k
mesh = m.mesh
S, T, C = (0, 1), (1, 8), (2, 3)
H = a.binary(1 / 4)
HERE = Path(__file__).resolve().parent
Z = np.sqrt(3) / np.pi


def swap(w, edge):
    i, j = edge
    gate = k.swap_term(w[i], w[j])
    v = list(w)
    v[i], v[j] = gate.left, gate.right
    return tuple(v), gate.flux


def paths():
    """All words of both three-cycles against every single-contact departure."""
    words, _ = m.price.component()
    sites, edges, _ = k.inventory()
    assert len(edges) == 37 and len(words) == 90
    assert [sites[j] for j in (0, 1, 8, 2, 3)] == [
        (2, -1),
        (1, 1),
        (-1, 2),
        (2, 2),
        (1, 4),
    ]

    def price(w):
        return m.price.price(m.price.charges(w))

    end = defaultdict(list)
    for v in words:
        for b, c in [(S, T), (T, S)]:
            u, i = swap(v, b)
            x, j = swap(u, c)
            end[x].append((v, (i, j) if b == S else (j, i)))
    counts = Counter()
    for w in words:
        for edge in edges:
            x, u = swap(w, edge)
            for v, (i, j) in end[x]:
                if u == 0:
                    # All opening prices agree, so these overlaps are real.
                    assert price(x) == price(v)
                    continue
                assert abs(u) == 4 and edge in (S, T, C)
                gap = float((price(x) - price(v)).subs(m.price.Z, Z))
                keep = (x[1] == k.r.LOWER) == (v[1] == k.r.LOWER)
                counts[edge, u, i, j, m.band.label(w), m.band.label(v), gap, keep] += 1
    assert len(counts) == 7 and set(counts.values()) == {30}
    return sorted(counts)


def kernels(G, steps):
    """Plane transverse covariance and commutator for S,S and C,S."""
    xy = np.array([[0, 0], [0, 1]])
    f, _, (D, Y) = mesh.propagate(G, xy, steps, single=True)
    n = np.arange(steps + 1)
    # Add back the transverse projector in mesh's causal pilot.
    transverse = Y[:, :, 0, 0] + n[:, None] * np.array([1 / 3, Z - 0.5]) / 108
    d, c = (D[:, :, 0, 0] - 1j * transverse).T
    np.testing.assert_allclose(d[0], -np.log(f) / 8, atol=1e-14)
    return d, c


def slopes(rows, d, c):
    """Coefficient of each uniform opening pair in the standard-sector slope."""
    n = np.arange(len(d))
    L = d[0].real
    table = np.zeros((2, len(n), 3, 3))
    for e, u, i, j, x, y, gap, keep in rows:
        if e == C:
            assert j == 0
            uv = u * i * c
        else:
            uv = u * (i + j / 2 if e == S else i / 2 + j) * d
        overlap = np.exp(-(u * u + i * i + j * j + i * j) * L / 2 + uv - 1j * n * gap)
        table[0, :, x, y] += overlap.imag / 3
        if keep:
            table[1, :, x, y] += overlap.imag / 3
    return table


def choices(f):
    h = np.array([[17, -f / 2, 0], [-f / 2, 16, -f / 2], [0, -f / 2, 17]])
    s = np.sqrt(1 + 2 * f**2)
    v = np.linalg.eigh(h)[1]
    r, p = (s - 1) / (s + 1), (1 + 1 / s) / 2
    settings = dict(
        high_minus_same_address=[-r, r - 1, 1],
        high_minus_low=[-1, 0, 1],
        matched_minus_middle=[1 - p, -1, p],
        half_minus_middle=[0.5, -1, 0.5],
    )
    return {key: (v * mix) @ v.T for key, mix in settings.items()}


def runs(rows, grid):
    d, c = kernels(grid, 392)
    factors = slopes(rows, d, c)
    f = np.exp(-8 * d[0].real)
    n = np.arange(len(d))
    J = f**4 * np.exp(24 * d - 2j * n / 81)
    windows = {"impulse_1": (n == 1).astype(float)}
    windows.update({str(t): mesh.window((t - n) * mesh.C / 64) for t in (334, 392)})
    answers = {}
    for name, w in windows.items():
        slope = np.einsum("n,anij->aij", w, factors)
        g = -2 * H / (3 * f) * (w @ J.imag)
        pairs = {}
        for key, rho in choices(f).items():
            delta = -2 * f * rho[2, 1]
            bare, marked = np.einsum("aij,ij->a", slope, rho)
            m.band.close(4 * H * marked, g * delta)
            pairs[key] = dict(
                D=delta,
                ordinary=4 * H * bare,
                charge_read=4 * H * marked,
                charge_read_prefix=np.log(2) * marked,
            )
        answers[name] = dict(gain=g, contrasts=pairs)
    return dict(F=f, windows=answers)


def bounds():
    """Explicit plane bounds in NOTE.md, with loose rounding outwards in the text."""
    p = np.pi
    M = p * np.sqrt(2) / (216 * np.sqrt(3))
    A = (
        (4 ** (-1 / 3) * (1.5 * p) / (6 * np.sqrt(3) * (18 * p) ** (4 / 3))) ** (3 / 4)
        * 16
        / 3
    )
    x = 24 * M
    remainder = 2 * p * A**4 * 24**4 * np.exp(x) / 24
    y = 0.5 / np.tan(1 / 81)
    lo = np.exp(-x) * (y - x**3 * np.tan(1 / 81) / 12 - remainder)
    return dict(
        M=M,
        norm=A,
        tail=remainder,
        lower=2 * H * lo / 3,
        upper=2 * H * (y + remainder) / 3,
    )


def data():
    rows = paths()
    _, _, coarse, fine = mesh.grids(1024)
    return dict(
        paths=rows, coarse=runs(rows, coarse), fine=runs(rows, fine), limit=bounds()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        m.ruler.check(
            json.loads(json.dumps(result)),
            json.loads((HERE / "readings.json").read_bytes()),
        )
        print("Verified all-contact history slopes and adiabatic gain bounds.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
