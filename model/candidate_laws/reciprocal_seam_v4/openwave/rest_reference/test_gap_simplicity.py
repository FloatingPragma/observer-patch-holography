"""Enclose all simple lines of the two- and six-site guide using residual disks."""

from itertools import combinations
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import gap_current as c


def cell(energy, n):
    # Cell sites 1..n. In layer A only the wrap hop gets the factor sigma.
    g = arb.pi() / 4
    turns = []
    for first in (1, 0):
        h = acb_mat(n, n)
        for j in range(n):
            h[j, j] = arb(energy[j + 1]) / 108 + g
        for j in range(first, n, 2):
            k = (j + 1) % n
            h[j, k] = h[k, j] = -g if k else -g * (-1) ** (n // 2)
        turns.append((h * acb(0, -1)).exp())
    return turns[1] * turns[0]


def certify(u, energy, n):
    # Float results are proposals only. Each falls inside its own residual disk.
    j = np.arange(-1, 7)
    rays = np.eye(n)[j % n] * (-1.0) ** ((j // n) * (n // 2))[:, None]
    eigen, vectors = np.linalg.eig(u[1 : n + 1] @ rays)
    exact = cell(energy, n)
    radius = arb(1) / 10**11
    centres = [acb(complex(z)) for z in eigen]
    for z, col in zip(centres, vectors.T, strict=True):
        v = acb_mat([[acb(complex(x))] for x in col])
        error = exact * v - v * z
        norm = sum(abs(v[i, 0]) ** 2 for i in range(n))
        assert norm > arb("0.99")
        assert sum(abs(error[i, 0]) ** 2 for i in range(n)) < radius**2 * norm

    pairs = list(combinations(range(n), 2))
    nearest = min(pairs, key=lambda ij: abs(np.angle(eigen[ij[0]] / eigen[ij[1]])))
    lengths = {(a, b): abs(centres[a] - centres[b]) for a, b in pairs}
    for pair, chord in lengths.items():
        assert chord - 2 * radius > arb("0.016")
        if pair != nearest:
            assert chord - 2 * radius > lengths[nearest] + 2 * radius
    # On the unit circle the gap is increasing in chord length.
    return [2 * ((lengths[nearest] + sign * 2 * radius) / 2).asin() for sign in (-1, 1)]


def test_nearest_simple_lines():
    data = json.loads(c.g.INPUT.read_text())
    records = json.loads(c.OUT.read_text())["profiles"]
    counts = {2: 0, 4: 0, 6: 0}
    with ctx.workprec(128):
        for src in data["sources"]:
            for row in src["settings"]:
                sector, ix = c.g.guide(src, row)
                energy = [sum(f * f for f in sector.fluxes[k]) for k in ix]
                n = next(k for k in counts if energy[k:] == energy[:-k])
                counts[n] += 1
                held = records[f"{row['pattern']}_{row['f']}"]
                assert n == held["period"]
                if n == 4:
                    # The analytic crossing argument needs exactly opposite detunings.
                    assert energy[0] == energy[2]
                    assert energy[1] + energy[3] == 2 * energy[0]
                    assert abs(energy[1] - energy[0]) in (3, 9)
                    continue
                lo, hi = certify(c.g.step(sector, ix), energy, n)
                gap = arb(held["gap"])
                assert lo > gap - arb("1e-10") and hi < gap + arb("1e-10")
    assert counts == {2: 36, 4: 36, 6: 36}
