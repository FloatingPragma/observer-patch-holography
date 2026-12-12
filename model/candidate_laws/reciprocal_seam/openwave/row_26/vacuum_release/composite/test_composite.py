"""Exhaust the one-swap images and check the measured second derivative."""

from collections import defaultdict
from fractions import Fraction

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.measure import (
    ETA,
    HERE,
    Survey,
    develop,
    geometry,
    json,
    response,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.sample import (
    spoke,
)


def apply(g, word, field):
    # Four distinct stocks in order lower, colour 1, colour 2, colour 3.
    charges = (-3, 1, 1, 1)
    diagonal = 0
    bonds = {tuple(sorted((i, int(j)))) for i in word for j in g[i]}
    for a, b in bonds:
        diagonal += 0.5 + 8 * ((a in word) != (b in word))
        before = charges[word.index(a)] if a in word else 0
        after = charges[word.index(b)] if b in word else 0
        moved = tuple(b if j == a else a if j == b else j for j in word)
        updated = field.copy()
        updated[a, b] = updated.get((a, b), 0) + after - before
        yield moved, updated, -0.5
    yield word, field, diagonal


def verify(g, y, row, delta):
    j = row["owner"]
    bare = (j, *sorted(map(int, g[j])))
    start = {tuple(sorted((j, b))): int(j > b) - int(j < b) for b in bare[1:]}
    launches = [(bare, start)]
    allowed = {
        w[1:]: (w, x) for w, x, h in apply(g, bare, start) if w[0] == j and h < 0
    }
    for a, b in spoke(g, j):
        launches.append(allowed[tuple(b if i == a else i for i in bare[1:])])
    assert len(launches) == 7
    reports = defaultdict(list)
    for i, (word, field) in enumerate(launches):
        net = defaultdict(int)
        for (a, b), f in field.items():
            net[a] += f
            net[b] -= f
        assert [net[w] for w in word] == [-3, 1, 1, 1] and sum(
            map(abs, net.values())
        ) == 6
        for final, flux, h in apply(g, word, field):
            reports[final].append((i, h, {k: v for k, v in flux.items() if v}))
    x = np.array([np.mean(y[list(w)]) for w, _ in launches])
    # Off-diagonal coefficient of the signed response for each pair
    # of launch words. Every output, including disconnected, is retained.
    C = np.zeros((7, 7))
    for final, histories in reports.items():
        assert all(h[2] == histories[0][2] for h in histories)
        X = np.mean(y[list(final)])
        for i, a, _ in histories:
            for k, b, _ in histories:
                C[i, k] += a * b * (x[i] + x[k] - 2 * X)
    # Independent of the unknown overlap of exits at distinct tips.
    assert (
        np.max(abs(C[1:, 1:][~np.kron(np.eye(3), np.ones((2, 2))).astype(bool)]))
        < 1e-11
    )
    for local in [True, False]:
        pred = response(row, local, delta)
        K = np.zeros_like(C)
        if not local:
            K[0, 1:] = K[1:, 0] = row["single"]
            for z, c in enumerate(row["corner"]):
                K[2 * z + 1, 2 * z + 2] = K[2 * z + 2, 2 * z + 1] = c
        for sign, key in [(1, "inward"), (-1, "reversed_inward")]:
            amps = np.r_[1, np.full(6, sign * ETA)]
            amps /= np.linalg.norm(amps)
            actual = amps @ (C * np.exp(-K / 72)) @ amps
            assert abs(actual - pred[key]) < 1e-11


def test_history_pairs():
    s = Survey(4)
    pos, y = develop(s)
    samples = json.loads((HERE / "samples.json").read_text())["samples"]
    for face, rows in samples.items():
        if face == "0":
            continue
        assert len(rows) == 6
        for row in rows:
            verify(s.g, y, row, geometry(s, row["owner"], pos))


def test_source_gap():
    eta = Fraction(1, 33)
    z = 1 + 6 * eta**2
    assert 12 * eta / z == Fraction(132, 365)
    data = json.loads((HERE / "readings.json").read_text())
    for f in ["43", "21"]:
        row = data["faces"][f]
        assert row["min_hops"] >= 9
        assert row["swaps"]["inward"] == 0
        assert row["minimum"]["inward"] < 0 < row["minimum"]["reversed_inward"]
        assert abs(row["swaps"]["radial_mobility"] - eta / (16 * z)) < 1e-12
        assert abs(row["swaps"]["phase_gap"] - 12 * eta / z) < 1e-10


def test_smooth_kernel():
    """All shifted seams on the smooth cone, before taking derivatives."""
    from scipy.special import roots_legendre
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.boundary import (
        G,
    )

    R = 120.0
    theta = np.arange(6) * np.pi / 3 + np.pi / 6
    corners = np.stack((np.cos(theta), np.sin(theta)), axis=1) / np.sqrt(3)
    # Put each centre on one vertex. Three children point outward
    # along that vertex and rotations of it through 120 degrees.
    x = np.array([0, R]) + corners
    tips = np.array([corners[(j + np.arange(3) * 2) % 6] for j in range(6)])
    face = x[:, None, :] + 2 * tips
    y = np.stack(
        (
            face,
            face - 1.5 * tips + 0.5 * np.sqrt(3) * tips[..., ::-1] * [-1, 1],
            face - 1.5 * tips - 0.5 * np.sqrt(3) * tips[..., ::-1] * [-1, 1],
        ),
        axis=-2,
    )
    r = np.linalg.norm(y, axis=-1)
    phi = np.arctan2(y[..., 1], y[..., 0])
    p = 6 / 5
    t, w = roots_legendre(220)
    angles = p * (np.pi + phi[..., None] - phi[..., None, :])
    K = 0
    for z, weight in zip((t + 1) * 40, w, strict=True):
        A = -p * np.sin(angles) / (np.cosh(p * z) - np.cos(angles)) / (2 * np.pi)
        H = np.sqrt(
            r[..., None] ** 2
            + r[..., None, :] ** 2
            + 2 * r[..., None] * r[..., None, :] * np.cosh(z)
        )
        K = K - G * 40 * weight * (A + A.swapaxes(-1, -2)) * H
    D = np.array([[1, -1, 0], [1, 0, -1], [2, -1, -1]])
    norms = np.diagonal(D @ K @ D.T, axis1=-2, axis2=-1) + 0.1812894131 * np.array(
        [1, 1, 3]
    )
    delta = (y[:, :, 0:1, :] + y[:, :, 1:, :]) - 2 * (x[:, None, :] + tips)[
        :, :, None, :
    ]
    results = [
        response(
            dict(single=cost[:, :2].ravel(), corner=cost[:, 2], resistance=[0] * 6),
            False,
            d.reshape(6, 2),
        )
        for cost, d in zip(norms, delta, strict=True)
    ]
    target = json.loads((HERE / "readings.json").read_text())["minimum_asymptotic"]
    for key in ["single", "corner"]:
        actual = R * R * np.mean([v[key] for v in results])
        assert abs(actual / target[key] - 1) < 0.001
