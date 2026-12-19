"""Check the supplied filling through integrals, traces and orientation changes."""

from itertools import combinations
from types import SimpleNamespace

import numpy as np
from scipy.spatial import ConvexHull

from ...unison_loom import balance
from ..rest import one
from . import ball, certificate


def local(x, signs):
    # Interpolate a + b × x by circulation on all six edges. Retain only
    # the three outward radial coefficients and set shell tangents to zero.
    a, b = x[np.array(list(combinations(range(4), 2)))].transpose(1, 0, 2)
    circulation = np.column_stack((b - a, np.cross(a, b)))
    fields = np.linalg.solve(circulation, np.eye(6)[:, :3])
    offset, spin = fields[:3].T, fields[3:].T

    # Interpolate a + s x by integrated outward flux on all four faces.
    opposite = x[np.array([[j for j in range(4) if j != i] for i in range(4)])]
    a, b, c = opposite.transpose(1, 0, 2)
    normal = np.cross(b - a, c - a) / 2
    normal *= np.sign(np.sum((a - x) * normal, axis=1, keepdims=True))
    moments = np.sum(a * normal, axis=1)
    V = moments.sum() / 3
    flux = np.column_stack((normal, moments))
    basis = np.linalg.solve(flux, np.vstack([np.zeros(3), np.diag(signs)])).T

    # The exact curls are constants. Compare their full traces and check
    # the fourth (shell) flux as well as the internal ones.
    curl = 2 * spin
    trace = normal @ curl.T
    np.testing.assert_allclose(trace[0], 0, atol=1e-13)
    incidence = trace[1:] * signs[:, None]
    np.testing.assert_allclose(3 * V * basis[:, 3], signs, atol=1e-13)

    # Four interior samples integrate polynomials of degree two exactly.
    lo = (1 - 1 / np.sqrt(5)) / 4
    points = (lo + np.eye(4) / np.sqrt(5)) @ x
    edge = offset + np.cross(spin, points[:, None, :])
    side = basis[:, :3] + basis[:, 3:] * points[:, None, :]
    for v in side:
        np.testing.assert_allclose(incidence.T @ v, curl, atol=1e-12)

    def integral(t):
        return V * (t @ t.transpose(0, 2, 1)).mean(axis=0)

    return integral(edge), integral(side), incidence


def test_interpolation_and_quadrature():
    info = one.load(one.KEY, 79)[0]
    M1, M2, C, signs, volume = ball.fan(info)
    xyz = ball.chart(info["faces"]).xyz
    np.testing.assert_allclose(ConvexHull(xyz).volume, volume, atol=1e-13)
    D = balance.design(info)[0]
    np.testing.assert_array_equal(C, balance.loops(info, D) * signs)
    np.testing.assert_array_equal(D @ C, 0)
    assert np.linalg.matrix_rank(C) == 41 and np.linalg.matrix_rank(D) == 79
    np.testing.assert_array_equal(C @ np.ones(42), 0)
    first = np.zeros_like(M1)
    second = np.zeros_like(M2)
    faces = np.array(info["faces"])
    edges = sorted({tuple(sorted(e)) for f in faces for e in combinations(f, 2)})
    for h, f in enumerate(faces):
        sides = [edges.index(tuple(sorted(np.delete(f, i)))) for i in range(3)]
        x = np.vstack([np.zeros(3), xyz[f]])
        a, b, c = local(x, D[h, sides])
        np.testing.assert_allclose(C[np.ix_(sides, f)], c, atol=1e-13)
        first[np.ix_(f, f)] += a
        second[np.ix_(sides, sides)] += b
    for independent, actual in ((first, M1), (second, M2)):
        np.testing.assert_allclose(independent, actual, atol=1e-13, rtol=1e-12)
        np.testing.assert_allclose(actual, actual.T, atol=1e-13)
        assert np.linalg.eigvalsh(actual).min() > 0


def test_mirror_frame(monkeypatch):
    info = one.load(one.KEY, 0)[0]
    baseline = ball.fan(info)
    xyz = ball.chart(info["faces"]).xyz
    monkeypatch.setattr(ball, "chart", lambda _: SimpleNamespace(xyz=-xyz))
    mirror = ball.fan(info)
    for before, after, parity in zip(baseline, mirror, (1, 1, -1, -1, 1), strict=True):
        np.testing.assert_allclose(after, parity * before, atol=1e-12)


def test_rational_bounds():
    chord, quotient = certificate.verify()
    scale = certificate.SCALE
    assert chord.lo * 1000 > 324 * scale
    assert quotient.lo > 39 * scale
    assert chord.lo**2 * quotient.lo > 4 * scale**3
    info = one.load(one.KEY, 79)[0]
    M1, M2, C, _, _ = ball.fan(info)
    v = np.array(certificate.WITNESS)
    curl = C @ v
    trial = (curl @ M2 @ curl) / (v @ M1 @ v)
    positions = ball.chart(info["faces"]).xyz[info["faces"]].mean(1)
    length = np.linalg.norm(positions[:, None] - positions[info["neighbors"]], axis=2)
    for measured, bound in [(length.min(), chord), (trial, quotient)]:
        assert bound.lo <= bound.hi
        np.testing.assert_allclose(measured, bound.lo / scale, rtol=1e-12)
