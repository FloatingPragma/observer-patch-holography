"""Direct signed-history, optical and finite-field tests."""

from collections import defaultdict
from fractions import Fraction
import json

import numpy as np
from scipy.special import roots_legendre
from scipy.sparse import coo_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.test_composite import (
    apply,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.field_release import (
    gap,
    motion,
    slope,
)


def test_source():
    # At the pentagon some outer sites are adjacent. Include the actual
    # chart, so even such bonds enter the test of all final words.
    s = motion.Survey(4)
    g = s.g
    bare = (0, *sorted(map(int, g[0])))
    root = (bare, {(0, v): -1 for v in bare[1:]})

    def unit(word, f):
        return word, tuple(sorted((e, c) for e, c in f.items() if c))

    def step(z):
        out = defaultdict(Fraction)
        for (word, f), a in z.items():
            for w, F, h in apply(g, word, dict(f)):
                out[unit(w, F)] += a * Fraction(h)
        return out

    initial = {unit(*root): Fraction(1)}
    first = step(initial)
    exits = {w: Fraction(1, 33) for w in first if w[0][0] == 0 and w not in initial}
    assert len(exits) == 6
    for x in [
        exits,
        {w: (1 if i < 3 else -1) * v for i, (w, v) in enumerate(exits.items())},
    ]:
        A = [initial, first, step(first)]
        B = [x, step(x), step(step(x))]
        K = defaultdict(Fraction)
        for i, j, mult in [(1, 1, -4), (2, 0, 2), (0, 2, 2)]:
            for (w, f), a in A[i].items():
                for (t, field), b in B[j].items():
                    if w == t:
                        assert field == f
                        K[w, f] += mult * a * b
        assert sum(K.values()) == 0
        for w in x:
            assert K[w] == Fraction(33, 2) * x[w]


def test_mesh_slope():
    result = slope.prediction()
    R = 100.0
    z, w = roots_legendre(152)
    # Direct angular kernel for M^{-1/2} on both faces of each bond.
    # x,y are ordinary plane coordinates of the endpoints.
    u = np.exp(2j * np.arange(3) * np.pi / 3) / np.sqrt(3)
    n = np.array([1, -1])[:, None, None]
    a = n * u[None, :, None]
    b = n * u[None, None, :]
    x = R + a - b / 2 + np.sqrt(3) * 1j * b / 2
    y = R + a - b / 2 - np.sqrt(3) * 1j * b / 2

    def H(x, y):
        p = 6 / 5
        angle = p * (np.pi + np.angle(x / y))
        out = 0
        for t, q in zip(40 * (1 + z), w, strict=True):
            weight = -p * np.sin(angle) / (np.cosh(p * t) - np.cos(angle)) / (2 * np.pi)
            out += (
                40
                * q
                * weight
                / np.sqrt(abs(x) ** 2 + abs(y) ** 2 + 2 * abs(x * y) * np.cosh(t))
            )
        return out

    cost = 3 * slope.G * (H(x, x) + H(y, y) - H(x, y) - H(y, x))
    d = -b.real * (1 - np.eye(3))
    total = np.sum(d * np.expm1(-cost / 648)) * result["visibility"] / 2
    actual = R**4 * total * np.sin(1 / 108) * motion.ETA / (4 * motion.Z)
    assert abs(actual / result["inward"] - 1) < 0.001


def test_certificate():
    assert gap.gap()["lower_bound"] > 0.000325
    data = json.loads((motion.HERE / "readings.json").read_text())
    for face, n in [("43", 4), ("21", 6)]:
        r = data["probes"][face]
        assert r["first_contact"] == n
        assert not any(r["high_minus_low"][:n])
        assert min(r["high_minus_low"][n:]) > 0
        assert r["equal_energy"][12] < -100 * r["high_minus_low"][12]


def test_exact_onset():
    # T_n times 45^(n-1) has integer entries, including pentagonal faces.
    s = motion.Survey(4)
    _, probes, k, z = motion.preparation(s)
    i, j, w = zip(*[(i, j, m) for j, q in enumerate(s.full.curl) for i, m in q.items()])
    C = coo_matrix(
        (np.array(w, dtype=np.int64), (i, j)),
        shape=(len(s.full.seams), len(s.full.areas)),
    ).tocsr()
    B = np.array([int(5 / x) for x in s.full.areas], dtype=np.int64)
    assert all(a * b == 5 for a, b in zip(s.full.areas, B, strict=True))
    path = np.zeros((len(s.full.seams), len(k)), dtype=np.int64)
    prev = path.copy()
    path[k, np.arange(len(k))] = z
    for n in range(1, 7):
        for i, (face, t, cross, diag) in enumerate(
            [("43", 4, 250, 243500), ("21", 6, 18750, 715200000)]
        ):
            if n > t:
                continue
            sl = slice(42 + 36 * i, 78 + 36 * i)
            X = path[k[sl], :6] * z[sl, None]
            hit = np.any(X != 0, axis=1)
            if n < t:
                assert not hit.any()
            else:
                assert sum(hit) == 2 and np.allclose(
                    probes[face][0][hit], -1 / np.sqrt(12)
                )
                assert np.all(np.sort(X[hit]) == [-cross, 0, 0, 0, 0, cross])
                assert np.all((path[k, np.arange(len(k))] * z)[sl][hit] == diag)
        # Row sums of abs(C B C^T) are at most 72. Keep ample int64 headroom.
        assert np.max(abs(path)) < 10**12
        prev, path = path, 90 * path - C @ (B[:, None] * (C.T @ path)) - 45**2 * prev
