"""Independent partial traces and interpolation of the total price spectrum."""

from itertools import combinations
import json
from math import log

import numpy as np

from . import regional_null as ex


def test_hidden_and_bare_patch_ranks():
    nb = ex.nb
    assert ex.receipt() == json.loads(ex.OUT.read_text())
    eq = [np.diag([w[i] == w[2] for w in nb.WORDS]) for i in (0, 1)]
    assert (nb.flat(eq) * ex.matched()).rank() == 2
    v, r = ex.directions()
    for g in (nb.ID, nb.B):
        # Reduce on all 62 proper nonempty subsets, keeping the observed
        # bit order and tracing over the complementary positions explicitly.
        y = g @ np.stack([nb.ID, v, r]) @ g.conj().T
        for n in range(1, 6):
            for sub in combinations(range(6), n):
                m = np.zeros((3, 2**n, 2**n), complex)
                outside = {}
                for i, w in enumerate(nb.WORDS):
                    rest = tuple(t for k, t in enumerate(w) if k not in sub)
                    a = sum((w[j] // 4) << b for b, j in enumerate(sub))
                    outside.setdefault(rest, []).append((i, a))
                for block in outside.values():
                    for i, a in block:
                        for j, b in block:
                            m[:, a, b] += y[:, i, j]
                assert not m[2].any() and not np.diag(m[1]).any()
                if n <= 3:
                    assert not m[1].any()
                if sub == (1, 2, 3, 4):
                    assert np.vdot(m[1], m[1]) == 2400
                assert np.array_equal(m[0], np.diag(np.diag(m[0])))


def test_price_first_laws_and_cancellation():
    nb = ex.nb
    v, r = ex.directions()
    for a, b in ((1, 0), (0, 1), (1, -2)):
        z = a * v + b * r
        for sign in (-1, 1):
            assert np.linalg.eigvalsh(nb.ID / 20 + sign * z / 4096)[0] > 0
        answers, slopes = [], []
        for g, links in ex.STOPS:
            # Lagrange interpolation on the integer odd-count spectrum.
            price = sum(nb.P[i] for i in links)
            blank, change = [], []
            for k in range(len(links) + 1):
                e = nb.ID
                for j in range(len(links) + 1):
                    if j != k:
                        e = e @ (price - j * nb.ID) / (k - j)
                blank.append(e.trace().real / 20)
                change.append(np.vdot(g @ z @ g.conj().T, e).real)
            assert abs(np.dot(np.arange(len(change)), change)) < 1e-12
            answers.append(change)
            slopes.append(-np.log(blank) @ change)
        x, y = answers[0][2], answers[1][3]
        assert abs(2 * x + 3 * y - answers[1][1]) < 1e-12
        assert abs(slopes[0] - 20 * a * log(16 / 5)) < 1e-12
        assert abs(slopes[1] - (2 * a + b) * log(27 / 7)) < 1e-12


def test_same_size_displacements():
    # F changes c by one, the spread arm changes b by one half.
    from fractions import Fraction as Fr

    nb = ex.nb
    c, b = [nb.flat([nb.P[i]], 128) * ex.matched() for i in (2, 1)]
    groups = {(0, 2): (8, -5), (0, 3): (-8, 5), (1, 2): (2, -2), (1, 3): (-2, 2)}
    pairs = {**groups, **{(5 - j, 5 - i): p for (i, j), p in groups.items()}}
    for g in (nb.ID, nb.B):
        for sub in combinations(range(6), 2):
            i, j = sub
            eq = np.diag([w[i] == w[j] for w in nb.WORDS])
            a, h = pairs.get(sub, (0, 0))
            assert nb.flat([nb.pull(g, eq)], 128) * ex.matched() == a * c + h * b
    for size in (2, 3, 4):
        slopes = set()
        for sub in combinations(range(6), size):
            if size == 4:
                sub = sorted(set(range(6)) - set(sub))
            terms = [pairs.get(ij, (0, 0)) for ij in combinations(sub, 2)]
            n = 2 if size == 3 else 1
            slopes.add(
                (Fr(sum(a for a, _ in terms), n), Fr(sum(b for _, b in terms), 2 * n))
            )
        for (u, v), (a, h) in combinations(sorted(slopes), 2):
            assert a > u and -(a - u) / 2 <= h - v <= -(a - u) / 4
    for t, target in ((Fr(4, 17), Fr(1, 2)), (Fr(2, 9), 1)):
        assert 1 - Fr(7, 2) * t == target * (10 * t - 2) > 0
