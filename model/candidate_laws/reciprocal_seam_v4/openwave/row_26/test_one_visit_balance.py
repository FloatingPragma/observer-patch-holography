"""Recover both scores from terminal pair records without stationarity."""

from itertools import combinations, permutations

import numpy as np

from . import one_visit as a

A, B = ("12", "34"), ("01", "23", "45")
PAIRS = tuple(x + y for x, y in combinations("012345", 2))


def scores(p, after_a, after_ba):
    mean = (
        3 * (p["01"] + p["45"])
        + 2 * (p["12"] + p["23"] + p["34"])
        + p["02"]
        + p["13"]
        + p["24"]
        + p["35"]
    )
    change = (
        (p["13"] - p["02"])
        + (p["24"] - p["35"])
        + sum(p[k] - after_ba[k] for k in A)
        + 2 * sum(after_a[k] - after_ba[k] for k in ("01", "45"))
    )
    return mean + change, mean - change


def test_all_permutation_coefficients():
    # Expand each effect in the 720 formal permutations, before specializing
    # to qutrits. At most five turns after (I-S)/2. Each turn doubles the
    # denominator and at most doubles the sum of absolute coefficients.
    group = list(permutations(range(6)))
    index = {g: k for k, g in enumerate(group)}
    p, left, right = {}, {}, {}
    for key in PAIRS:
        i, j = map(int, key)
        s = list(range(6))
        s[i], s[j] = j, i
        p[key] = np.zeros(len(group), complex)
        p[key][0], p[key][index[tuple(s)]] = 0.5, -0.5
        left[key] = [index[tuple(s[t] for t in g)] for g in group]
        right[key] = [index[tuple(g[t] for t in s)] for g in group]

    def pull(x, visits):
        # T* X T = (X + S X S + i(X S - S X))/2. Each S is its own inverse.
        for edge in reversed(visits):
            sx = x[left[edge]]
            x = (x + sx[right[edge]] + 1j * (x[right[edge]] - sx)) / 2
        return x

    def direct(layer):
        q = 2 * (p["01"] + p["45"])
        for j in "1234":
            active = next(e for e in layer if j in e)
            idle = next(e for e in A + B if j in e and e != active)
            q += p[active] + 2 * pull(p[idle], (active,))
        return q

    after_a = {k: pull(v, A) for k, v in p.items()}
    after_ba = {k: pull(v, B + A) for k, v in p.items()}
    qa, qb = scores(p, after_a, after_ba)
    assert np.array_equal(qa, direct(A))
    assert np.array_equal(qb, direct(B))
    assert np.array_equal(qa, pull(qb, A))
    assert np.array_equal(qb, pull(qa, B))


def test_opposite_phases():
    # Measure six colours once per copy in a common random basis.
    words = np.indices((3,) * 6).reshape(6, -1)

    def terminal(z, visits):
        x = z.reshape((3,) * 6)
        for edge in visits:
            x = (x + 1j * x.swapaxes(*map(int, edge))) / (1 + 1j)
        rates = {}
        for basis in a.bases():
            y = x
            for j in range(6):
                y = np.moveaxis(np.tensordot(basis.conj().T, y, axes=(1, j)), 0, j)
            prob = abs(y.ravel()) ** 2
            for key in PAIRS:
                i, j = map(int, key)
                rates[key] = rates.get(key, 1) - prob[words[i] == words[j]].sum() / 2
        return rates

    detector = a.effects()
    for sign, last in [(1, [8, 1, 8, 2]), (-1, [4, 1, 0, 2])]:
        z = np.zeros((729, 1), complex)
        z[[3**4, 3**2], 0] = np.array([1, sign * 1j]) / np.sqrt(2)
        p, after_a, after_ba = [terminal(z, v) for v in ((), A, B + A)]

        def check(row, keys, expected):
            np.testing.assert_allclose(
                [16 * row[k] for k in keys.split()], expected, atol=1e-13, rtol=0
            )

        check(p, "01 12 23 34 45 02 13 24 35", [4, 4, 4, 4, 0, 0, 8, 0, 4])
        check(after_a, "01 45", [2, 2])
        check(after_ba, "01 45 12 34", last)
        trial = a.trial(z, detector)
        assert trial["Q"] == 13 * a.UNIT // 2
        direct = np.sum(trial["direct_sites"], axis=1) / a.UNIT
        np.testing.assert_array_equal(direct, [3 - sign / 2, 3 + sign / 2])
        np.testing.assert_allclose(
            scores(p, after_a, after_ba), direct, atol=5e-14, rtol=0
        )
