"""Independent colour contraction, controls and exact certificate replay."""

import json

import numpy as np

from . import action_probe as a, six_radii as s


def test_receipt():
    assert a.read() == json.loads(a.OUT.read_text())


def test_auxiliary_trace():
    # Contract each of the three auxiliary colours directly at u=1/4.
    # This also checks that words moving a colour through the auxiliary
    # are traced back onto the right address.
    for n in [5, 6]:
        grid = np.arange(3 ** (n + 1)).reshape((3,) * (n + 1))
        marker = 3 ** np.arange(n - 1, -1, -1)
        traced = np.zeros((n, n), complex)
        for c in range(3):
            word = grid[c].ravel()[marker]
            v = np.zeros((grid.size, n), complex)
            v[word] = np.eye(n)
            offsets = [(-1) ** (n + j) / 2 for j in range(n)]
            forward = list(enumerate(offsets))
            backward = [(j, -h) for j, h in reversed(forward)]
            for j, h in forward + backward:
                v = v[grid.swapaxes(0, j + 1).ravel()] + 1j * (0.25 + h) * v
            traced += v[word]
        t, basis = a.traced(n)
        poly = np.array([(-0.25) ** k for k in range(len(t))]) @ t
        by_permutation = sum(
            coef * np.eye(n)[list(p)] for coef, p in zip(poly, basis, strict=True)
        )
        assert np.array_equal(traced, by_permutation)


def test_receiver_and_price():
    # No auxiliary in a detector trial. Ordered exchange operations
    # and waits are counted by matched layers.
    v = np.array([1, -1, -1, 1, 1, -1])
    u = np.ones(6)

    def q(x):
        return s.scores(np.outer(x, x) / 6)[0].sum()

    assert np.isclose(q(v), 4)
    assert np.isclose(q(u), 0)
    for phase, expected in [(-1j, [4, 2, 0, 2, 4]), (-1, [4, 0, 4, 0, 4])]:
        amp = (u + v).astype(complex)
        rates = []
        for count in range(9):
            if count % 2 == 0:
                rates.append(int((amp[0] * amp[0].conjugate()).real))
            for j in range(1 - count % 2, 5, 2):
                left, right = amp[j : j + 2]
                amp[j : j + 2] = [
                    (left + right + phase * (left - right)) / 2,
                    (left + right - phase * (left - right)) / 2,
                ]
        assert rates == expected


def test_inner_variation():
    launches = dict(s.launches())
    for start in [0, 1]:
        q, flux, _, _, _ = s.scores(launches["inner"] - launches["dephased"], start)
        assert np.allclose(q, np.array([0, 0, 1, 1, 0, 0]) / 6)
        assert np.allclose(flux, 0)
        assert np.isclose(q.sum(), 1 / 3)
        # Independent sum from stationary repeat contrasts.
        o, m, i = np.einsum(
            "aij,ji->a", s.P[:3], launches["inner"] - launches["dephased"]
        )
        assert np.isclose(10 * o + 4 * m + 2 * i, 1 / 3)
