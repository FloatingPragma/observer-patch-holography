"""Neutral exchange constraints before, during and after a paid division."""

from fractions import Fraction as F
from itertools import combinations
from math import factorial, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply

from ...dynamics import Sector
from . import test_charged_reach as old

L = 101


def packet(alpha):
    j = np.arange(-50, 51)

    def amplitude(k):
        return np.cos(k * j).sum() - sqrt(alpha * L)

    k = brentq(amplitude, 0, 2 * pi / L, xtol=1e-15)
    z = np.exp(1j * k * j) / sqrt(L)
    assert abs(abs(z.sum()) ** 2 - alpha) < 1e-10
    np.testing.assert_allclose(abs(z) ** 2, 1 / L, rtol=0, atol=1e-15)
    return z


def test_native_intertwiner():
    # A charged moving control with unequal squared cuts and two uppers.
    def guide(last):
        return Sector(
            [(1, 2), (3, 4), (0, 1), (2, 3)],
            dict(enumerate([1, 0, 5, 4, last])),
            [1, -2, 1, -2],
        )

    a, b = guide(4), guide(0)
    lower = np.zeros((len(b.words), len(a.words)), int)
    for k, w in enumerate(a.words):
        for j, label in enumerate(w):
            if label == 4:
                lower[b.words.index((*w[:j], 0, *w[j + 1 :])), k] = 1
    assert np.ptp(a.electric) > 0
    assert np.array_equal(lower * a.electric, b.electric[:, None] * lower)
    for left, right in zip(a.swaps, b.swaps, strict=True):
        assert np.array_equal(lower[:, left], lower[right])
    k = lower.T @ lower
    phase = np.array([-1 if w[0] == 4 else 1 for w in a.words])
    assert np.any(k * phase != phase[:, None] * k)


def test_whole_charge_layout():
    # One column per allowed set of U seats among the M zero-charge seats.
    # Use the exact matrix identities on the actual 456-holder sector sizes.
    for m in (1, 2):
        M = 447 + m
        w = np.array(list(combinations(range(M), m)))
        if m == 1:
            erase = csr_matrix(np.ones((1, M), int))
        else:
            erase = csr_matrix(
                (np.ones(w.size, int), (w.ravel(), np.repeat(np.arange(len(w)), 2))),
                shape=(M, len(w)),
            )
            np.testing.assert_array_equal(
                (erase @ erase.T).toarray(), (M - 2) * np.eye(M) + 1
            )
        # Start with all m members on the original m+1 seats in uniform order.
        source = (w[:, -1] <= m) / sqrt(m + 1)
        # For P the second upper is in a fixed slot of the distant left group.
        export = np.zeros(len(w), complex)
        select = w[:, 0] < L
        if m == 2:
            select &= w[:, 1] == L
        export[select] = packet(1 + m)
        for x in [source, export]:
            assert abs(np.linalg.norm(x) - 1) < 1e-13
            y = erase @ x
            assert abs(np.linalg.norm(y) ** 2 - 2 * m) < 1e-10
            if m == 2:
                assert abs(abs(y.sum()) ** 2 - 12) < 1e-10


def test_packet_probability_ceilings():
    for width, n, p in [(101, 828, 848), (157, 712, 736), (436, 53, 102)]:
        beta = 0 if 2 * width <= 448 else 449 - width
        for current, minimum, bound in [
            (F(2, 448), F(width, 448), F(n, 1000)),
            (
                (4 - F(6, 448)) / 447,
                (width + (1 - F(2 * width, 448)) * beta) / 447,
                F(p, 1000),
            ),
        ]:
            assert current < minimum
            a, b = current * minimum, (1 - current) * (1 - minimum)
            bound -= F(7, 100000)
            assert bound > a + b and (bound - a - b) ** 2 > 4 * a * b


def test_separate_supports():
    holders, slots = old.n.chart()
    assert (holders[20], holders[120]) == (1557807089, 1557806197)
    for first, last, back, low, high in [
        (20, 120, [], 19, 121),
        (124, 139, [2, 1], 123, 140),
        (144, 159, [1], 143, 160),
        (435, 450, [1], 431, 451),
    ]:
        support = set(range(first, last + 1))
        for t in [*back, *range(1, 8)]:
            for k in np.flatnonzero(slots == t):
                if k in support or k + 1 in support:
                    support.update((k, k + 1))
            assert low <= min(support) <= max(support) <= high


D, UNIT = 108000, 2**34


def certified_return(template, prices, back, ceiling):
    """Integer Horner replay of the supplied preparation and one free sweep."""
    # pi/4 is within 10^-7 of 84823/D. The rate error multiplies at
    # most four exchange terms of norm 2. e^8 < 3000 bounds roundoff.
    for limit in (F(103993, 33102), F(104348, 33215)):
        assert abs(limit / 4 - F(84823, D)) < F(1, 10**7)
    rem = F(8**41, factorial(41))
    eps = F(25, 10**6)
    assert (rem + F(8, 10**7)) * F("1.001") + F(3000 * 267, 2 * UNIT) < eps
    assert 2 * len(template) < 267**2
    norm = sum(int(x) ** 2 for x in template)
    assert abs(norm - UNIT**2) * 10**6 < UNIT**2
    assert back in (1, 2) and F("1.000001") + 9 * eps < F("1.001")
    x, y = template, np.zeros_like(template)
    for j in range(-back, 7):
        h = prices[j if j >= 0 else -1 - j]
        assert h.dtype == np.int64 and abs(h).sum(axis=1).max() <= 8 * D
        a, b = x, y
        for k in range(40, 0, -1):
            assert max(abs(a).max(), abs(b).max()) < 375 * UNIT
            assert (375 * UNIT * 8 + k) * D < 2**63
            den = k * D
            sign = 1 if j >= 0 else -1
            a, b = (
                x + (sign * (h @ b) + den // 2) // den,
                y + (-sign * (h @ a) + den // 2) // den,
            )
        x, y = a, b
        if j == -1:
            launch = x.astype(object), y.astype(object)
    a, b = launch
    x, y = x.astype(object), y.astype(object)
    re, im = a @ x + b @ y, a @ y - b @ x
    # The two arms have <= 2 and <= 9 steps. Allow also the product
    # of their norm errors and rescaling by the actual template norm.
    err = eps / F(".999999")
    assert 11 * err + 18 * err**2 < F(276, 10**6)
    assert F(re**2 + im**2, norm**2) < (ceiling - F(276, 10**6)) ** 2


def quartet(slots, start, first, last, back, ceiling):
    # Supply the template before B or C. The positive triple stays alternating.
    size = last - first + 1
    tokens = []
    for members in combinations(range(size), 4):
        for weak in members:
            row = [0] * size
            for j in members:
                row[j] = -3 if j == weak else 1
            tokens.append(tuple(row))
    w = np.array(tokens)
    locate = {key: i for i, key in enumerate(tokens)}
    cuts = w.cumsum(axis=1)
    squares = (cuts**2).sum(axis=1)
    electric = diags(squares / 108, format="csr")
    integer = [diags(squares * 1000, dtype=np.int64, format="csr") for _ in range(7)]
    prices = [electric.copy() for _ in range(7)]
    for j, t in enumerate(slots[first:last]):
        swaps = w.copy()
        swaps[:, [j, j + 1]] = w[:, [j + 1, j]]
        dest = [locate[tuple(row)] for row in swaps]
        sign = np.where((w[:, j] == 1) & (w[:, j + 1] == 1), -1, 1)
        s = csr_matrix((sign, (np.arange(len(w)), dest)), shape=electric.shape)
        pair = diags(np.ones(len(w), np.int64), dtype=np.int64, format="csr") - s
        prices[t - 1] += pi / 4 * pair
        integer[t - 1] += 84823 * pair
    mask = w[:, start - first : start - first + 16].astype(bool).sum(axis=1) == 4
    cost = electric + sum(h - electric for h in prices) / 3
    small = cost[mask][:, mask]
    assert small.shape == (7280, 7280)
    lam, y = eigsh(small, k=1, which="SA", v0=np.ones(7280), tol=1e-10)
    assert np.linalg.norm(small @ y - lam * y) < 1e-9
    template = np.zeros(len(w), np.int64)
    template[mask] = np.rint(y[:, 0] * UNIT).astype(np.int64)
    certified_return(template, integer, back, ceiling)
    x = template.astype(complex) / np.linalg.norm(template.astype(float))
    deployed = x[mask]
    for h in reversed(prices[:back]):
        x = expm_multiply(1j * h, x)
    rates = []
    for t, h in enumerate(prices):
        if t == back:
            np.testing.assert_allclose(x[mask], deployed, rtol=0, atol=1e-12)
        rates.append(np.vdot(x, h @ x).real)
        x = expm_multiply(-1j * h, x)
        assert abs(np.linalg.norm(x) - 1) < 1e-11
        assert np.linalg.norm(x[w[:, [0, -1]].any(axis=1)]) < 1e-14
    return np.array(rates)


def test_both_n_lines():
    _, slots = old.n.chart()
    z = np.zeros(456, complex)
    z[20:121] = packet(2)
    cost = []
    for t in range(1, 8):
        k = np.flatnonzero(slots == t)
        a, b = z[k], z[k + 1]
        cost.append(pi / 4 * np.linalg.norm(a - b) ** 2)
        z[k] = (a + b - 1j * (a - b)) / 2
        z[k + 1] = (a + b + 1j * (a - b)) / 2
        assert abs(abs(z.sum()) ** 2 - 2) < 1e-10
    left, right = F(".8017"), F(".8083")
    assert left * right < F(".6481")
    assert (F(".65") - left * right) / 2 > 2 * F(".0004")
    common = quartet(slots, 435, 430, 452, 1, right) + cost
    prices = (
        np.array(
            [
                quartet(slots, 124, 122, 141, 2, left),
                quartet(slots, 144, 142, 161, 1, F(".7748")),
            ]
        )
        + common
    )
    np.testing.assert_allclose(
        prices,
        [
            [0.682164, 0.526674, 0.739325, 0.778678, 0.423241, 0.293451, 0.293539],
            [0.453783, 0.566388, 0.832816, 0.784309, 0.602028, 0.299420, 0.299508],
        ],
        atol=2e-6,
        rtol=0,
    )
    assert prices.max() + old.error() + 0.03 < 0.873
