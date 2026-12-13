"""Check relative spectral bounds from rounded probabilities, without amplitudes."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import factorial
from pathlib import Path

import numpy as np

from ...runner import check
from . import free_beat as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
STOPS = SAVED["stops"]
UNIT = 10**12
BOUND = [Q(4291, 100000)] + [
    Q(sum(v["returns"]), UNIT) + Q(22, 100000) for v in STOPS[1:]
]


def test_replay():
    record = m.read()
    # Permit one last-place variation of simulated means at a rounding boundary.
    for live, saved in zip(record.pop("stops"), STOPS, strict=True):
        assert live.keys() == saved.keys() and live["count"] == saved["count"]
        for k in live:
            a, b = np.asarray(live[k]), np.asarray(saved[k])
            assert a.shape == b.shape and a.dtype.kind == b.dtype.kind == "i"
            assert np.max(abs(a - b)) <= 1 and b.min() >= 0 and b.max() <= UNIT
    check(record, {k: v for k, v in SAVED.items() if k != "stops"})


def positive(re, im):
    # Fraction-free elimination on the real representation.
    x = np.block([[re, -im], [im, re]]).astype(object)
    assert np.array_equal(x, x.T)
    previous = 1
    while len(x):
        pivot = x[0, 0]
        assert pivot > 0
        a = pivot * x[1:, 1:] - x[1:, :1] * x[:1, 1:]
        assert not (a % previous).any()
        previous, x = pivot, a // previous


def test_first_return():
    p = STOPS[0]["returns"]
    assert len(p) == 22**2 and SAVED["unit"] == UNIT
    a = np.diag(np.array(p[:22]) * 2)
    b = np.zeros_like(a)
    for k, (i, j) in enumerate(combinations(range(22), 2)):
        a[i, j] = a[j, i] = 2 * p[22 + 2 * k] - p[i] - p[j]
        b[i, j] = p[i] + p[j] - 2 * p[23 + 2 * k]
        b[j, i] = -b[i, j]
    positive((423 * 2 * UNIT // 10000) * np.eye(22, dtype=int) - a, -b)
    assert Q(10, 7) ** 2 > 2
    assert Q(423, 10000) + (1 + 42 * Q(10, 7)) / 100000 == BOUND[0]


def test_spectrum():
    assert [v["count"] for v in STOPS] == list(range(4, 81, 4))
    assert all(len(v["returns"]) == 22 for v in STOPS[1:])
    b = BOUND
    # Exact line, open semicircle, and relative energy variance.
    upper = (21 + 2 * sum((20 - j) * a for j, a in enumerate(b))) / 441
    assert upper < Q(57, 1000)
    minor = Q(9, 20) - 2 * sum(
        a * (Q(1, 20) + Q(j % 2, 3 * j)) for j, a in enumerate(b[:18], 1)
    )
    assert minor > Q(40, 100)
    variance = (
        Q(31415, 10000) ** 2 / 3
        - 4 * sum(a / (j * j) for j, a in enumerate(b, 1))
        - Q(4, 20)
    )
    assert variance > 16 * Q(425, 1000) ** 2

    # Lower bound on each .4-wide arc. cos(.2) < .981.
    assert 1 - Q(1, 50) + Q(1, 24 * 625) < Q(981, 1000)
    half = [15, 29, 43, 56, 68, 78, 87, 93, 97, 100]
    x = np.array(half + half[::-1], dtype=object)
    p = np.convolve(np.convolve(x, x[::-1]), [500, -981, 500])[20:]
    worst = p[0] - 2 * sum(abs(a) * u for a, u in zip(p[1:], b, strict=True))
    assert worst > Q(17, 1000) * 19 * sum(x) ** 2


def test_finite_windows():
    # All centres are allowed. Half-width is measured in radians per sweep.
    def expectation(n):
        return n + 2 * sum((n - j) * x for j, x in enumerate(BOUND[: n - 1], 1))

    for n, radius, limit in ((11, Q(1, 5), 163), (21, Q(1, 100), 57)):
        lower = n - radius**2 * sum(j**2 for j in range(1, n // 2 + 1))
        assert lower > 0 and expectation(n) < Q(limit, 1000) * lower**2

    # A .02-wide window in price per count maps to a sweep radius of .04.
    # Evaluate the cosine minorant at the endpoint by monotonicity.
    t = [Q(j, 25) for j in range(1, 11)]
    lower = 21 - 2 * sum(x**2 / 2 - x**4 / 24 + x**6 / 720 for x in t)
    assert lower > Q(2038938, 100000)
    assert expectation(21) < Q(24943, 1000) < Q(6, 100) * Q(2038938, 100000) ** 2

    # Sharpen the .4-wide sweep window. Lower Taylor bound for positive
    # weights and upper bound for negative ones, in t = (5 delta)^2.
    half = [4, 4, 4, 3, 3, 2, 1, 1, 0, -1, -2]
    w = np.array(half[:0:-1] + half, dtype=object)
    terms = [
        sum(
            a * Q(j, 5) ** (2 * k) * (-1) ** k / factorial(2 * k)
            for j, a in enumerate(w, -10)
            if k < 4 or a < 0
        )
        for k in range(5)
    ]
    assert terms[4] < 0 < terms[3] and 2 * terms[2] + 6 * terms[3] < 0
    lower = min(terms[0], sum(terms))
    assert lower > Q(3368, 100)
    c = np.convolve(w, w[::-1])[20:]
    upper = c[0] + 2 * sum(abs(a) * b for a, b in zip(c[1:], BOUND, strict=True))
    assert upper < Q(14, 100) * Q(3368, 100) ** 2


def test_matched_ordering():
    # Fourier coefficient of probability in units 1/(4 UNIT). Initial setting
    # is the column, final setting the row. Cross terms can be nonzero.
    z = np.array([1, 1j, -1, -1j])
    bank = np.array(STOPS[0]["matched"])
    assert np.array_equal(bank[0, 0], STOPS[0]["N_P"])
    k = (z.conj() @ bank @ z).reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
    assert np.array_equal(k, np.rint(k))
    u = np.arange(9).reshape(3, 3).T.ravel()
    a, b = k.real.astype(int), k.imag.astype(int)
    re = b + b.T
    im = a.T - a
    # Sum both minority orders. Scale now 16 UNIT.
    positive(
        re + re[u][:, u] - (16 * UNIT * 63 // 100000) * np.eye(9, dtype=int),
        im + im[u][:, u],
    )
    x, y = np.array([3, -1, 0]), np.array([3, 1, 0])
    w = np.kron(x, y) / 10
    observed = m.moment(STOPS[0]["reversed_sign"])
    assert abs(w @ k @ w / (4 * UNIT) - observed) < 5e-12
    assert observed.imag < -0.00134


def test_free_fringe():
    # Independently recover the six N/P amplitudes from the earlier sweep bank.
    src = Path(m.e.__file__).with_suffix(".json")
    blocks = [
        m.e.decode(v["return_block"])
        for v in json.loads(src.read_text())["release"]
        if "return_block" in v
    ]
    for entry, x in zip(STOPS[:3], blocks[:3], strict=True):
        assert abs(m.moment(entry["N_P"]) - x[0, 0] * x[3, 3].conj()) < 3e-12
    for key, j, bound in (("N_P", 3, 1.53), ("N_fragments", 2, 2.90)):
        first, later = (m.moment(STOPS[t - 1][key]) for t in (1, j))
        assert abs(np.angle(later / first**j)) > bound
        assert np.arcsin(4e-6 / abs(later)) + j * np.arcsin(4e-6 / abs(first)) < 0.06
