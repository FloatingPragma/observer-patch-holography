"""Check the contact phase by scalar formulas and independent local propagation."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import contact_phase as m


def test_receipt_and_signs():
    data = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), data)
    g = np.pi / 4
    for stock, s in (("lower", 1 / 12), ("upper", 0)):
        omega = np.hypot(g, s / 2)
        t = 1j * (g / omega) * np.sin(omega) * np.exp(-1j * (1.5 * s + g))
        for law, w in (("registered", -np.pi / 2), ("additive_contact", 0)):
            arm = data[stock][law]
            for x in arm["readings"]:
                price = 2 * s + 2 * g + w if x["arm"] == "0110" else 0
                expected = t * np.exp(1j * price)
                assert abs(x["hop"] - abs(t) ** 2) < 2e-13
                assert abs(complex(*x["means"]).conjugate() - expected) < 2e-13
            assert abs(arm["left_angle"] - (w - s)) < 2e-13
            assert abs(complex(*arm["phase"]) - np.exp(2j * (w - s))) < 2e-13


def test_arbitrary_bias_and_turns():
    rng = np.random.default_rng(91057)
    for label, s in ((4, 0), (5, 1 / 12)):
        sector, names = m.book(label)
        a = names.index(m.A)
        words = np.array([[int(x) for x in w] for w in names])
        flips = set()
        for j in range(60):
            w = rng.uniform(-2.9, 2.9)
            bias = rng.normal(0, 5, 4)
            if j == 0 and s:
                bias = [0, 2 * np.pi * np.sqrt(15 / 16), 0, 0]
            h = sector._generator((0,)) + np.diag(words @ bias)
            h[a, a] += w + np.pi / 2
            signal = m.measure(sector, names, expm(-1j * h), offset=rng.uniform(-4, 4))
            assert abs(complex(*signal["phase"]) - np.exp(2j * (w - s))) < 3e-12
            ratio = np.exp(1j * (signal["left_angle"] - (w - s)))
            flips.add(int(round(ratio.real)))
        assert flips == ({-1, 1} if s else {1})


def direct(layer, s, w):
    """Rebuild every orbit from path words without using Sector or expm."""
    words = ("1100", "1010", "1001", "0110", "0101", "0011")
    g = np.pi / 4
    change = np.eye(6, dtype=complex)
    for e in range(3):
        local = np.zeros((6, 6), complex)
        for j, word in enumerate(words):

            def paid(x):
                return s * (1 - x[: e + 1].count("1")) ** 2

            other = word[:e] + word[e : e + 2][::-1] + word[e + 2 :]
            if e not in layer or word == other:
                d = paid(word)
                if e in layer and word[e : e + 2] == "11":
                    d += 2 * g + w
                local[j, j] = np.exp(-1j * d)
            else:
                a, b = paid(word), paid(other)
                d = (a - b) / 2
                omega = np.hypot(g, d)
                r = np.sin(omega) / omega
                common = np.exp(-1j * (g + (a + b) / 2))
                local[j, j] = common * (np.cos(omega) - 1j * d * r)
                local[words.index(other), j] = common * 1j * g * r
        change = local @ change
    return change


def test_held_out_charge_reading():
    for s in (0, 1 / 12):
        returns = []
        for w in (-np.pi / 2, 0):
            middle = direct((1,), s, w)
            ends = direct((0, 2), s, w)
            u = middle @ ends @ middle
            prob = abs(u[0, 0]) ** 2
            assert abs(prob - m.forecast(np.pi / 4, s, w)) < 3e-14
            returns.append(prob)
        assert returns[0] - returns[1] > 0.19


def test_minimum_sites():
    for size in (2, 3, 4):
        rows = np.array(
            [
                [int(k in pair) for k in range(size)]
                for pair in combinations(range(size), 2)
            ]
        )
        both = rows[:, 0] * rows[:, 1]
        gain = np.linalg.matrix_rank(
            np.column_stack((rows, both))
        ) - np.linalg.matrix_rank(rows)
        assert gain == (size == 4)
