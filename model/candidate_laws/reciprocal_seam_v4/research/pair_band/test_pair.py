"""Independent band integral, selector, circuit and paid path checks."""

import json
from itertools import combinations
from math import pi

import numpy as np
import pytest
import sympy as sp

from ..strings.study import amplitude
from .projection import PREPARATIONS, weight, certifies, ratio
from .prepare import both, execute, prepare
from .path import PATH, SOURCE, chart, cuts, dispatch
from .meter import single_gate, layer, vector
from .replay import OUT, run, check


def test_bands():
    assert weight("sharp") == sp.Rational(2, 5)
    assert weight("seven") == sp.Rational(13, 20)
    assert weight("packet") == sp.Rational(15286, 15625)
    assert certifies("seven", 4, sp.Rational(5091, 10000))
    assert certifies("packet", 2, sp.Rational(96228, 100000))
    assert certifies("moving", 3, sp.Rational(95479, 100000))
    assert not certifies("moving", 3, sp.Rational(95480, 100000))


@pytest.mark.parametrize("name", PREPARATIONS)
def test_cell_integration(name):
    # Use normalized n-tag amplitudes rather than the residue polynomials.
    w = PREPARATIONS[name]
    norm = sum(abs(c) ** 2 for c in w.values())
    count = 384
    value = np.zeros(2)
    for i in range(count):
        u = (i + 0.5) * pi / count - pi / 2
        t = 0.5 + np.tan(u)
        a, b = 1 + t * t, 1 + (t - 1) ** 2
        proj = sum(complex(c).conjugate() * amplitude(pair, t) for pair, c in w.items())
        tail = ((a - 1) * (b - 1) / (a * b)) ** 3
        value += (
            np.array([1.0, tail])
            * abs(proj) ** 2
            * (a + b)
            / (a * b * np.cos(u) ** 2 * norm * count)
        )
    assert np.allclose(
        value, [float(weight(name, m)) for m in (0, 3)], rtol=0, atol=1e-12
    )


def test_phases():
    for t in (0, 1, 1.5):
        for x, y in combinations(range(6), 2):
            approx = complex(ratio(x, y).subs({"z": 1j * t}))
            assert abs(approx - amplitude((x, y), t) / amplitude((0, 1), t)) < 1e-12
    for i, j in combinations(range(5), 2):
        v = vector({(i, j): 1}, 5, 0)
        out, _ = execute(v.copy(), both(1, 4))
        assert np.max(abs(out - (-v if (i, j) == (1, 4) else v))) < 1e-14
    prepare({(0, 2): 1, (0, 4): 2j, (1, 3): 4j, (2, 3): -5, (3, 4): -3j})


def test_finite_priority():
    order = chart()["priority"]
    h = cuts(order)
    assert max(h) <= 0 and all((k - a - SOURCE) % 2 == 0 for k, a in enumerate(h))
    assert all(
        (b - a) == (1 if r < s else -1)
        for a, b, r, s in zip(h, h[1:], order, order[1:])
    )
    with pytest.raises(ValueError):
        cuts([1, 1])
    w = vector(PREPARATIONS["moving"], len(PATH), 27)
    for n in (1, 2, 7):
        a = b = w
        for _, _, j, _ in dispatch(order, n):
            a = single_gate(a, j)
        for i in range(n):
            b = layer(b, range((SOURCE + i) % 2, len(PATH) - 1, 2))
        assert np.linalg.norm(a - b) < 1e-13


def test_control_matches_determinant():
    m = 7
    for j in range(m - 1):
        s = np.eye(m, dtype=complex)
        s[[j, j + 1]] = s[[j + 1, j]]
        gate = (np.eye(m) + 1j * s) / (1 + 1j)
        for a, b in combinations(range(m), 2):
            v = vector({(a, b): 1}, m, 0)
            expected = gate @ (v - v.T) @ gate.T
            assert np.allclose(layer(v, [j], True), np.triu(expected, 1))


def test_receipt():
    record = run()
    check(record, json.loads(OUT.read_text()))
    move = record["launches"]["moving"]
    q = move["sign_and_translation"]
    assert sp.Rational(q["exact_shift"]) == -sp.Rational(50, 51)
    assert sp.Rational(q["exact_mean"]) < sp.Rational(2019, 1000)
    # At z = -50/51 the split bound is 4(2 - sqrt(2 + 2/sqrt(102))).
    assert 4 * (2 - sp.sqrt(2 + 2 / sp.sqrt(102))) > sp.Rational(2069, 1000)
    test = move["records"][-1]
    assert test["original"]["both_past_birth"] > 0.68
    assert test["free_phase"]["within_six"] < 0.17
