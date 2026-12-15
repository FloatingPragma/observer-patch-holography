"""Independent path sum, detector contrasts and a timing counterfeit."""

from itertools import product
import json

import numpy as np
import pytest
import sympy as sp

from . import aperture_delay as d


def branches(x):
    g = np.pi / 4
    omega = np.hypot(g, x / 2)
    phase = np.exp(-1j * (g + x / 2))
    a = phase * (np.cos(omega) + 0.5j * x * np.sin(omega) / omega)
    b = phase * 1j * g * np.sin(omega) / omega
    first = a * a
    second = a * b * b * np.exp(-2j * x)
    return abs(first + second) ** 2, abs(-1j * first + second) ** 2, abs(b) ** 4


def test_interference_at_six():
    saved = json.loads(d.OUT.read_bytes())
    data = d.results(saved["priority_forward_reverse"])
    for a, b in zip(saved["arms"], data["arms"], strict=True):
        for key in a:
            np.testing.assert_allclose(a[key], b[key], rtol=0, atol=2e-13)
    for key in ("turns", "clock", "manifest_sha256"):
        assert saved[key] == json.loads(json.dumps(data[key], default=str))
    for n in range(6):
        np.testing.assert_allclose(d.stock(1, n), d.stock(2, n), rtol=0, atol=2e-14)
    np.testing.assert_allclose(branches(0), [1 / 8, 1 / 8, 1 / 4], rtol=0, atol=2e-14)
    even, odd, g = branches(16 / 108)
    for row in data["arms"]:
        # Independently propagate equal-charge DGH before the last GH turn.
        w = row["w"]
        f = 0
        for name, other in product(range(3), range(2)):
            c = np.zeros((3, 3, 3), complex)
            c[name, 0, other] = 1
            for i, j in ((0, 1), (1, 2), (0, 1)):
                c = (c + 1j * c.swapaxes(i, j)) / (1 + 1j)
            f += (
                (w if other else 1 - w) * np.linalg.norm(c - c.swapaxes(1, 2)) ** 2 / 12
            )
        assert abs(f - (3 / 8 - w / 16)) < 1e-14
        v = even * (1 - f) + odd * f
        np.testing.assert_allclose(
            [v, 1 - v - g, g], row["probabilities"], rtol=0, atol=2e-14
        )
        np.testing.assert_allclose(d.stock(2, 6, v=3), [1, 0, 0], atol=2e-14)
    p, r = np.diff([[a["P8_2"], a["R10_3"]] for a in data["arms"]], axis=0).T
    assert min(r) > 1.92e-5 and max(abs(r + p / 6)) < 1e-15


def test_same_pilot_different_charge_backgrounds():
    chart, _ = d.field()
    prior = d.a.replay()
    eps = 3e-6
    arms = d.results([[10, 10], [11, 11], [35, 35]])["arms"]
    for label, target in (("P8_2", "at_P_2"), ("R10_3", "at_R_3")):
        pilot = abs(float(prior[target][0]))
        for left, right in zip(arms, arms[1:]):
            x, y = left[label], right[label]
            assert abs(x - y) * pilot > eps * (2 * pilot + abs(x) + abs(y)) + 2 * eps**2
    for charge, hg in ((0, 0), (-4, 0), (-4, 4)):
        for port in (0, 1):

            def fire(sign):
                return d.drive(
                    chart,
                    port,
                    stop=3,
                    pilot=sign,
                    charge=charge if port == 0 else 0,
                    hg=hg,
                ) + (
                    d.drive(chart, 0, stop=3, charge=charge)
                    if port == 1
                    else sp.zeros(4, 4)
                )

            pilot = (fire(1) - fire(-1)) / 2
            assert pilot[2, 2] == prior["at_P_2"][port]
            assert pilot[3, 3] == prior["at_R_3"][port]
    for i in d.STATIONS:
        free = d.drive(chart, i)
        assert free[i, 0] == 1
        for j in d.STATIONS:
            if j == i:
                continue
            odd, even = d.timing(chart, i, j).values()
            assert even[0] == odd[0] + 1
            assert sp.Rational(even[1]) / sp.Rational(odd[1]) == 3 * (
                1 - d.drive(chart, j)[j, 1]
            )
            assert abs(sp.Rational(even[1])) > sp.Rational(8, 10**7)
    # The mixed term also follows the first odd launch, in electric jump units.
    for i in d.STATIONS:
        u, v = [j for j in d.STATIONS if j != i]
        bank, diagonal, lap = chart
        comb = sp.zeros(1, 7)
        for alpha, beta in product((-1, 1), repeat=2):
            flux = q = sp.zeros(lap.rows, 1)
            for n in range(7):
                flux = flux - (bank[:, i] + lap * q) / 3
                q = q + diagonal * flux
                y = bank.T * q
                comb[n] += alpha * beta * y[i] / 4
                flux += alpha * bank[:, u] * y[u] + beta * bank[:, v] * y[v]
        assert list(comb) == [0] * 6 + [-sp.Rational(1, 1417176)]


def test_zero_lag_and_repeat_separate_spoof():
    base = d.a.replay()
    t = sp.Matrix(base["single_onsets"])
    mixed = base["mixed_onsets"]
    v = t + sp.ones(3) - sp.eye(3)
    good = d.resolve(t, mixed, v)
    assert good["legs"] == [2, 3, 2] and good["delays"] == good["waits"] == [0] * 3
    # Earlier spoof has the same singles and mixed, with waits and latencies 1,0,1.
    waits = sp.Matrix([1, 0, 1])
    delayed = v + sp.ones(3, 1) * waits.T - sp.diag(*waits)
    fake = d.resolve(t, mixed, delayed)
    assert fake["waits"] == fake["delays"] == list(waits)
    assert fake["legs"] == [sp.Rational(3, 2), 2, sp.Rational(3, 2)]
    delayed[1, 0] += 1
    with pytest.raises(AssertionError):
        d.resolve(t, mixed, delayed)
