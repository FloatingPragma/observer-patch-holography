"""The folded control, independent sign readout and exact local cut cost."""

import json
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from . import three_overlap as m


def test_two_overlap_control():
    d = m.report()
    for key, value in json.loads(m.OUT.read_bytes()).items():
        assert d[key] == pytest.approx(value, abs=1e-11)
    k = np.array(d["high_branch_pitches"])
    w = np.arcsin((1 - np.cos(k)) / 2)
    low = d["low_branch_weight"]
    assert 0 < low < 0.001
    assert np.cos(sum(k)) == pytest.approx(d["translation"], abs=1e-12)
    prediction = low * np.exp(-1j * sum(w)) + (1 - low) * np.exp(-1j * sum(np.pi - w))
    assert prediction == pytest.approx(
        complex(d["sweep_real"], d["sweep_imag"]), abs=1e-12
    )
    assert min(d["predicted_close"]) > 0.99999


def test_tangents_and_uncertainty():
    a, b = Fraction(44, 1029), Fraction(11, 196)
    root = Fraction(16, 7)
    assert root**2 == 5 + 4 * b
    assert 2 / (3 * a) == 2 / (b * root) == m.SLOPE
    assert m.INTACT == 4 * (1 - a) / 3 + m.SLOPE * a**2
    assert m.SPLIT == 2 * (3 - root) + m.SLOPE * b**2 > m.INTACT
    q, c, _ = m.finite.readings(m.finite.tables(3, m.SIZE), 3)
    assert m.finite.split_lower(3, c) - q > Fraction(100726, 10**6)
    bound = m.certificate(q, c)
    robust = m.certificate(q + m.ERROR, c + m.ERROR)
    assert bound - robust == m.ERROR * (1 + m.SLOPE / 2) / (m.SPLIT - m.INTACT)
    assert m.R == 34 and m.ERROR == Fraction(1, 10000)
    assert int(bound * 10**6) == 358413 and int(robust * 10**6) == 353324
    # Take the time mean at a fixed cutoff before removing the cutoff.
    limit = (m.SPLIT - q - m.SLOPE * (1 + c) / 2) / (m.SPLIT - m.INTACT)
    assert int(limit * 10**6) == 580863
    assert int((limit - (bound - robust)) * 10**6) == 575775


def triple():
    eye = np.eye(3)
    p = (eye - eye[[1, 0, 2]]) / 2
    q = (eye - eye[[0, 2, 1]]) / 2
    t = eye - (1 + 1j) * p
    return p + 2 * t.conj().T @ q @ t


def test_local_cost():
    q = triple()
    assert np.array_equal(np.diag(q), np.ones(3))
    assert np.max(abs(q - np.eye(3))) == np.sqrt(0.5)
    # A triple sees only gaps 0, 1 or at least 2 vacancies. Enumerate all
    # nine local cases, retaining repeated contributions from different triples.
    costs = []
    for g, h in product(range(3), repeat=2):
        x = (0, g + 1, g + h + 2)
        cost = 0
        for j in {i - k for i in x for k in range(3)}:
            local = set(range(j, j + 3))
            inside = local.intersection(x)
            if len(inside) == 3:
                continue
            for a in inside:
                for b in local - inside:
                    y = sorted((set(x) - {a}) | {b})
                    cost += (y[1] - y[0] - g - 1) ** 2 + (y[2] - y[1] - h - 1) ** 2
        costs.append(cost)
    assert max(costs) == 48

    # Verify the support on both sides of each cutoff, including two vacancies.
    gaps = np.arange(m.R + 2)
    s = np.clip((gaps - 1) / (m.R - 1), 0, 1)
    assert np.array_equal(s > 0, gaps >= 2)
    assert np.array_equal(s < 1, gaps + 1 <= m.R)
    sin, cos = np.sin(s * np.pi / 2), np.cos(s * np.pi / 2)
    np.testing.assert_allclose(
        sin[:, None] ** 2 + np.outer(cos, sin) ** 2 + np.outer(cos, cos) ** 2,
        1,
        rtol=0,
        atol=1e-15,
    )


def test_sign_and_shift_on_launch():
    sites, v = m.launch()
    n = m.SIZE + 4
    ids = np.full((n, n, n), -1, dtype=int)
    ids[tuple(sites.T)] = np.arange(len(v))
    nonzero = abs(v) > 0
    c = np.vdot(v[nonzero], v[ids[tuple((sites[nonzero] + 2).T)]]).real

    def odd(j, state):
        out = state.copy()
        for i in range(3):
            mask = sites[:, i] == j
            if i != 2:
                mask &= sites[:, i + 1] != j + 1
            alt = sites[mask].copy()
            alt[:, i] += 1
            ax = ids[tuple(alt.T)]
            out[mask], out[ax] = state[ax], state[mask]
        return (state - out) / 2

    total = 0
    for j in range(n - 2):
        first = odd(j + j % 2, v)
        second = odd(j + 1 - j % 2, v - (1 + 1j) * first)
        total += np.vdot(first, first).real + 2 * np.vdot(second, second).real
    q, exact, _ = m.finite.readings(m.finite.tables(3, m.SIZE), 3)
    assert total == pytest.approx(float(q), abs=1e-12)
    assert c == pytest.approx(float(exact), abs=1e-12)


def test_a15_charged_contact():
    from ...dynamics import CHARGE_THIRDS, RATE, Sector

    panel = json.loads(m.OUT.with_name("colour_split.json").read_bytes())
    a, b = panel["holders"][6:8]
    assert (a, b, panel["slots"][6]) == (1557804672, 1557804864, 1)
    for parked, changes in ((4, (-1, 5)), (5, (-7, -1))):
        for weak, change in zip((5, 4), changes, strict=True):
            e = sum(CHARGE_THIRDS[k] for k in (parked, 1, 1, weak))
            gate = Sector([(a, b)], {a: 0, b: 1}, [e])
            assert gate.fluxes[1] == (e + 1,) and (e + 1) ** 2 - e**2 == change
            w = np.hypot(RATE, change / 216)
            p = gate.distribution(1)[(1, 0)]
            assert p < 0.5 and abs(p - (RATE * np.sin(w) / w) ** 2) < 1e-14
    equal = Sector([(a, b)], {a: 1, b: 2}, [-1])
    assert equal.fluxes[0] == equal.fluxes[1]
    assert abs(equal.distribution(1)[(2, 1)] - 0.5) < 1e-14
