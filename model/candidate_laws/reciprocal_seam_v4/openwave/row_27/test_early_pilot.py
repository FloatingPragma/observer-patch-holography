"""Independent transfer formulas and the timing and sign of the charged response."""

import json

from flint import acb, arb
import numpy as np
import pytest
import sympy as sp

from . import early_pilot as m


def amplitudes(units):
    g = arb.pi() / 4
    x = arb(units) / 108
    h = (g * g + x * x / 4).sqrt()
    t = acb(0, -(g + x / 2)).exp()
    return t * acb(h.cos(), x * h.sin() / (2 * h)), t * acb(0, g * h.sin() / h)


def forecast(u, c):
    x = 16 - 8 * (u - c)
    a, t = amplitudes(x)
    v, z = amplitudes(16 + 8 * c)
    stay = a * a
    back = t * t * v * acb(0, -arb(x) / 54).exp()
    return abs(stay + back) ** 2, abs(-1j * stay + back) ** 2, abs(t * z) ** 2


def test_enclosures_and_forecasts():
    rows = json.loads(m.OUT.read_bytes())["arms"]
    for name, (u, c, i, j) in m.SETTINGS.items():
        y = []
        for index, sign in enumerate((-1, 1)):
            even, odd, g = forecast(u + sign * i, c + sign * j)
            y.append((even - odd) / 4)
            for w, raw in enumerate(rows[name]["hist"][index]):
                s = arb(6 - w) / 16
                v = even * (1 - s) + s * odd
                np.testing.assert_allclose(
                    raw, [float(v), float(1 - v - g), float(g)], atol=1e-13, rtol=0
                )
        pilot = (y[1] - y[0]) / 2
        np.testing.assert_allclose(
            rows[name]["p_r_slope"],
            [float(-pilot / 162), float(pilot / 972)],
            atol=1e-14,
            rtol=0,
        )
        if name == "balanced":
            assert abs(pilot + arb(".030010464")) < arb("1e-9")
        if name == "opposite":
            assert pilot > arb(".02878")
        if name == "double":
            assert pilot + arb(".06002092") > arb(".0017")


def test_earliest_in_charge_and_erasure():
    _, reader = m.d.field()
    roots = []
    for sign in (-1, 1):
        init = m.launch(reader, sign, -2)
        for h in (1, 2):
            roots.append([m.stocks(init, h, k) for k in range(6)])
    for a in roots[1:]:
        np.testing.assert_allclose(a, roots[0], rtol=0, atol=1e-13)
    x = roots[0][3]
    assert x[1] == pytest.approx(0.4997614310017484)
    assert roots[0][5][2] == pytest.approx(x[1] / 2)
    balanced = json.loads(m.OUT.read_bytes())["arms"]["balanced"]
    for w in (1 / 3, 2 / 3, 1):
        x, y = np.array(balanced["hist"]) @ np.array([1.0, 0.0, 0.0])
        assert (
            abs((np.array([1 - w, w]) @ (x - y)) - 0.0300104638131415 * (1 + w / 2))
            < 1e-13
        )
    assert abs(m.read()["unread"]["hv_hg_slope"][0]) < 1e-13


def test_geometry_and_resource_match():
    chart, reader = m.d.field()
    prior = json.loads(m.d.OUT.read_bytes())
    assert prior["priority_forward_reverse"] == [[10, 10], [11, 11], [35, 35]]
    arms = m.read()
    data = json.loads(m.OUT.read_bytes())
    assert list(map(len, arms["loops"])) == [10, 6]
    assert json.loads(json.dumps(arms["loops"])) == data["loops"]
    assert (
        data["manifest_sha256"] == prior["manifest_sha256"] == arms["manifest_sha256"]
    )
    for name in ["unread", *m.SETTINGS]:
        old, new = (a if name == "unread" else a["arms"] for a in (data, arms))
        for key, values in old[name].items():
            np.testing.assert_allclose(values, new[name][key], atol=1e-13, rtol=0)
    base = m.launch(reader, 0, 0)
    for h in [1, 2]:
        np.testing.assert_allclose(
            m.stocks(base, h), m.d.stock(h, 6), rtol=0, atol=1e-13
        )
    # An electric jump at HV has fixed leading transfers. Reversing a later
    # magnetic pilot has the same gain for every terminal location.
    reference = None
    for hv, hg in [(0, 0), (-4, 0), (-4, 4)]:
        pos, neg = [
            m.d.drive(chart, 0, charge=hv, hg=hg, pilot=s, stop=3) for s in (1, -1)
        ]
        late = (pos - neg) / 2
        if reference is None:
            reference = late
        assert late == reference
    unit = m.d.drive(chart, 0, stop=3)
    assert list(unit[2, :3]) == [0, 0, -sp.Rational(1, 162)]
    assert list(unit[3, :]) == [0, 0, 0, sp.Rational(1, 972)]


def test_balanced_price_contrast_vanishes_despite_optical_response():
    data = json.loads(m.OUT.read_bytes())["arms"]["balanced"]
    jumps = np.array([[0, 0, 0], [0, 0, -4], [0, 4, -4]])
    slopes = []
    for sign, hist in zip((-1, 1), data["hist"], strict=True):
        before = np.array([0, -2, sign + 2])
        costs = (((before + jumps) ** 2 - before**2).sum(axis=1)) / 108
        slopes.append((np.array(hist[1]) - hist[0]) @ costs)
    np.testing.assert_allclose(slopes, -0.000555749329873, rtol=0, atol=1e-14)
    assert abs((slopes[1] - slopes[0]) / 2) < 1e-15
    p, r = data["p_r_slope"]
    assert p > 0.000185 and r < -0.0000308
