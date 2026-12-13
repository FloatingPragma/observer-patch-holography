"""Cross-check sharp returns against complete tree evolution and a frequency integral."""

from itertools import permutations
import json
from math import hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import eval_legendre

from ...dynamics import Sector, _layers
from ...runner import check
from . import guide as g

RECORD = json.loads(Path(g.__file__).with_suffix(".json").read_bytes())


def plan(order):
    edges = [(j, j+1) for j in order]
    return edges, [np.array([order[i] for i in layer]) for layer in _layers(edges)]


def test_exact_tree_with_the_reciprocal_writes_and_both_tilt_signs():
    for order, origin in [([1, 0, 3, 2], 2), ([3, 2, 1, 0], 1), ([0, 2, 3, 1], 0)]:
        edges, layers = plan(order)
        for f in (0, -1, -2, -3):
            s = Sector(edges, {i: 5 if i == origin else 0 for i in range(5)},
                       [f + 3*(j < origin) for j in order])
            x = np.array([w.index(5) for w in s.words])
            assert np.array_equal(np.sum(s.fluxes, axis=1), 4*f + 3*x)
            expected = s.launch()
            observed = expected.copy()[np.argsort(x)]
            for n in range(1, 6):
                expected = s.evolve(len(layers), expected)
                g.sweep(observed, layers, (6*f+9)/108, origin)
                phase = np.exp(1j*len(layers)*s.electric[0]*n)
                np.testing.assert_allclose(observed[x], phase*expected, atol=1e-13, rtol=0)


def test_return_for_all_five_contact_orders_and_long_random_routes():
    rng = np.random.default_rng(413)
    for order in permutations(range(5)):
        _, layers = plan(order)
        slope = 1/12
        w = hypot(pi/4, slope/2)
        p = (pi/4*sin(w)/w)**2
        y = g.returns(layers, 6, 2, slope, (1, 2))
        np.testing.assert_allclose(y, g.alternate(p, len(layers)*slope, (1, 2)), atol=2e-14, rtol=0)
    for slope, rate in ((-1/12, 0.51), (1/36, pi/4), (0.0, pi/4)):
        _, layers = plan(rng.permutation(144).tolist())
        w = hypot(rate, slope/2)
        p = (rate*sin(w)/w)**2
        for kick in (0.0, 0.21, len(layers)*slope):
            got = g.returns(layers, 145, 73, slope, g.EARLY, kick, rate)
            pred = g.alternate(p, len(layers)*slope - kick, g.EARLY)
            np.testing.assert_allclose(got, pred, atol=2e-13, rtol=0)


def test_first_two_stops_forecast_and_independent_late_reading():
    check(g.read(), RECORD)
    assert RECORD["electron_rest_energy"] is None
    for name, row in RECORD["panels"].items():
        slope = (6*int(name)+9)/108
        w = hypot(pi/4, slope/2)
        p = (pi/4*sin(w)/w)**2
        inertia = 2*sqrt((1-p)/p)
        fit, alias = list(g.branches(*row["native"][:2]))
        assert fit["crossing"][0] < p < fit["crossing"][1]
        assert fit["tilt"][0] < 7*slope < fit["tilt"][1]
        assert fit["inertia"][0] < inertia < fit["inertia"][1]
        for option, expected in ((fit, True), (alias, False)):
            for interval, count in zip(option["forecast"], row["native"][2:], strict=True):
                assert g.compatible(interval, count) is expected
        assert row["half_rate"][0] > 0.7
        late, = g.late(row["compensated"])
        assert late["inertia"][0] < inertia < late["inertia"][1]
        assert 2 < late["inertia"][0] and late["inertia"][1]-late["inertia"][0] < 6e-5
        raw = []
        for y in row["omitted_pulse"]:
            a = round(g.TRIALS*y)
            raw.append([a, g.TRIALS-a])
        assert g.late(raw) == []
        # Integrate the two phase branches on a grid exceeding the polynomial degree.
        k = 2*pi*np.arange(64)/64
        omega = 2*np.arcsin(sqrt(p)*np.cos(k/2))
        for n, counts in zip(g.LATE, row["compensated"], strict=True):
            z = np.mean(np.cos(n*omega))
            pol = (eval_legendre(n, 1-2*p) + eval_legendre(n-1, 1-2*p))/2
            assert abs(z-pol) < 1e-13
            assert abs(z**2 - counts[0]/g.TRIALS) < g.RADIUS
    a, b = [RECORD["panels"][key] for key in ("0", "-1")]
    assert a["late_solutions"][0]["inertia"][0] > b["late_solutions"][0]["inertia"][1]
    assert a["native"][4][0] > 0.936*g.TRIALS > b["native"][4][0]


def test_reject_missing_or_unresolved_banks():
    row = RECORD["panels"]["0"]
    for fn, key in [(g.early, "native"), (g.late, "compensated")]:
        with pytest.raises(ValueError):
            fn(row[key][1:])
        for bad in ([g.TRIALS, 0], [1, 2], [True, g.TRIALS-1]):
            with pytest.raises(ValueError):
                fn([bad, *row[key][1:]])


def test_mounted_requires_the_same_route_and_priorities(monkeypatch, tmp_path):
    data, *_ = g.guide_alias.setup()
    calls = []

    def changed(path):
        calls.append(path)
        priorities = data["priorities"].copy()
        priorities[0] += 1
        return {**data, "priorities": priorities}

    monkeypatch.setattr(g.slice_guide, "read", changed)
    with pytest.raises(ValueError, match="Mounted Level 202 guide"):
        g.read(mounted=True, archive=tmp_path)
    assert calls == [tmp_path]
