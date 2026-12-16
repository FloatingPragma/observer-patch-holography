"""Check the unmonitored approach, all heralds, and the first possible tag."""

import json
from math import pi
import numpy as np
from scipy.linalg import expm

from . import tree_reply as tr


def test_exact_appointments():
    s, calendar, x, masks = tr.program()
    assert s.layers and x.shape == (280, 20)
    assert calendar[0] == dict(zip("453X2Y", "54X3Y2", strict=True))

    # Discover the first accessible endpoint from support alone.
    def arrival(a, b, t):
        occupied = {a}
        for visit in range(t + 1, t + 24):
            order = calendar[(visit - 1) % 3]
            occupied |= {order.get(site, site) for site in occupied}
            if b in occupied:
                return visit
        raise AssertionError("missing station")

    data = json.loads(tr.OUT.read_text())
    assert data["names"] == [
        1370901816,
        1370901768,
        1370899716,
        1370899719,
        1370899718,
        1370899724,
        1370899760,
        1370901771,
    ]
    assert len(data["trials"]) == 32
    assert masks.sum(axis=0).min() == masks.sum(axis=0).max() == 1
    for (a, b), row in data["trials"].items():
        first, *_, end = row["hops"]
        turn = arrival(a, b, 6)
        assert row["tag_count"] == turn
        assert end == arrival(b, a, turn)
        assert end - first == 3 * (len(row["route"]) - 1) == row["return_gap"]


def test_direct_colour():
    data = json.loads(tr.OUT.read_text())
    s, calendar, x, masks = tr.program()
    operators = [expm(-1j * s._generator(layer)) for layer in s.layers]
    blank = [x]
    for i in range(8):
        blank.append(operators[i % 3] @ blank[-1])
    ray = tr.charts.booked_generators()[0, :3, :3]
    mark = np.linalg.matrix_power(tr.charts.pulse(1, pi / 6)[:3, :3], 6)
    off = np.eye(3) - ray
    control = tr.charts.pulse(0, pi)[:3, :3]
    assert np.linalg.norm(off @ control @ ray) < 1e-13
    fraction = np.linalg.norm(off @ mark @ ray) ** 2
    assert 0.99777 < fraction < 0.99778
    assert abs(fraction - data["mark_probability"]) < 1e-14
    rho = tr.inputs()
    for (a, b), obs in data["trials"].items():
        first, *_, last = obs["hops"]
        ready = masks[tr.NAMES.index(a)][:, None] * blank[first - 1]
        y = ready
        for i in range(first, last + 1):
            y = operators[(i - 1) % 3] @ y
            if i == obs["tag_count"]:
                y = y * masks[tr.NAMES.index(b)][:, None]
        ret = y * masks[tr.NAMES.index(a)][:, None]
        for key, v in (("ready", ready), ("joint", np.sqrt(fraction) * ret)):
            actual = np.einsum("ki,bij,kj->b", v, rho, v.conj()).real
            np.testing.assert_allclose(actual, obs[key], rtol=0, atol=4e-14)


def test_range_control():
    actual = tr.report()
    saved = json.loads(tr.OUT.read_text())
    assert (
        actual["manifest"] == saved["manifest"]
        and actual["settings"] == saved["settings"]
    )
    assert actual["minimum"] > 7.6e-6
    assert abs(actual["minimum"] - saved["minimum"]) < 1e-15
    for pair, row in actual["trials"].items():
        for k, v in row.items():
            if k == "route":
                assert v == saved["trials"][pair][k]
            else:
                np.testing.assert_allclose(
                    v, saved["trials"][pair][k], rtol=0, atol=2e-13
                )
    tests = actual["trials"]
    for p, q in (("21", "2Y"), ("51", "5Y"), ("61", "6Y")):
        assert tests[p]["return_gap"] == tests[q]["return_gap"]
    p = tr.sr.points()
    for h in [tr.sr.H, 0.5]:

        def length(a, b, h=h):
            d = p[a][1] - p[b][1]
            return np.sqrt((1 + h) * d @ d - h * d.sum() ** 2)

        mismatch = (
            length("5", "1") - length("5", "Y") - length("2", "1") + length("2", "Y")
        )
        assert mismatch > 1.24
