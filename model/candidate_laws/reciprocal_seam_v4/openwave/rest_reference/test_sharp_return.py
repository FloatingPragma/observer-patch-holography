"""A fresh copy at each return. No position read between launch and stop."""

from itertools import product
import json

import numpy as np
import pytest

from . import sharp_return as s


def test_menu_and_earliest_stop():
    prior = json.loads(s.OUT.read_bytes())
    new = s.report()
    assert new["manifest"] == prior["manifest"] == s.b.sg.PIN
    assert len(new["tests"]) == len(prior["tests"]) == 108
    assert max(new["minimum_separation"][:4]) < 1e-13
    assert new["minimum_separation"][4] > 5.50e-6
    assert new["minimum_separation"][5] > 2.695e-5
    for a, b in zip(new["tests"], prior["tests"], strict=True):
        np.testing.assert_allclose(a["rates"], b["rates"], rtol=0, atol=1e-12)
        assert abs(a["phase_check"] - b["phase_check"]) < 1e-12
        assert a["error"] < 1e-12 and abs(a["gap"] - b["gap"]) < 1e-12
        pattern, field = a["key"].split("_")
        assert {"uniform": 2, "balanced": 4, "insert": 6}[pattern] == a["period"]
        assert abs(6 * int(field) + 9) == a["strength"]
        for stop, sign in product((5, 6), (-1, 1)):
            trial = s.predict(a["rates"][stop - 1] + sign * s.EPS, new["menu"], stop)
            assert (trial["n"], trial["strength"]) == (a["period"], a["strength"])
        if pattern != "uniform":
            for i in range(4):
                with pytest.raises(ValueError):
                    s.predict(a["rates"][i], new["menu"], i + 1)
    with pytest.raises(ValueError):
        s.predict(0.6, new["menu"])


def test_equal_transfer_and_phase_control():
    for a in json.loads(s.OUT.read_bytes())["tests"]:
        r, w = a["rates"][1:4:2]
        for j, k in product((-1, 1), repeat=2):
            h = s.invert(r + s.EPS * j, w + s.EPS * k)
            if a["period"] == 2:
                assert abs(h["half_gap"] - a["held"] / 2) < 3.04e-7
                assert abs(h["plus"] - a["phase_check"]) < 2e-8
                assert h["opposite"] > 0.498 and h["plus"] < 0.00141
            else:
                assert h["cosine"] > 1.000248
                assert "half_gap" not in h


def test_electric_writes_at_each_launch():
    data = json.loads(s.b.sg.INPUT.read_bytes())
    for src in data["sources"]:
        seats = src["path"][-8:]
        for row in src["settings"]:
            sector, order = s.b.sg.guide(src, row)
            forward = row["wire"]["segment_fields"][-7:]
            for i, index in enumerate(order):
                for (left, right), value in zip(
                    sector.edges, sector.fluxes[index], strict=True
                ):
                    j = seats.index(left)
                    assert right == seats[j + 1] and value == forward[j] + 3 * (j < i)


def test_common_phase_and_wait():
    src = json.loads(s.b.sg.INPUT.read_bytes())["sources"][0]
    stops = {}
    for row in src["settings"]:
        sector, order = s.b.sg.guide(src, row)
        h = [sector._generator(layer)[np.ix_(order, order)] for layer in sector.layers]
        initial = np.eye(8)[4]
        states = np.stack((initial, initial), axis=1).astype(complex)
        values = []
        for j in range(7):
            for i, offset in enumerate((0, 2.37)):
                u = s.expm(-1j * (h[j % 2] + np.eye(8) * offset))
                states[:, i] = u @ states[:, i]
            np.testing.assert_allclose(
                abs(states[:, 0]) ** 2, abs(states[:, 1]) ** 2, rtol=0, atol=1e-13
            )
            values.append(abs(states[4, 0]) ** 2)
        stops[row["pattern"], row["f"]] = values
    for pattern, f in product(("uniform", "balanced", "insert"), (-1, 0)):
        a, b = stops[pattern, f], stops[pattern, -3 - f]
        np.testing.assert_allclose(a[:6], b[:6], rtol=0, atol=1e-13)
        assert abs(a[6] - b[6]) > 1e-4
