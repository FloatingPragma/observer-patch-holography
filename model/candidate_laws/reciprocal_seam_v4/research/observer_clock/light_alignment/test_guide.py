"""Check the two-home clock transfer, propagation and price ambiguities."""

from itertools import product

import numpy as np
import pytest

from ....openwave.row_27 import turn_clock
from . import alignment as a, guide as g


def test_separated_stop_bound():
    # Build every comparison graph relative to the reference.
    # An equal nonzero increment cannot give a cycle on an interval.
    minimum = 32
    for stride, origin, option in product((1, 2), range(25), a.OPTIONS):
        x, v = option
        if option == (origin, stride):
            continue
        edges = [(stride*n, x-origin+v*n) for n in range(32) if stride*n != x-origin+v*n]
        assert len(edges) >= 31
        used = set()
        count = 0
        # Both endpoints of an edge increase. Earliest first gives a matching.
        for i, j in edges:
            if i not in used and j not in used:
                count += 1
                used.update((i, j))
        minimum = min(minimum, count)
    assert minimum == 16
    assert g.FALSE*99**(16*g.COPIES)*1000 < 100**(16*g.COPIES)


def test_rates_and_labels_on_both_clocks():
    data = g.run()
    original = turn_clock.report()
    assert data["manifest_sha256"] == original["manifest_sha256"]
    assert data["holders"] == original["holders"]
    for row, prior in zip(data["cases"], original["phases"], strict=True):
        assert row["field"] == prior["f"]
        for registration in row["registration"]:
            assert registration["correct"] and registration["frozen"]
            assert registration["damaged"] == 0
            counts, contrasts = zip(*registration["observed"], strict=True)
            assert list(counts) == prior["first_write"] == [4, 2, 2, 4]
            assert np.max(abs(np.array(contrasts)-prior["contrast"])) < 1e-12
            assert np.max(abs(np.array(contrasts)-row["predicted"]["forecast"])) < 1e-12
        for key in ("delta", "inverse_curvature"):
            a0, b0 = row["intervals"]["contact"][key]
            a1, b1 = row["intervals"]["waves"][key]
            assert a1 < a0 < row["predicted"][key] < b0 < b1
        assert abs(row["predicted"]["inverse_curvature"]-
                   row["measured"]["inverse_curvature"]) < 2e-8
    with pytest.raises(ValueError):
        g.readout({1: [(2, 2), (3, 2)]}, {})


def test_extra_price_and_reversed_exterior():
    links = g.waves.wiring(False)
    s, ix, _ = g.waves.short.alternating(links, -1, g.waves.PATH)
    before = g.prices(s, ix)
    shifts = [0]*10
    signal = g.signal(s, ix, shifts)
    angles = g.band(s, ix)["angles"]
    s.electric += .413
    after = g.prices(s, ix)
    for key in ("p", "odd", "detuning", "delta", "inverse_curvature"):
        assert abs(before[key]-after[key]) < 1e-12
    assert max(abs(signal[j][n]-x) for j, panel in g.signal(s, ix, shifts).items()
               for n, x in panel.items()) < 1e-12
    assert np.max(abs(np.array(angles)-g.band(s, ix)["angles"])) < 1e-12
    other, indices, _ = g.waves.short.alternating(links, -2, g.waves.PATH)
    reverse = g.prices(other, indices)
    assert abs(reverse["delta"]-before["delta"]) < 1e-12
    assert abs(reverse["detuning"]+before["detuning"]) < 1e-12
