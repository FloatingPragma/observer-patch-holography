"""Check the decoded colour frequencies against the registered release."""

import json
from fractions import Fraction
from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import expm

from ... import dynamics as v5
from . import return_test as rt


def test_census():
    data = rt.report()
    assert data == json.loads((rt.HERE / "returns.json").read_text())
    table = data["end_return_per_length"]
    assert sum(sum(t.values()) for t in table.values()) == 678
    assert {k: v for k, v in table.items() if "1" in v} == {
        "2": {"1": 32},
        "4": {"1": 62},
    }
    assert table["5"] == {"176069/2097152": 82}
    assert Fraction(data["least_two_stop_gap"]) == Fraction(1, 2)


@pytest.mark.parametrize("order", list(permutations(range(3))))
def test_every_four_home_start(order):
    edges = [(i, i + 1) for i in order]
    for start in range(4):
        labels = [1] * 4
        labels[start] = 2
        initial = v5.primary(labels, edges, [0] * 3)
        sector = v5.Sector(edges, dict(enumerate(labels)), (0,) * 3)
        period = len(sector.layers)
        for t, (_, _, home, gap) in enumerate(rt.records(4, order, start)):
            stop = t * period
            d = v5.distribution(v5.release(initial, edges, stop))
            assert all(w.count(2) == 1 and not any(e) for w, e in d)
            p = d[tuple(labels), (0,) * 3]
            np.testing.assert_allclose(
                [p, 1 - sum(v**2 for v in d.values())],
                [float(home), float(gap)],
                atol=7e-14,
                rtol=0,
            )
        first = next(
            i
            for i, layer in enumerate(sector.layers, 1)
            if any(start in edges[k] for k in layer)
        )
        split = v5.release(initial, edges, first)
        # Calling release again would reset a partly completed period.
        # Keep a separate column for each distinct unread location report.
        columns = np.zeros((4, 4), complex)
        for (word, _, _), amp in split.items():
            i = sector.words.index(word)
            columns[i, i] = amp
        for layer in (sector.layers * 12)[first:]:
            columns = expm(-1j * sector._generator(layer)) @ columns
        assert abs(columns[0].sum()) ** 2 == pytest.approx(1, abs=7e-14, rel=0)
        assert sum(abs(columns[0]) ** 2) == pytest.approx(0.5, abs=7e-14, rel=0)
        if order == (0, 1, 2) and start == 0:
            reset = v5.release(split, edges, period * 12 - first)
            assert v5.distribution(reset)[tuple(labels), (0,) * 3] < 0.999
