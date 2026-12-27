from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import pytest

from . import algebra, chart, fit
from ... import law, reader
from ...motion.chart import links


def test_identification_failures():
    with pytest.raises(ValueError, match="Unresolved"):
        fit.match([(1, 1)], [(1, 1)])
    with pytest.raises(ValueError, match="reciprocal"):
        fit.match([(1, 0, -1)], [(0, -1, 1)])
    with pytest.raises(ValueError, match="Unobserved"):
        fit.dictionary([((0, 0, 0), (0, 0, 0))])
    with pytest.raises(ValueError, match="Incompatible"):
        fit.dictionary([("a", "b"), ("a", "c")])
    with pytest.raises(ValueError, match="span"):
        fit.solve(2, [1, 1], [1, 1])
    with pytest.raises(ValueError, match="Inconsistent"):
        fit.solve(2, [1, 2, 3], [0, 0, 1])


def test_recover_unrestricted():
    # A nonsymmetric response with a zero leading column and unrelated lags.
    model = ((1, 6, 0), (2, 7, 5), (1, 0, 3))
    readings = []
    for first in (6, 1, 5, 3):
        inputs = [first, 7-first, first//2]
        outputs = [fit.response(model, inputs[:k]) for k in range(1, 4)]
        readings.append((inputs, outputs))
    assert fit.recover(3, readings) == model


def test_chart():
    near = law.network.levels()[1][0].across.tolist()
    data = json.loads(Path(__file__).with_name("chart.json").read_text())
    pairs = data["contacts"]
    assert pairs == list(links(near))
    matrices = list(algebra.response(near, 11))
    digest = sha256(b"".join(x.to_bytes(10, "little") for m in matrices for x in m))
    assert digest.hexdigest() == data["response"]
    assert dict(chart.compare(pairs, matrices)) == dict(data["timing"])
    assert data["errors"] == [[0, 0], [44526, 46932], [0, 91947]]
    matrices[-1][0] ^= 2
    with pytest.raises(ValueError, match="Asymmetric"):
        chart.compare(pairs, matrices)


def test_another_release():
    near = law.network.levels()[1][0].across.tolist()
    wiring = reader.wiring(near)
    data = law.turn.record(1, law.settle(1, 45630000, "echo"))
    reader.turn.validate(data, 1)
    trips, turns = chart.measure(wiring, data["books"])
    matrices = list(algebra.response(near, 11))
    for r in range(11):
        assert fit.response(matrices, [fit.parity(t) for t in trips[:r+1]]) == turns[r]
        for h, row in enumerate(trips[r]):
            assert list(chart.slots(data["books"][h][r+1][0])) == law.alternate(row)


def test_isotropic_blind_pairs():
    for level in (0, 1):
        near = law.network.levels()[level][0].across.tolist()
        first, divisors = algebra.walk_divisors(near)
        assert divisors == ({1: 320, 2: 60, 6: 20},
                            {1: 4400, 2: 1800, 4: 180, 12: 20})[level]
        assert sum(v for k, v in divisors.items() if not k % 2) == (80, 2000)[level]
        assert all(k % 5 for k in divisors)
        assert all(k % 7 for k in first)
        if level:
            assert all(any(k % m == 0 for k in divisors) for m in range(2, 5))
            assert all(any(k % m == 0 for k in first) for m in range(2, 7))
        distances = [algebra.distances(near, h) for h in range(len(near))]
        shortest = Counter()
        for h, dist in enumerate(distances):
            ways = Counter({h: 1})
            for x in sorted(dist, key=dist.get):
                for j in near[x]:
                    if dist[j] == dist[x]+1:
                        ways[j] += ways[x]
            shortest.update(ways.values())
        assert shortest == first
