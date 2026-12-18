"""Check the first echo against the generator, a direct path and finite counts."""

import json
from pathlib import Path

import numpy as np
import pytest

from .....seeded_replay import check_draws
from .. import clocks
from . import audit, echo, experiment, read


def test_replay():
    data = experiment.experiment()
    saved = json.loads(Path(__file__).with_name("counts.json").read_bytes())
    check_draws(saved, data, "0eded63d3f3129f7df166ba6076582ac502d6d8e4585334b6ad01051433cc7a4")
    banks, marginals, neutral, rows = audit.audit(data)
    assert (banks, marginals, neutral) == (756, 2112, 144)
    assert len(rows) == 72
    for name in ("sign", "absorbed", "active"):
        assert sum(r[2] for r in rows if r[1] == name) == 96
    assert max(r[3] for r in rows) < .146
    assert max(r[4] for r in rows if r[1] != "active") < .032
    assert max(r[5] for r in rows if r[1] != "active") < .043
    for trip, run in zip(echo.routes(), data["runs"], strict=True):
        assert (run["k"], run["sender"], run["mirror"]) == (trip.k, trip.sender, trip.mirror)
        for stamps, readings in zip(trip.events(), run["clocks"], strict=True):
            assert tuple(audit.date(trip.k, x) for x in readings) == stamps
        for mark, bank in zip((5, 1, 4), run["banks"], strict=True):
            d = read.first(bank["scan"])
            assert d == len(trip.path)-1
            cases = [(None, bank["scan"][d-1], bank["absorbed"])]
            cases.extend((n, b["sign"], b["absorbed"]) for n, b in enumerate(bank["changes"], 2))
            for n, sign, absorbed in cases:
                truth = echo.direct(trip, trip.prepare(mark, n), mark)
                for observation in (read.fringe(sign), read.fringe(absorbed, absorb=True)):
                    assert abs(observation.z-truth) < observation.error


@pytest.mark.parametrize("mark", [1, 4, 5])
def test_direct(mark):
    for trip in echo.routes():
        d = len(trip.path)-1
        for n in (None, *range(2, d+1)):
            sector = trip.prepare(mark, n)
            gates = tuple(echo.operators(sector))
            reference = tuple(echo.operators(sector, generator=True))
            np.testing.assert_allclose(gates, reference, rtol=0, atol=1e-13)
            for k in (range(1, d+1) if n is None else [d]):
                direct = echo.direct(trip, sector, mark) if k == d else 0
                for absorb in (True, False):
                    p = echo.questions(trip, gates, k, absorb=absorb)
                    z = read.fringe(p, absorb=absorb, trials=1).z
                    assert abs(z-direct) < 1e-13
            p = echo.questions(trip, gates, d, copied=True)
            assert np.max(abs(p-p[0, 0])) < 1e-13


def test_reader():
    # Keep every alias, including for a negative work shift, and avoid resolving a blank.
    a = read.Fringe(1, 1e-6)
    b = read.Fringe(np.exp(1j*7), 1e-6)
    pair = [[0, 0], [0, 6]]
    bounds = read.infer(b, a, pair)
    assert bounds == read.infer(a, b, pair[::-1])
    assert len(bounds) == 5
    assert any(lo <= 21 <= hi for lo, hi in bounds)
    assert read.infer(read.Fringe(0, .1), a, pair) == [(0., 90.)]
    assert read.infer(a, b, [[0, 1], [0, 1]]) == []
    with pytest.raises(ValueError):
        read.fringe([[1, 2], [4, 5]])
    assert clocks.COPIES == 2**20
