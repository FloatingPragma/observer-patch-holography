"""Check unwrapped advances with no link duration or remote detector in the reader."""

from math import hypot, pi

import numpy as np
import pytest

from ..sector import Law
from .echo import journey, long_visit
from .route_clock import Reference, predict


def covered(band, value):
    assert band.low <= value <= band.high


@pytest.mark.parametrize("block,cost", [("colour", 4), ("weak", 6)])
def test_two_paths_withheld_from_the_exchange_clock(block, cost):
    for scale in (0.75, 1):
        times = tuple(scale * t for t in (0.68, 0.56, 0.70, 0.44, 0.63))
        data = journey(block, pulses=times)
        arrival = data["prediction"]
        covered(arrival.signed, data["withheld"])
        covered(arrival.rate_ratio, hypot(cost, 1))
        covered(arrival.contrast, 1 / (cost**2 + 1))
        assert len(arrival.histories) == 2
        for path, length in zip(arrival.histories, (2.01, 2.31), strict=True):
            covered(path.advance, 2 * hypot(cost, 1) * length * scale)
    # Changing J relative to the port oscillator after calibration violates
    # the forecast. Recalibration on the same changed law restores it.
    changed = Law(hop=0.93)
    trial = journey(block, changed, reference_law=Law())
    assert trial["withheld"] > trial["prediction"].signed.high + 1e-3
    matched = journey(block, changed)
    covered(matched["prediction"].signed, matched["withheld"])


def test_paired_clocks_resolve_a_branch_left_open_by_one_instrument():
    previous = None
    for extra in range(4):
        reports = long_visit(extra)
        weak = reports["weak"]
        if previous is not None:
            assert np.max(abs(np.array(weak["links"]) - previous)) < 1e-12
        previous = np.array(weak["links"])
        with pytest.raises(ValueError, match="2 exchange branches on 16 to 12"):
            predict(weak["reference"], weak["links"], 0, 12, 1e-5,
                    empty_means=weak["empty"], limit=8)
        for block, cost in (("colour", 4), ("weak", 6)):
            data = reports[block]
            arrival = data["joint"]
            covered(arrival.signed, data["withheld"])
            covered(arrival.histories[0].advance, 2 * hypot(cost, 1) * (2.01 + extra * pi))
            if extra:
                wrong = data["short_assumption"].signed
                if block == "weak" and extra == 3:
                    assert data["withheld"] < wrong.low - 1e-5
                else:
                    assert data["withheld"] > wrong.high + 1e-5


def test_neither_bank_resolves_any_link_alone_over_the_wider_range():
    err = 5e-6
    data = long_visit(1, limit=64, error=err)
    assert data["colour"]["joint"].alternatives == [3, 2, 3, 3, 2]
    assert data["weak"]["joint"].alternatives == [4, 3, 3, 3, 3]
    for row in data.values():
        covered(row["joint"].signed, row["withheld"])
    # A twofold increase in input error leaves a tie even with both banks.
    with pytest.raises(ValueError, match="2 exchange branches on 0 to 4"):
        long_visit(1, limit=64, error=2 * err)


def test_finite_resolution_rejects_missing_repeated_or_ambiguous_routes():
    data = journey("colour")
    local, links = data["reference"], data["links"]
    with pytest.raises(ValueError, match="fresh"):
        predict(local, links * 2, 0, 12)
    with pytest.raises(ValueError, match="Missing"):
        predict(local, links, 0, 12, empty_means=[], limit=2)
    with pytest.raises(ValueError, match="branches"):
        long_visit(1, limit=2)
    assert predict(local, links[::-1], 0, 12).signed.high == 0


def test_perturbing_all_inputs_covers_the_withheld_response():
    data = journey("weak")
    ref = data["reference"]
    rng = np.random.default_rng(16)
    error = 1e-5
    for _ in range(50):
        a, b, p = rng.uniform(-error, error, 3)
        reference = Reference(ref.empty_once + a, ref.empty_twice + b, ref.split + p)
        links = [(x, y, v + rng.uniform(-error, error)) for x, y, v in data["links"]]
        covered(predict(reference, links, 0, 12, error).signed, data["withheld"])
