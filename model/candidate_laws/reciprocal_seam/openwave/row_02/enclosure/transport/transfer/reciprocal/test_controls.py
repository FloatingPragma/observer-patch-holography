"""Check the gain without the calibration loop and the held gap under signed pilots."""

import cmath
import json

import pytest

from . import measure as m

SOURCE = json.loads(m.opening.OUT.read_bytes())["source"]
CHARTS = json.loads(m.OUT.read_bytes())["preparations"]


@pytest.mark.parametrize("row", CHARTS, ids=lambda row: str(row["mask"]))
def test_same_endpoints_different_paths(row):
    """The stationary distance cancels between bookings with the same endpoints."""
    device = m.Instrument(SOURCE, row["mask"])
    short = row["bank"]["pairs"]["15"]
    assert short["path"] == [1, 0, 5] and short["write_squared"] == 32
    long, squared = device.pair((1, 2, 3, 4, 5), (0, 5, 6))
    assert squared == 64
    assert min(abs(m.xy(r)) for r in long) > 0.8148

    def product(pair):
        a, b = map(m.xy, pair)
        return a * b

    ratio = product(long) / product(short["xy"])
    # With the same prior gain bound 0 < g < 0.02, 2*32*g lies below π.
    gain = -cmath.phase(ratio) / (2 * (squared - short["write_squared"]))
    assert abs(gain - 1 / 108) < 1e-12
    assert abs(gain - m.half_angle(row["bank"]["loop"]) / 54) < 1e-12


@pytest.mark.parametrize("row", CHARTS, ids=lambda row: str(row["mask"]))
def test_held_gap_needs_a_centred_incident_field(row):
    """A common circulation cancels from the product but adds to the phase difference."""
    device = m.Instrument(SOURCE, row["mask"])
    central = m.held_difference(row["held"])
    prices = []
    for sign in (-1, 1):
        biased, squared = device.pair((0, 1, 2), m.SUPPLIERS, bias=sign)
        assert squared == 18
        assert abs(m.half_angle(biased) - m.half_angle(row["held"])) < 1e-12
        # Each of the two forward links carries +3. The incident phase
        # difference is −4*sign*(3+3)/108, read with gain −3/2.
        price = m.held_difference(biased)
        assert abs(price - central - sign / 3) < 1e-12
        prices.append(price)
    assert abs(sum(prices) / 2 - central) < 1e-12
