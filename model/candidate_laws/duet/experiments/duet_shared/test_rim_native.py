"""Free-appointment geometry checks, without the energy analyser."""

from copy import deepcopy
from fractions import Fraction as F
import json

import pytest

from model.candidate_laws.duet.openwave import first_light

from . import echo, flight, rim_field, rim_free_read, rim_native, rim_release


def test_free_enclosures():
    table = rim_native.collect()
    # Independent angular solve with upper hands.
    for r, x in zip(table["upper"], rim_field.profile(False)[1], strict=True):
        assert r[0] < x < r[1]
    assert table["combined"][0][1] < 0.483 and table["combined"][1][0] > 0.322
    x, y = table["common_factors"]
    assert x < 0.624 and y < 0.629
    assert table["independent_bounds"][0][1] > 0.71
    # Lower bound on the centred prediction at distance one.
    w = F(382, 1000)
    assert (1 - 2 * (w - w**3 / 3 + w**5 / 5 + F(1, 3)) / F(314, 100)) / F(
        87268, 100000
    ) > F(636, 1000)
    assert first_light.rates(13, 2)[0] > first_light.rates(14, 2)[1]


@pytest.mark.parametrize("law", flight.LAWS)
def test_no_bookings(tmp_path, law):
    (tmp_path / law).mkdir()
    r = rim_release.release(tmp_path, (law, (1, 0), 261273419))
    r = json.loads(flight.encode(r))
    row = rim_free_read.review(tmp_path, r)
    raw = echo.packet(tmp_path, r)
    assert rim_release.observed(list(reversed(raw))) == (row[1], row[2])
    assert rim_free_read.counts(raw[::-1]) == row[3]
    bad = deepcopy(raw)
    bad[0][2] ^= 1
    with pytest.raises(AssertionError):
        rim_free_read.replay(r, bad)


def test_stopped_clock():
    from math import exp

    rate = 13 / 18
    ratio = rim_free_read.log_e
    assert ratio(0, 0, rate) == 0
    for l, f in ((0, 1), (12, 0), (7, 9), (34, 19)):
        e = exp(ratio(l, f, rate))
        after = rate * exp(ratio(l + 1, f, rate))
        after += (1 - rate) * exp(ratio(l, f + 1, rate))
        assert after == pytest.approx(e)
    assert ratio(130, 50, rate) < 0 < ratio(130, 50, 0.5)
