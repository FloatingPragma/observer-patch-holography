"""Check the cuts against both earlier data and the exact pulse.
Only these tests see the settings used to produce the records.
"""

from copy import deepcopy
from fractions import Fraction as Q

import pytest

from . import seam_cuts as cut
from . import seam_cuts_source as readings
from . import seam_flight_audit as audit
from . import seam_ranges_source as source
from .test_motion import same, saved

RAW = saved("seam_cuts_source")
EARLIER = saved("seam_ranges_source")
READ = saved("seam_cuts")


def test_surface_and_exact_pulse():
    assert readings.make() == RAW
    same(cut.make(), READ)
    total = 0
    for j, (pair, row) in enumerate(RAW.items()):
        x, y, a, start = source.CONFIG[pair[0]]
        u, v, b, stop = source.CONFIG[pair[1]]
        if pair.endswith("flip"):
            b = -b
        r2 = (
            Q(169, 16) * ((x - u) ** 2 + (y - v) ** 2 + (x - u) * (y - v))
            + Q(a - b) ** 2
        )
        gain = Q(8 + j % 7, 16)
        old = EARLIER["scans"][pair]
        if pair in cut.HELD:
            i, k = readings.HELD[pair]
            assert row == [old[i - 19], old[k - 19]]
            assert cut.HELD[pair] == Q(i + k, 16)
            samples = list(zip((Q(i, 8), Q(k, 8)), row, strict=True))
        else:
            k, peaks, steps = row
            assert peaks == old[k - 20 : k - 17]
            samples = [(Q(k + p - 1, 8), n) for p, n in enumerate(peaks)]
            for t, left, right in steps:
                samples.extend([(Q(t) - cut.H, left), (Q(t) + cut.H, right)])
            lo, hi = map(Q, READ["order_intervals"][pair])
            d = Q(stop - start, 128)
            assert 0 < lo - d and (lo - d) ** 2 < r2 < (hi - d) ** 2
        for t, n in samples:
            delay = t - Q(stop - start, 128)
            assert delay > abs(a) + abs(b) + 6 * cut.H
            for z in audit.profile(delay, r2):
                assert abs(gain * z - Q(n, source.DIGITS)) < Q(6, 10**11)
            total += 1
    assert total == 604


def test_brackets_suffice_for_two_teams():
    cuts = cut.brackets({k: v for k, v in RAW.items() if k not in cut.HELD})
    assert len(cuts) == 18
    assert (READ["marks_checked"], READ["decided"]) == (308, 270)
    for home in ["L", "R"]:
        p = cut.predict(cuts, home)
        same(p, READ["frames"][home])
        assert p["six_volume"][0] > 4.52
        assert min(s["margin"] for s in p["reserved"].values()) > 0.0395
    assert cut.open_orders(RAW) == {"XY": "later", "YX": "later", "XYflip": "earlier"}


def test_order_only_and_broken_controls():
    # Within each scan a positive gain and an additive offset disappear.
    changed = deepcopy(RAW)
    for k, row in changed.items():
        if k in cut.HELD:
            row[:] = [n + 43 for n in row]
        else:
            row[1] = [n + 43 for n in row[1]]
            row[2] = [[t, a + 43, b + 43] for t, a, b in row[2]]
    assert cut.brackets(changed) == cut.brackets(RAW)
    assert cut.open_orders(changed) == cut.open_orders(RAW)
    changed["XYflip"] = RAW["XY"]
    with pytest.raises(ValueError, match="control"):
        cut.open_orders(changed)
    changed["XY"] = [1, 1]
    with pytest.raises(ValueError, match="Inconclusive"):
        cut.open_orders(changed)
    changed["LR"][2].pop()
    with pytest.raises(ValueError, match="Unresolved"):
        cut.brackets(changed)
