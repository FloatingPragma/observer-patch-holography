"""Mathematical controls and a backward check of all archived excursions."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest
from . import coverage, tours


def test_space_and_delay_cancellation():
    # Enclose distances on a radius-14 equatorial triangle, centre, poles.
    assert 1732**2 < 3 * 10**6 < 1733**2
    assert 1414**2 < 2 * 10**6 < 1415**2
    d = {}
    for a, b in tours.PAIRS:
        if b < 3:
            lo, hi = Q(1732, 1000), Q(1733, 1000)
        elif a < 3 and b > 3:
            lo, hi = Q(1414, 1000), Q(1415, 1000)
        else:
            lo = hi = 1 if a == 3 or b == 3 else 2
        d[a, b] = (14 * lo, 14 * hi)
    expected = None
    for delays in ((0, 0, 0, 0, 0, 0), (900, 1, 50, 0, 204, 5)):
        # Anchor at the centre (index 3). Relay waits need not be small.
        table = {}
        for (a, b), (lo, hi) in d.items():
            bias = 7 + sum(14 + delays[i] for i in (a, b) if i != 3)
            table[a, b] = (bias + lo - 1, bias + hi + 1)
        found = tours.margins(table)
        assert len(found) == 18 and min(found.values()) == Q(438, 1000)
        if expected is not None:
            assert expected == found
        expected = found
    assert tours.repeated([table] * 10) == Q(1, 1024)
    missed = dict(table)
    missed[0, 1] = None
    assert tours.repeated([table] * 9 + [missed]) == Q(11, 1024)
    del missed[0, 1]
    with pytest.raises(ValueError):
        tours.margins(missed)


def test_which_delay_breaks_the_conclusion():
    # Exact Manhattan distances on a planar 2-by-3 grid with O = 0.
    def d(a, b):
        return abs(a % 3 - b % 3) + abs(a // 3 - b // 3)

    table = {}
    cheating = {}
    for a, b in tours.PAIRS:
        v = d(0, a) + d(a, b) + d(b, 0)
        table[a, b] = (v, v)
        # Inject itinerary-dependent latency at the answering equipment.
        f = v + 10 * (a // 3 == b // 3)
        cheating[a, b] = (f, f)
    assert min(tours.margins(table).values()) <= 0
    assert min(tours.margins(cheating).values()) > 0


def backwards(words, peers):
    """Start from each non-single close and walk the matched slots backwards."""
    for t in range(1, len(words)):
        for end in np.flatnonzero(words[t, :, -1] // 3 % 3 != 1).tolist():
            h, slot, moved = end, 2, False
            while slot >= 0:
                c = int(words[t, h, slot])
                if c % 3 != 1:
                    break
                if c // 27 == 1:
                    peer = int(peers[t, h, slot])
                    slot = peers[t, peer].tolist().index(h)
                    h, moved = peer, True
                slot -= 1
            else:
                yield (t, h), (end, moved)


def test_archive():
    saved = json.loads((coverage.HERE / "coverage.json").read_bytes())
    assert saved == coverage.report()
    for key, row in saved["starts"].items():
        words, peers, *_ = coverage.packet.read(key)
        links = dict(coverage.steps(words, peers))
        assert dict(backwards(words, peers)) == links
        assert not row["close"]["pass_necessary"]
        assert row["extra_write"]["maxima"]["trips"] < 15
        if key == "L3-1573001":
            assert row["close"]["busiest"]["home"] == 96
            for t, path in enumerate(
                ((96, 320), (320, 1248, 592), (592, 144, 96)), 188
            ):
                assert coverage.paths.launch(words[t], peers[t], t, path[0]) == (
                    t,
                    -1,
                    path,
                )
            assert any(
                h == 96 and (t, u) == (188, 191) and seen == {320, 592}
                for h, t, u, seen, _ in coverage.excursions(links)
            )
