"""Check the front and the change of pulse shape on the same release."""

from fractions import Fraction as F
import json

import numpy as np

from . import middle_guide as m
from . import probe_change as p


def test_receipt_and_disabled_sends():
    got = m.report()
    assert json.loads(m.OUT.read_bytes()) == got
    assert m.f.CODE == ((), (10,), (11,), (12,), (13,))
    assert got["trials"][5]["echo_and_next_two"]["D"] == ["1/16", "1/32", "15/1024"]
    for d in range(1, 6):
        for sends in ((), (0,), (2,)):
            assert not m.outbound(d, sends) and not m.outbound(-d, sends)
        opposite = got["trials"][d + 4]
        assert (opposite["arrivals"], opposite["echo"]) == ([d, d + 2], 3 + 2 * d)
        row = got["trials"][d - 1]
        assert (row["arrivals"], row["echo"]) == ([d + 1, d + 3], 4 + 2 * d)
        taps = row["echo_and_next_two"]
        assert F(taps["D"][0]) == F(taps["blank"][0]) == F(1, 2 ** (3 * d + 1))
        assert (F(taps["D"][2]) > F(taps["blank"][2])) == (d == 1)


def test_nearest_relay_from_independent_marker_amplitudes():
    # At one link, the first answer clears the first marker before the second send.
    for arm, third in ((None, 64), (p.guide.D, 103)):
        x = p.advance(p.launch(arm), 0, 1)
        for start in (1, 3):
            assert not x[7].any()
            x[:, 7], x[:, p.EMPTY] = x[:, p.EMPTY].copy(), 0
            x = p.advance(x, start, start + 1)
            x[:, np.arange(p.SIZE + 1) != 8] = 0
            if start == 1:
                x[:, p.EMPTY], x[:, 8] = x[:, 8].copy(), 0
                x = p.advance(x, 2, 3)
        assert np.vdot(x, x) == 1 / 4
        for count, want in enumerate((0, 256, 128, third), 5):
            x = p.advance(x, count - 1, count)
            assert np.vdot(x[:, 7], x[:, 7]) == want / 4096
    # Half of the normalized lag centroid, differentiating at the blank.
    assert F(39 * (2 * 256 + 128), 2 * (256 + 128 + 64) ** 2) == F(195, 3136)
