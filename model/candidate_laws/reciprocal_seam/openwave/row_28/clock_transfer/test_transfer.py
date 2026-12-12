"""Independent finite-packet checks of the thermal inversion."""

import json
import math
from fractions import Fraction as Q

from . import read


def test_replay_and_alternatives():
    rec = read.record()
    assert rec == json.loads((read.HERE / "record.json").read_bytes())
    cold, other, warm, held = rec["level1"]["samples"]
    for sample in (cold, other):
        assert sample["beta_interval"][0] > 6
        assert sample["beta_interval"][1] is None
    for sample in (warm, held):
        lo, hi = sample["beta_interval"]
        assert lo < rec["level202"]["beta_forecast"] < hi
        assert sample["clicks"] / read.N - read.ERROR > sample["ground_forecast"]
    low, bright = rec["level1"]["single_line_controls"]
    for control in (low, bright):
        assert abs(control["faces_4_5"] - warm["clicks"] / read.N) < read.ERROR
    assert abs(low["faces_4_7"] - held["clicks"] / read.N) > read.ERROR
    assert abs(bright["faces_4_7"] - held["clicks"] / read.N) < read.ERROR


def test_same_local_moments():
    # A two-line distribution reaches the first two moments. Check both
    # bounds with spectra of differing low-frequency weight.
    for small in (Q(1, 80), Q(3), Q(5)):
        large = 7 + Q(29, 12) / (7 - small)
        p = (large - 7) / (large - small)
        lines = [(small, p), (large, 1 - p)]
        assert sum(t * k**2 for k, t in lines) == Q(617, 12)
        assert 0 < small < large < 9

        def moment(beta):
            return sum(
                t * math.tan(angle / 2) / math.tanh(beta * angle / 2)
                for k, t in lines
                for angle in [math.acos(1 - k / 18)]
            )

        assert 0.48249 < moment(math.inf) < 0.49131
        assert moment(3.2012) > 0.51750
