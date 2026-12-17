"""The detector decoder gets no list of phase angles or arm intensities."""

import json
from math import asin, sin

import numpy as np
import pytest

from . import free_phase as fp
from . import wave

KNOBS = [0.4, 2.3, 4.7, 1.56]


def test_unknown_angle_reference():
    reg = wave.registration()
    prior = json.loads(wave.OUT.read_text())
    assert prior["registration"] == reg
    for arm in prior["arms"]:
        guide = wave.Guide(reg, arm["field"])
        for scan in arm["measurements"][1:]:
            k = scan["launch"]
            p = fp.observe(guide, k, KNOBS, 0.71)
            off = fp.observe(guide, k, KNOBS, 0.71, compensate=False)
            freq, d = scan["omega"], arm["gap"]
            for n in [1, 2]:
                assert abs(fp.held(p, n) - p[:, 3, n].mean()) < 1e-12
                assert abs(fp.held(off, n) - off[:, 3, n].mean()) > 4e-7
                sign, bound = fp.check(p, n)
                assert sign == 1 and bound < 3.5e-6
            # The first return fixes the branch. Use the second for accuracy.
            angle = asin(bound * sin(2 * (freq + d + 1e-6))) / 2
            assert angle < 3.6e-7
            lo = (freq - 4e-7) ** 2 / (
                (d + 8e-8) ** 2 + (0.5 + 2e-9) * (abs(k) + 4e-8) ** 2
            )
            hi = (freq + 4e-7) ** 2 / (
                (d - 8e-8) ** 2 + (0.5 - 2e-9) * (abs(k) - 4e-8) ** 2
            )
            if abs(k) < 0.2:
                assert 1 - 0.00026 < lo <= hi < 1 + 0.00026
            else:
                assert hi < 1 - 0.0048


def test_randomized_settings_and_unmatched_references():
    g = wave.Guide(wave.registration(), -1)
    # Dark first setting, no division by a dark rate.
    p = fp.observe(g, 0.1, [np.pi, 0.2, 1.0, -2.1], 1)
    assert p[:, 0, 0].max() < 1e-24
    assert fp.check(p, 1)[1] < 1e-5
    r = fp.observe(g, 0.1, KNOBS, 0.71)
    blend = 0.75 * r + 0.25 * p
    assert fp.check(blend, 1)[1] < 1e-5
    assert abs(fp.held(blend, 1) - blend[:, 3, 1].mean()) < 1e-12
    with pytest.raises(ValueError, match="visibility"):
        fp.check(p[:, [1, 1, 1]], 1)
    # An unknown reference which drifts between fresh stops mimics a carrier slip.
    skew = r.copy()
    for n in (1, 2):
        changed = fp.observe(g, 0.1, np.array(KNOBS) - n * 0.1, 0.71)
        skew[:, :, n] = changed[:, :, n]
    assert abs(fp.held(skew, 1) - skew[:, 3, 1].mean()) > 0.001
