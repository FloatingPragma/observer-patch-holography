"""One terminal question, matched delays and controls on the same guide."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
import pytest

from . import end_watch as e


def test_full_phase_check():
    current = e.report()
    record = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
    assert current.keys() == record.keys()
    for key in current.keys() - e.LOW.keys():
        assert current[key] == record[key]
    for arm in e.LOW:
        for key in ("terminal", "centre", "split_overlap"):
            np.testing.assert_allclose(
                current[arm][key], record[arm][key], atol=3, rtol=0
            )
        assert current[arm]["split_rate_floor"] == pytest.approx(
            record[arm]["split_rate_floor"], abs=1e-12, rel=0
        )
        assert max(current[arm]["terminal"]) / e.s.UNIT + 0.001 < 0.0715
        assert current[arm]["split_rate_floor"] - 0.001 > 0.0715
    w = 3.1e-5
    assert e.SEPARATION * w - 2 * e.CROSS * sqrt(w) > 1e-6
    assert 0.008564 - 1e-5 - 4 * sqrt(w) / 3 > 0.001


def test_unresolved_pair_is_rejected():
    for gap in (0, 1e-8):
        with pytest.raises(ValueError, match="unresolved"):
            e.gaps(np.array([1, np.exp(1j * gap)]), np.full(2, 1.1e-10))


def test_without_delay_an_actual_split_mimics_the_end():
    g = e.s.profile.source.guide(False)
    ref = json.loads(e.s.profile.METER.read_bytes())
    for name, label in (("N", 4), ("P", 5)):
        v = e.s.profile.line(g, ref, name, label)[0][:, None]
        reset = (v.reshape(-1, 5)[:, None, :] * g.det[None, :, None]).reshape(-1, 5)
        check = g.data[0][:, 0] == 9 - label
        for layer in e.s.LAYERS[:3]:
            p, r = (e.s.rates(x)[check].sum() for x in (v, reset))
            assert abs(p - r) < 1e-12 and p < 0.0715
            gate = g.layer(layer)
            v, reset = gate @ v, gate @ reset
