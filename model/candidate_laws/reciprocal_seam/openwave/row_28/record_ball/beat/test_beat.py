"""Controls for the timing comparison. No disk mount or Collider checkout needed."""

import json
from math import cos, sin, sqrt, pi

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.beat import (
    measure as m,
)


def test_record():
    d = json.loads((m.HERE / "record.json").read_bytes())
    assert m.record() == d
    assert d["archived_hand_contacts"] == [[1597151106, 1597151107]]
    assert d["predicted_Z_3"] == d["observed_Z"][3] == 0
    assert abs(d["inferred_step"] - pi / 6) < 1e-9
    assert abs(d["predicted_hand_1"] - d["normalized_hand"][1]) < 1e-9


def test_different_beat_and_orientation():
    # The first three signs choose a frequency, not a direction.
    for t in (pi / 6, pi / 9, 0.17):
        z, n = m.chain(t).T
        angle, hand, end = m.decode(z)
        np.testing.assert_allclose(
            [angle, hand, end], [t, sin(t), cos(3 * t)], atol=1e-13, rtol=0
        )
        backward = m.chain(2 * pi - t)
        np.testing.assert_allclose(backward[:, 0], z, atol=1e-13, rtol=0)
        np.testing.assert_allclose(backward[:, 1], -n, atol=1e-13, rtol=0)


def test_erasure_keeps_local_sign_and_breaks_next_forecast():
    clean = m.chain(m.STEP)
    erased = m.chain(m.STEP, erase_at=2)
    np.testing.assert_allclose(clean[:3, 0], erased[:3, 0], rtol=0, atol=1e-14)
    assert erased[2, 1] == 0
    assert abs(erased[3, 0] - sqrt(3) / 4) < 1e-13
    assert abs(m.decode(erased[:, 0])[2] - erased[3, 0]) > 0.43


@pytest.mark.parametrize("field", ["clicks", "exposure"])
def test_reject_edited_readout(field):
    data = json.loads(m.PARENT.read_bytes())
    raw = json.loads(m.ARCHIVE.read_bytes())
    raw["selected"][2][field][0] += 1
    with pytest.raises(AssertionError):
        m.archive_check(data, raw)
