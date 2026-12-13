"""Controls on the extra contact rotation and two readout bases."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import signal


def test_signal():
    fixed = json.loads(Path(signal.__file__).with_suffix(".json").read_bytes())
    check(signal.read(), fixed)
    assert abs(fixed["endpoint_contrast"]) > 0.00279
    assert fixed["marked_contrast"] > 0.101
    for report in fixed["reports"]:
        assert report["next_move_if_monitored"] > 0.33
        assert abs(report["odd"] - 13 / 30) < 1e-12
        # An unread colour copy destroys the private relative sign.
        for sign in (1, -1):
            v = np.array([1, sign]) / np.sqrt(2)
            assert abs(v @ np.diag(v**2) @ v - 0.5) < 1e-14
