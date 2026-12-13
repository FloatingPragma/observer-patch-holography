"""Compare all four switches to two local readings, including signs."""

import json
from pathlib import Path

import numpy as np

from . import switch_signed as s


def test_cycle_work():
    data = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    s.verify(s.read(), data)
    assert data["lines"] == [30, 28]
    assert data["isolated"] == data["launch"]
    delta = (np.array(data["joined"]) - np.array(data["launch"])) / data["unit"]
    assert np.all(delta[:, [4, 6]] == 0)
    electric = delta[:, :4] @ np.array([0, 1, 9, 16]) / 108
    exchange = np.pi * delta[:, 5] / 2
    total = np.array(data["switches"]).sum(0) / data["unit"]
    np.testing.assert_allclose(total, delta[:, -1], rtol=0, atol=4e-10)
    np.testing.assert_allclose(total, electric + exchange, rtol=0, atol=4e-10)
    assert 0.025 < electric[0] < 0.026 and 0.010 < electric[1] < 0.011
    assert -0.423 < total[0] < -0.421 and 0.189 < total[1] < 0.191
    # Absolute error .001 on each local probability, at both stops.
    error = 2 * 0.001 * (26 / 108 + np.pi / 2)
    assert min(electric) > error and min(-total[0], total[1]) > error
