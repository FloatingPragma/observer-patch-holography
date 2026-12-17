import json
from pathlib import Path

import numpy as np

from ..journey.test_readings import assert_same
from . import fixed as f


def test_replay():
    assert_same(
        f.run(), json.loads(Path(f.__file__).with_name("fixed.json").read_text())
    )


def test_constant():
    for t in np.linspace(0, 1, 257):
        assert abs(f.residual(t, f.bias(t))) < 1e-13
        h = 1e-5
        second = (f.bias(t + h) + f.bias(t - h) - 2 * f.bias(t)) / h**2
        assert abs(0.5 * t * (1 - t) * second - f.correction(t)) < 1e-4
