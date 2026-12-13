"""Independent high-precision angle and alias checks."""

import json
from pathlib import Path

import mpmath as mp

from ...runner import check
from . import branch


def test_probabilities():
    fixed = json.loads(Path(branch.__file__).with_suffix(".json").read_bytes())
    check(branch.read(), fixed)
    with mp.workdps(60):
        g = mp.pi / 4
        chi = mp.mpf(1) / 108
        w = mp.sqrt(g * g + (chi / 2) ** 2)
        p = (g * mp.sin(w) / w) ** 2
        o = (1 - chi * p / g) / 2
        assert abs(fixed["transfer"] - p) < 1e-13
        assert abs(fixed["odd"] - o) < 1e-13
        # Include every positive odd centre in the comparison range.
        for n in range(3, 4000, 2):
            assert abs(mp.sin(n * w) ** 2 - mp.sin(w) ** 2) > mp.mpf("0.00002")
        k = fixed["long_branch"]["multiplier"]
        assert k % 4 == 1 and k > 4000
        q = (g * mp.sin(k * w) / w) ** 2
        assert abs(q - p) < mp.mpf("0.000001")
        assert abs(q - fixed["long_branch"]["transfer"]) < mp.mpf("0.00000002")
        assert abs((1 - chi * q / g) / 2 - o) < mp.mpf("0.000001")
        assert abs(mp.sin(k * g) ** 2 - mp.mpf(".5")) < mp.mpf("1e-50")
