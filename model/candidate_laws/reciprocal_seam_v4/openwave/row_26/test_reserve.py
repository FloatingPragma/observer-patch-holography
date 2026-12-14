import json

import numpy as np
from scipy.special import softmax

from . import reserve as m
from .history_check import compare


def test_controls():
    result = m.read()
    compare(
        result,
        json.loads(m.OUT.read_bytes()),
        ("min_slack", "matched_weights", "gain_range"),
    )
    p, d, records = m.models()
    for name, F in records.items():
        trial = result["inputs"][name]
        q = np.asarray(trial["matched_weights"]) / m.sig.SCALE
        assert abs(q.sum() - 1) < 1e-9 and min(q) > 0
        assert max(abs((q - p) @ F)) < 1e-9
        assert abs(p @ np.log(p / q) - trial["min_slack"] / m.sig.SCALE) < 2e-9


def test_reserve_is_sharp_and_insensitive_to_constants():
    p, d, _ = m.models()
    K = -np.log(p / d)
    for gain in [0.87, 0.9, 1.0, 1.1, 1.13]:
        A = -gain * K
        q = softmax(np.log(d) + A)
        excess = m.deficit(p, d, A)
        assert abs(excess - m.deficit(p, d, A + 7)) < 1e-13
        assert abs(excess - (p @ np.log(p / q))) < 1e-13
        assert (excess < 0.00060234) == (0.9 <= gain <= 1.1)
        for r in (p, q, d / sum(d)):
            change = r @ (A - np.log(r / d)) - p @ (A - np.log(p / d))
            assert abs(excess - change - r @ np.log(r / q)) < 1e-12
