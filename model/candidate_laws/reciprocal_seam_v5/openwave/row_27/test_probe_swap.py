"""All balanced preparations, including the two sampled nulls."""

import json
from collections import Counter

import numpy as np
import pytest

from . import probe_swap as m
from . import two_port as t


def test_all_balanced():
    assert Counter(q for _, q in m.balanced()) == {0: 8, 4: 3}
    for pair, q in m.balanced():
        for left, right in [(0, 0), (0, 2), (2, 0), (0, -1)]:
            v, late, _ = t.flight(left, right, stock=pair)
            y = t.predict(left, right) if q else t.predict(0, 0)
            assert late < 1e-20
            np.testing.assert_allclose(
                v[:, :, None] * v[:, None, :].conj(),
                y[:, :, None] * y[:, None, :].conj(),
                rtol=0,
                atol=5e-14,
            )
    for stock in ((1, 1), (5, 1), (4, 2), (1, 6)):
        with pytest.raises(ValueError):
            t.flight(0, 2, stock=stock)


def test_sampled_probes():
    saved = json.loads(m.OUT.read_bytes())
    assert saved == json.loads(json.dumps(m.run()))
    zero = t.predict(0, 0)
    p = (abs(zero[3]) ** 2).sum() / 2
    samples = 0
    for row in saved["runs"]:
        if not row["q"] or not row["d"]:
            assert row["X4"] == row["A"] == 0
        else:
            assert row["X4"] < -0.05665 and row["A"] > 0.06429
        if "A_C_late" in row:
            samples += 1
            assert row["A_C_late"] == [0, t.TRIALS, 0]
            plus, minus, other = row["plus_minus_other"]
            assert plus + minus + other == t.TRIALS
            assert max(abs(x / t.TRIALS - p) for x in (plus, minus)) < 0.0036
    assert samples == 4
