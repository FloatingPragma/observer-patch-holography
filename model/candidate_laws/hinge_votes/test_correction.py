"""Measure both distances independently and try invalid or corrupt copies."""

import json
from pathlib import Path
import numpy as np
import pytest
from ..hinge.screen import Screen
from ..hinge import law
from . import correction, kernel


def test_replay():
    got = correction.survey()
    if got != json.loads(Path(__file__).with_name("correction.json").read_text()):
        pytest.fail("Changed first reports or distance witnesses")
    for run, d in zip(got, (14, 16, 16, 16, 16), strict=True):
        assert run["unsigned_distance"] == d


def test_all_level_zero_differences():
    s = Screen(0)
    # Each nonzero even vote difference, mapped by the explicit received slots.
    indices = correction.labels(s)
    support = []
    for mask in range(1, 1 << s.n_corners):
        if mask.bit_count() % 2 == 0:
            changed = (mask >> indices) & 1
            support.append(np.any(changed, axis=(1, 2)).sum())
    assert len(support) == 2047 and min(support) == 14

    # Every sign change up to a common flip. Count endpoints of crossing sides.
    masks = np.arange(1, 1 << (s.n_homes - 1), dtype=np.int64)
    size = np.zeros(len(masks), dtype=np.int16)
    for i, adj in enumerate(s.across):
        size += np.logical_or.reduce(
            [((masks >> i) ^ (masks >> int(j))) & 1 for j in adj]
        )
    assert size.min() == 4


def test_bad_blocks():
    s = Screen(0)
    data, _, _ = kernel.release(s, law.opening(s, 532), 1)
    words = data[0]
    for h in range(s.n_homes):
        for bad in (0, -words[h], np.arange(9).reshape(3, 3) - 4):
            mixed = words.copy()
            mixed[h] = bad
            assert np.array_equal(correction.signed_one(s, mixed), words)
    mixed = words.copy()
    mixed[:6] = 0
    assert correction.decode(s, mixed, 6) == correction.decode(s, words, 0)
    with pytest.raises(ValueError, match="No compatible"):
        correction.signed_one(s, mixed)
    flipped = words.copy()
    flipped[:2] *= -1
    with pytest.raises(ValueError, match="No signed"):
        correction.signed_one(s, flipped)
    with pytest.raises(ValueError, match="triple"):
        correction.decode(s, words[:2], 0)
