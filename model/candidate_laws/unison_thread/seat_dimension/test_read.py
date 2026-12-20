"""Cross-check every comparison from reciprocal slots and Boolean flags."""

import json

import numpy as np
import pytest

from ..radial.queue_check import advance
from . import read


def reciprocal(lab, stop, homes, label):
    """Track two independent flags at a time on the original lists."""
    result = np.zeros((stop, 1280), dtype=np.int16)
    for direction in (-1, 1):
        for k in (0, 2, 4):
            a, b = [0] * 1280, [0] * 1280
            a[homes[k]] = 1 << k
            b[homes[k + 1]] = 1 << (k + 1)
            t = label
            while 1 <= t + direction <= stop:
                slots = lab[t] if direction > 0 else lab[t - 1, :, ::-1]
                advance(slots.tolist(), a, b)
                t += direction
                result[t - 1] += np.add(a, b)
    result[label - 1] = 255
    return result


@pytest.mark.parametrize("key", read.ANCHORS)
def test_orders(key):
    saved = json.loads((read.HERE / "results.json").read_text())[key]
    assert read.report(key) == saved
    info, lab, stop = read.packet(key)
    label, homes = saved["label"], saved["homes"]
    assert len(set(homes)) == 6 and 0 <= min(homes) <= max(homes) < 1280
    masks = reciprocal(lab, stop, homes, label)
    np.testing.assert_array_equal(masks, read.census(info, lab, label, homes, stop))
    rows = saved["witnesses"]
    assert [r[0] for r in rows] == list(range(64))
    for mask, t, h, earlier, later in rows:
        assert t != label and 1 <= t <= stop and 0 <= h < 1280
        assert masks[t - 1, h] == mask
        assert (masks[: label - 1] == mask).sum() == earlier
        assert (masks[label:] == mask).sum() == later
    assert sum(r[3] + r[4] for r in rows) == 1280 * (stop - 1)
    assert saved["least_count"] == min(r[3] + r[4] for r in rows)
    assert saved["only_earlier"] < 64 and saved["only_later"] < 64
    controls = {
        m
        for u, v, w in zip(masks, masks[1:], masks[2:])
        for m, n, p in zip(u, v, w)
        if m == n == p
    }
    assert sorted(controls) == saved["three_consecutive"]
