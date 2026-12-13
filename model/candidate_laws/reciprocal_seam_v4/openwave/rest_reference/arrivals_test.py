"""Check the prefix guard and the observer-0 record encoding."""

import json
from pathlib import Path

import numpy as np
import pytest

from .arrivals import classify, unpack
from .eligible import HERE, PIN


def test_arrivals():
    # The leading word is observer 0's self slot. Missing is distinct from tick zero.
    assert unpack(12) == [0, 3, 0]
    assert unpack(16 * 13952 + 9) == [13952, 2, 1]
    assert unpack(-1) is None
    s = classify(np.array([[12, 16, 16], [16, 16, -1], [-1, -1, -1]]), 1)
    assert s["homes_per_triple"] == [1, 0, 1, 1]
    for bad in [[12, -1, 16], [12, 32, 16], [-1, 12, -1]]:
        with pytest.raises(ValueError):
            classify(np.array([bad]), 1)


def test_frozen_summary():
    rec = json.loads(Path(__file__).with_name("arrivals.json").read_bytes())
    index = json.loads((HERE / "eligible.json").read_bytes())["issuer_index"]
    assert rec["manifest_sha256"] == PIN
    assert rec["issuer_index_sha256"] == index["sha256"]
    counts = rec["covered"]["homes_per_triple"]
    assert rec["examples"] == 39
    assert sum(counts) == sum(x["count"] for x in index["groups"])
    assert sum(i * n for i, n in enumerate(counts)) == rec["covered"]["origins"]
    assert rec["covered"]["all_early"] + rec["covered"]["all_late"] <= counts[3]
