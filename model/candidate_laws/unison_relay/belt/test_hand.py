"""Check selection, input isolation and the full duration of recovered movement."""

from collections import Counter
import json

import numpy as np
import pytest

from ...unison_reply import packet
from . import hand, hand_runs, mirror_runs, runs


def test_hand():
    r = hand.report()
    assert r == json.loads((runs.HERE / "hand.json").read_bytes())
    assert (r["settled"], r["writes"], r["seals"]) == (56, 2703, 1120)
    selected = {
        f"{row['n']}-{row['q'] + 1}": row["breach"]
        for row in json.loads((runs.HERE / "release.json").read_bytes())["rows"]
        if row["breach"]
    }
    assert {
        row["name"][:-4]: row["write"]
        for row in r["rows"]
        if row["name"].endswith("-all")
    } == selected
    assert (
        r["joint"]["orders"] == r["joint"]["target_met"] == r["joint"]["movement"] == 34
    )
    assert r["joint"]["through_consent"] == 29
    assert r["single"]["target_met"] == 22 and r["single"]["through_consent"] == 8
    lone = [row for row in r["rows"] if len(row["homes"]) == 1]
    successes = Counter(
        row["name"].rsplit("-", 1)[0] for row in lone if row["movement"]
    )
    assert successes == Counter(selected.keys())
    assert all(
        row["adjacent"] and row["changed_lists"] for row in lone if row["movement"]
    )
    assert [
        row["name"] for row in lone if row["changed_lists"] and not row["movement"]
    ] == ["20-0-8"]
    assert [row["name"] for row in lone if not row["orders"] and row["movement"]] == [
        "20-0-16"
    ]
    assert [
        row["name"]
        for row in lone
        if row["same_duration"] and not row["through_consent"]
    ] == ["48-0-1"]


def test_uniform_changes_exactly_once():
    # Both signs and an untargeted active slot. The rest of the detector
    # stream must remain aligned, including after the read.
    intent = dict(write=runs.END + 1, active=[3, 9, 14], homes=[3, 14], signs=[-1, 1])
    a = runs.Detector(9, 0, 5, None)
    b = hand_runs.Detector(9, 0, 5, intent)
    for write in range(1, runs.END + 1):
        n = 2 if write == 1 else int(write == 5)
        np.testing.assert_array_equal(a.random(n), b.random(n), strict=True)
    before = a.random(3)
    np.testing.assert_array_equal(b.random(3), [1 - 2**-48, before[1], 2**-48])
    np.testing.assert_array_equal(a.random(20), b.random(20), strict=True)


def test_untargeted_sign_rejected():
    intent = json.loads(hand_runs.BOOK.read_bytes())["cases"]["20-0-16"]["intent"]
    with (
        np.load(mirror_runs.DATA, allow_pickle=False) as f,
        np.load(hand_runs.DATA, allow_pickle=False) as g,
    ):
        b = packet.unpack(f, "20-0")
        c = packet.unpack(g, "20-0-16")
    hand.check_prefix(intent, b, c)
    c[2][intent["write"] - 1, 8] *= -1
    with pytest.raises(ValueError, match="untargeted"):
        hand.check_prefix(intent, b, c)
