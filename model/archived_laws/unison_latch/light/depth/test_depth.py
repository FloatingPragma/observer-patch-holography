"""Test detector ordering, incidence geometry and the matched kick identity."""

import json
from math import acos, ceil, cos, pi, sqrt

import numpy as np
import pytest

from . import read


def test_all_observers_and_controls():
    data = read.report()
    saved = json.loads(read.OUTPUT.read_text())
    assert saved["ordinary"] == data["ordinary"]
    for index, count in enumerate((60, 12)):
        row = data["archives"][index]
        old = saved["archives"][index]
        assert row["receipts"] == old["receipts"]
        assert row["seam_count"] == count * 29
        assert not any(row["seam_errors"].values())
        assert row["loop_count"] == count * 12
        for key in ("loop_errors", "onset_histogram", "controls"):
            assert row[key] == old[key]
        errors = row["loop_errors"]
        assert not any(
            errors[k] for k in ("split", "reflected", "slower", "delayed", "relay")
        )
        assert errors["same"] == errors["surface"] == 4 * count
        assert errors["wrong_address"] > 6 * count
        assert [c["max_channel_errors"] for c in row["controls"]] == [
            0,
            0,
            (2, 0)[index],
        ]
        check = row["rate_to_close"]
        assert check["incidence_rank"] == 11
        assert check["timing_errors"] == 0
        assert check["max_abs_error"] < 2e-15
        assert check["min_abs_signal"] > 1e-9
        assert check["reversed_sign_errors"] == row["seam_count"]
        for actual, recorded in zip(row["at_8"], old["at_8"], strict=True):
            assert actual["close_23"] == pytest.approx(
                recorded["close_23"], abs=1e-14, rel=0
            )
            assert actual["rate_10_max"] == pytest.approx(
                recorded["rate_10_max"], abs=1e-14, rel=0
            )


def test_bearing_free_obstruction_uses_only_observer_8_outputs():
    # Construct the measured cap from raw changes, independently of the fits.
    (_, _, (info, ref, _)), *arms = read.acquire.load()
    n, p, _, _ = read.frame(info)
    assert info["faces"][8] == [10, 7, 6]
    near = set()
    second = set()
    for (src, _), _, (_, tape, _) in arms:
        c = abs(tape["close"][:2, 23] - ref["close"][:2, 23])
        v = abs(tape["rate"][:2, 10] - ref["rate"][:2, 10]).max(axis=1)
        if src in (2, 11):
            assert n[src] @ n[23] == pytest.approx(0.5)
            assert c[0] > 1e-8 and v[0] == 0 and v[1] > 1e-8
        if src == 3:
            assert n[src] @ n[23] == pytest.approx(cos(2 * pi / 5))
            assert c[0] == 0 and c[1] > 1e-8
        if v[0] > 1e-10:
            near.add(src)
        if 0.5 < n[src] @ p[10] < 0.6:
            assert v[0] == 0 and v[1] > 1e-8
            second.add(src)
    assert sorted(near) == [3, 12, 25, 27, 29]
    assert sorted(second) == [2, 4, 11, 13, 23]
    direction = n[sorted(near)].mean(axis=0)
    direction /= np.linalg.norm(direction)
    x = sqrt((1 - 1 / sqrt(5)) / 2)
    ring = n[sorted(second)]
    np.testing.assert_allclose(ring @ direction, x, atol=1e-13, rtol=0)
    transverse = (ring - x * direction) / sqrt(1 - x**2)
    regular = np.sort(np.cos(2 * pi * np.arange(5) / 5))
    np.testing.assert_allclose(
        np.sort(transverse @ transverse.T), np.tile(regular, (5, 1)), atol=1e-13, rtol=0
    )
    assert sqrt(1 - x**2) * cos(pi / 5) > x > 0.5


def test_signed_relation_and_same_source_on_both_archives():
    # Use only observer 8's two incident loop differences at the first close.
    # Edge 23 is traversed backwards around 6, forwards around 7, or vice versa.
    for archive in (read.acquire, read.replica):
        (_, _, (info, ref, _)), *arms = archive.load()
        _, _, incidence, _ = read.frame(info)
        a, b = incidence[23, [6, 7]]
        assert a == -b and abs(a) == 1
        seen = []
        for (src, sign), _, (_, tape, _) in arms:
            if src not in (2, 11):
                continue
            seen.append((src, sign))
            change = tape["rate"][:2] - ref["rate"][:2]
            assert np.max(abs(change[0, 10])) == 0
            assert np.max(abs(change[1, 10])) > 1e-8
            difference = a * change[0, 6] + b * change[0, 7]
            expected = (6 * difference[3] - 4 * difference[1]) / 25
            close = tape["close"][0, 23] - ref["close"][0, 23]
            assert abs(close) > 1e-8
            assert abs(close - expected) < 2e-15
        assert sorted(seen) == [(2, -1), (2, 1), (11, -1), (11, 1)]


def test_unmeasured_reverse_discriminator():
    saved = json.loads(read.OUTPUT.read_text())
    tests = saved["proposed_vertex_10_source_times"]
    assert 0.0169 < saved["at_8"]["conditional_latitude_gap"] < 0.017
    for model, bins in {
        "split": (2, 1),
        "reflected": (2, 2),
        "slower": (1, 2),
        "delayed": (1, 2),
    }.items():
        assert tuple(ceil(tests[k][model]) for k in ("seam_23", "loop_7")) == bins
    angle = acos(1 / sqrt(5))
    assert tests["loop_7"]["slower"] == pytest.approx(angle / read.SLOW)
