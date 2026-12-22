"""Native evidence for a phase reading with no scheduled delay."""

from collections import Counter
import json

from flint import ctx
import pytest

from . import free_gaps, returned, stop_check, stop_native, stop_pencil, stop_score


def test_competing_exits():
    r = stop_native.verify()
    assert (r["words"], r["delivery"]) == (320, 5)
    assert r["min_start"] == pytest.approx(0.0142774656)
    assert r["max_start"] == pytest.approx(0.0388101754)


def test_two_detectors_without_timing_the_stop():
    r = stop_pencil.verify()
    assert r["cases"] == 16 and r["minimum_equal_age"] > 2.48e-14
    assert r["withheld_count"] == 32
    with ctx.workprec(256):
        t = stop_pencil.table(3, 1)
        assert float(t["ground"][1, 0, 0] / t["total"][1, 0, 0]) == pytest.approx(
            0.8220698728
        )
        for detector in ("ground", "next"):
            inputs = {k: t[k] for k in ("strict", "h", detector)}
            z, prediction = stop_pencil.withheld(inputs, detector)
            for j, y in enumerate(prediction):
                assert y.overlaps(t[detector][1, 3, j])
            changed = {**inputs, detector: dict(t[detector])}
            changed[detector][1, 3, 0] *= 2
            _, blind = stop_pencil.withheld(changed, detector)
            assert blind[0].overlaps(prediction[0])
            assert not blind[0].overlaps(changed[detector][1, 3, 0])
            assert not z["equal_age"].contains(0)
            assert z["same_ready"].contains(0)
            assert abs(z["step"] - 0.0625) < 1e-40
            assert abs(z["cos_wait"] - 1) < 1e-40


def test_free_profiles():
    scores = stop_score.verify()
    pooled = scores["pooled"]
    assert pooled["question"]["lower"] == pytest.approx(32.49029, abs=0.0001)
    assert not pooled["question"]["bands"]
    assert scores["floor"]["question"]["bands"]
    assert scores["high"]["question"]["lower"] > 8.59
    (band,) = pooled["ready"]["bands"]
    assert 0.0504 < band[0] < 0.0625 < band[1] < 0.0731
    assert sum(sum(c[2:7]) for c in pooled["counts"]) == 131072
    assert sum(c[2] + c[3] for c in pooled["counts"]) == 61977


def test_all_openings():
    rows = [json.loads(line) for line in stop_check.RECORD.read_text().splitlines()]
    assert [(r["q"], r["sign"]) for r in rows] == [(3, -1), (3, 1), (19, -1), (19, 1)]
    counts = Counter()
    for r in rows:
        c = Counter(row[1] for row in r["hits"])
        c["other"] = stop_check.N - len(r["hits"])
        assert c == r["counts"]
        assert len({row[0] for row in r["hits"]}) == len(r["hits"])
        counts.update(c)
    assert counts == dict(other=7991, strict=92, load=104, payment=5)


def test_two_free_beats():
    record = free_gaps.verify()
    assert record["held_max_error"] < 2e-11
    assert record["gap"] == pytest.approx([0.0625, 0.1011271243, 0.1636271243])


def test_next_refund_after_restoration():
    rows = returned.verify()
    assert rows["retry/HFHBI"]["terminal"] == pytest.approx(
        rows["retry/IFHBH"]["terminal"]
    )
    assert rows["retry/HFHBI"]["prob"] > rows["retry/IFHBH"]["prob"]
