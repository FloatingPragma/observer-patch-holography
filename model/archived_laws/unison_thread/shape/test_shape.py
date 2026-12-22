"""Full-receipt regressions and independent checks of the contrasts."""

import json

import numpy as np
import pytest

from . import read


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            same(a[key], b[key])
    elif isinstance(a, float):
        assert a == pytest.approx(b, abs=1e-8, rel=1e-7)
    else:
        assert a == b


def test_both_receivers_and_all_windows():
    actual = json.loads(json.dumps(read.report()))
    same(actual, json.loads((read.HERE / "results.json").read_bytes()))
    assert actual["source"] == [14, 18]
    assert actual["shells"] == [2, 8, 11, 12, 8, 1]
    assert actual["held"]["both"]["points"] == 8 * 18 * 40 * 2
    free = [actual["checks"][str(s)] for s in read.prepare.FREE]
    assert [row["flip"]["through"] for row in free] == [2, 6, 16, 4]
    assert "disk" not in free[0]["outside"]
    assert free[-1]["outside"]["static_free"]["score"] is None


def first():
    cases = json.loads((read.caps.ROOT / "manifest.json").read_bytes())["cases"]
    return {
        arm: read.observe(key, cases[key])
        for key, (s, arm) in read.prepare.BOOK.items()
        if s == read.prepare.HELD[0]
    }


def test_hide_loop_answers(monkeypatch):
    actual = first()["flip"]
    key = "1581001-flip"
    cases = json.loads((read.caps.ROOT / "manifest.json").read_bytes())["cases"]
    info, tape, _ = read.caps.verify(read.caps.ROOT / key, cases[key])
    stripped = dict(
        lab=tape["lab"],
        lo=tape["lo"][:1],
        hi=tape["hi"][:1],
        rate=np.full_like(tape["rate"], np.nan),
    )
    monkeypatch.setattr(read.caps, "verify", lambda *_: (info, stripped, None))
    _, _, forecast, answer = read.observe(key, cases[key])
    assert np.isnan(answer).all()
    np.testing.assert_array_equal(forecast.gain, actual[2].gain)
    np.testing.assert_allclose(forecast.values, actual[2].values, atol=1e-10)


def test_control_and_scores_from_real_coordinates():
    rows = first()
    stats, bundle, hops = read.compare(rows, True)
    assert stats["flip"]["second_complex_change"] > 0.1
    assert stats["flip"]["second_magnitude_change"] < 1e-10
    for arm in ("pm", "mp", "mm"):
        assert stats[arm]["blank"] < 1e-8
    a, u, b, v = bundle
    assert (
        np.max(abs(abs(b[0, hops[hops > 0] == 1]) - abs(a[0, hops[hops > 0] == 1])))
        > 1e-6
    )
    report = read.score([bundle])
    # Project b onto the product of reference disks in R^2.
    x = np.stack((b.real, b.imag), -1)
    y = np.stack((v.real, v.imag), -1)
    face = x / np.maximum(1, (np.linalg.norm(x, axis=-1) / abs(a)))[..., None]
    normal = x - face
    z = np.sum(normal * (y - face)) / np.sqrt(3 * np.sum(normal**2))
    assert z == pytest.approx(report["disk"]["score"])
    # Direct differences of squares without projecting the observed mean.
    mask = (abs(v - u) >= read.FLOOR) & (abs(b - a) >= read.FLOOR)
    p = (abs(b[mask]) ** 2 - abs(a[mask]) ** 2) / abs((b - a)[mask])
    observed = (abs(v[mask]) ** 2 - abs(u[mask]) ** 2) / abs((v - u)[mask])
    assert p @ observed / np.sqrt(12 * (p @ p)) == pytest.approx(
        report["paired"]["score"]
    )
    # An algebraic invariance check on the estimator, never used as evidence.
    offset = a[0] + 1j * b[-1]
    shifted = np.stack((a, u + offset, b, v + offset))
    assert read.paired([shifted], True)["score"] == pytest.approx(
        report["static_free"]["score"], abs=1e-7, rel=0
    )
    with pytest.raises(ValueError, match="unexpected cut"):
        read.support(rows["pp"][0], read.prepare.design()[1][0])
