"""Cross-check the sealed panel and calibration independently of the primary reader."""

from fractions import Fraction
import gzip
import json
from math import sqrt

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import connection
from .. import runs
from . import acquire, read


def test_panel():
    actual = read.report()
    saved = json.loads((acquire.HERE / "read.json").read_text())
    for label in ("primary", "control"):
        assert actual[label]["includes_target"]
        result, reference = actual.pop(label), saved.pop(label)
        np.testing.assert_allclose(result.pop("three_se"), reference.pop("three_se"), atol=1e-12, rtol=0)
        assert result == pytest.approx(reference, abs=1e-12)
    assert actual == saved
    assert actual["settlements"] == 128
    assert actual["receiver_checks"] == 2560
    assert all(actual["lower_exceeds_bound"].values())


def test_both_endpoints_and_exact_floor():
    # Build the graph from the law's appointments and read both ends directly.
    i, t = next(acquire.load())
    pair = connection.Mesh(i).ends
    codes = sphere._codes(i).reshape(20, -1, 3)[:, 0].astype(int)
    D = np.zeros((20, 30), int)
    q = np.zeros(20, int)
    for e, (a, b) in enumerate(pair):
        D[a, e], D[b, e] = 1, -1
        left = codes[a, list(t["lab"][0, a]).index(b)]
        right = codes[b, list(t["lab"][0, b]).index(a)]
        f = left // 3 % 3 - left // 27
        assert f == -(right // 3 % 3 - right // 27)
        q[a] += f
        q[b] -= f
    w = D.T @ read.V60
    np.testing.assert_array_equal(D @ w, 60 * q)
    assert Fraction(int(w @ w), 60**2 * 12) == Fraction(53, 120)
    assert read.U @ q == 0
    # Removing the circulation from f gives the least-energy Gauss field.
    minimum = np.tile(w / 60, (128, 1))
    assert read.estimate(minimum, w / 60, 5.3)["mean"] == pytest.approx(5.3)
    # Reducing that field to the opening energy violates the balance target.
    capped = minimum * sqrt(read.POTENTIAL / (53 / 120))
    assert not read.estimate(capped, w / 60, 5.3)["includes_target"]


def test_reject_truncation_and_changed_readings():
    i, t = next(acquire.load())
    with pytest.raises(ValueError, match="incomplete"):
        read.panel([(i, t)] * 127)
    with pytest.raises(ValueError, match="opening offers"):
        read.forecast(i, t["lab"][0], t["lo"][0] + 0.001, t["hi"][0])
    row = json.loads(gzip.decompress(acquire.BOOK.read_bytes()))["cases"]["0"]
    with np.load(acquire.DATA, allow_pickle=False) as data:
        signs = data["hand"][: i["passes"]]
    bad = dict(t, close=t["close"].copy())
    bad["close"][0, 0] += 0.001
    with pytest.raises(ValueError):
        runs.verify(row, bad, signs)


def test_first_close_has_no_timing_offsets():
    # Apparatus audit only. No generated values enter the field estimator.
    for k in range(acquire.N):
        source = acquire.Opening(k)
        source.integers(7, size=20)
        source.permutation(20)
        source.normal(size=(2, 30))
        expected = np.random.default_rng([202612642, k, 0])
        for shape in ((12, 4), 30, (2, 30)):
            np.testing.assert_array_equal(
                source.normal(size=shape), expected.normal(size=shape)
            )
