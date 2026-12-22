"""Independent cosine inversions before comparison with the directional detector."""

import gzip
from hashlib import sha256
import json

import numpy as np

from . import read, rest
from ...duet_watch.balance.check import transfers
from ...duet_watch.ruler.read import invert


def angles(reports):
    bounds = []
    for copies in reports:
        counts = np.asarray(copies)
        assert counts.shape == (20, len(rest.STOPS), 3)
        assert (counts.sum(axis=(0, 2)) == rest.SHOTS).all()
        intervals = invert(copies, rest.STOPS)
        assert len(intervals) == 1
        bounds.append(intervals[0])
    return np.array(bounds)


def test_rest_clocks():
    raw = gzip.decompress(rest.ARCHIVE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "25072fb3bd7baa0868eac55a8feedbfcad7664aa58bf50ea301b0e1eb132fa89"
    )
    rows = json.loads(raw)
    assert 4 * len(rows) * len(rest.STOPS) <= 1000
    forecasts = {}
    for panel in read.records():
        books = panel["books"]
        pred = read.forecast([b["slots"][:6] for b in books])
        w = read.audit(books, pred)
        h = next(b for b in books if "offers" in b)
        spare = transfers(h["offers"][1])
        forecasts[spare + 5 if spare else 0, w] = pred["ratio"]
    assert len(forecasts) == len(rows) == 7
    frequencies = {}
    for row in rows:
        a, b = angles(row["reports"])
        floor, w = row["setting"]
        frequencies[floor, w] = a
        if not floor:
            assert transfers(row["receipts"]["measured"]) == w
        assert b[0] / a[1] < 2 < b[1] / a[0]
        # The two detectors are inverted separately on [0,pi].
        ratio = np.sin(b / 2) / (2 * np.sin(a[::-1] / 2))
        lo, hi = forecasts.pop((floor, w))
        assert lo < ratio[0] < ratio[1] < hi < 1
        if not floor:
            assert 0.98864 < ratio[0] < ratio[1] < 0.98868
        p = np.exp((np.sqrt(5) - 3) / 32 - (floor - 4 if floor else 1) / 64)
        angle = 2 * np.arcsin(w * p / 128)
        assert a[0] < angle < a[1] and b[0] < 2 * angle < b[1]
    assert not forecasts
    low, high = [np.array([frequencies[f, w] for w in (7, 20, 32)]) for f in (6, 20)]
    ratios = high / low[:, ::-1]
    assert np.all(ratios[:-1, 0] > ratios[1:, 1])
    small, large = ratios[-1, ::-1], ratios[0]
    best = (large - small) / (large + small)
    assert 0.001596 < best[0] < best[1] < 0.001677
    diff = np.sin(high / 2) / np.sin(low[:, ::-1] / 2)
    assert max(diff[:, 0]) < np.exp(-14 / 64) < min(diff[:, 1])
