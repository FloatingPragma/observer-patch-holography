"""Test the separate support and conditional information readings."""

from itertools import product
import json
from math import log

from flint import arb, ctx
import numpy as np

from . import word_support as ws


def test_all_joint_words_and_conditional_scores():
    saved = json.loads(ws.OUT.read_text())
    data = json.loads(ws.pair.OUT.read_text())
    for name, row in saved["results"].items():
        x, y = [
            np.asarray(data[name][arm]["readings"]["2"])[:64].reshape(2, -1)
            for arm in ("lo", "hi")
        ]
        assert np.all(2048 * x <= 4095 * y) and np.all(y <= 2048 * x)
        assert x.min() > 0 and y.min() > 0
        w = x.sum(axis=1)
        assert np.max(abs(w - y.sum(axis=1))) < 1e-12
        loss = sum(
            p * log(p / w[a]) - q * log(q / w[a])
            for a, b in product(range(2), range(32))
            for p, q in [(y[a, b], x[a, b])]
        )
        assert abs(loss - row["holders"]["2"]["loss"]) < 1e-11
        assert 0 < loss < 0.01
        assert row["holders"]["2"] == row["holders"]["5"]
        assert row["holders"]["1"] == row["holders"]["6"]
    replay = json.loads(json.dumps(ws.report()))
    assert replay["additional_letters"] == saved["additional_letters"]
    for name, row in replay["results"].items():
        stored = saved["results"][name]
        assert abs(row["sector_loss"] - stored["sector_loss"]) < 1e-12
        for key, item in row["thresholds"].items():
            old = stored["thresholds"][key]
            assert item["minimum"] == old["minimum"]
            assert abs(item["continuous"] - old["continuous"]) < 1e-11
        for site, item in row["holders"].items():
            old = stored["holders"][site]
            assert item["extensions"] == old["extensions"]
            assert abs(item["loss"] - old["loss"]) < 1e-11


def test_size_thresholds_and_attainable_controls():
    with ctx.workprec(160):
        for name, d in ws.pair.differences().items():
            gain, _ = ws.pair.bounds(d)
            k = 17 if name == "F" else 10
            for err in (arb(0), arb(461) / 100000):
                assert k - 1 < ws.required(gain - err) < k
            # Independent upper bound. Interpolate y between x and the
            # midpoint with a pure outcome, then use its explicit maximum.
            midpoint = ((1 + arb(k - 1).sqrt()) / 2).log()
            assert midpoint * 4094 / 4095 < gain - arb(461) / 100000
            assert ws.sector_reader(k) > float(gain)


def test_inverse_matches_direct_maximum():
    # Optimize H(x)-H(y) on the extremal one-dimensional simplex section.
    a = 2048 / 4095
    for k in (2, 4, 8, 9, 10, 16, 17, 32):

        def h(z):
            return -z * log(z) - (1 - z) * log((1 - z) / (k - 1))

        lo, hi = 0, 1
        for _ in range(50):
            z = (lo + hi) / 2
            t = 1 - a + a * z
            if log((1 - z) / ((k - 1) * z)) > a * log((1 - t) / ((k - 1) * t)):
                lo = z
            else:
                hi = z
        loss = h(z) - h(t)
        assert abs(loss - log(t / z)) < 1e-11
        assert abs(float(ws.required(arb(loss))) - k) < 1e-10
