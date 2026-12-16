"""Independent single-path timing, two rival ratios and a sub-count control."""

import json
from math import ceil, hypot, pi, sin, sqrt

import numpy as np

from . import seven_echo as e


def test_open_and_returns():
    saved = json.loads(e.OUT.read_bytes())
    d = saved["source"]
    assert d["strand_seven_sha256"] == e.SOURCE
    s, w = e.guide(d)
    assert s.exterior[s.owners.index(d["guide"][0])] == 1
    assert sum(map(abs, s.exterior)) == 1
    assert tuple(s.fluxes[w[1].argmax()]) == (-1, 0, 0, 0, 0, 0)
    new = e.report(d)
    assert (
        new["layers"] == saved["layers"] == [["XA", "BC"], ["AB", "CD"], ["DE"], ["EY"]]
    )
    g = pi / 4
    z = hypot(g, 1 / 216)
    p = (g * sin(z) / z) ** 2
    first = [1 - p, p * (1 - p), p * p, 0, 0, 0, 0]
    for record in (new, saved):
        np.testing.assert_allclose(record["first_from_X"], first, rtol=0, atol=1e-11)
        for ready, key in enumerate(("AX", "AB")):
            row = record[key]
            assert (row["ready"], row["far_write"]) == (ready, ready + 1)
            assert abs(row["far"] - (1 - p) ** ready * p) < 1e-11
            np.testing.assert_allclose(
                row["home"],
                [0] * 4 + [p * p * (1 - p) ** (2 * ready)],
                atol=1e-11,
                rtol=0,
            )
    for h in ("P", "Q"):
        assert sum(d[h]["first"]) == d["shots"]
        freq = np.array(d[h]["first"]) / d["shots"]
        np.testing.assert_allclose(freq, first, atol=0.00044, rtol=0)
    # Without the far flag, a home hit already at write two is possible.
    assert abs(w[1] @ s.evolve(2, initial=w[1])) ** 2 > 0.24


def test_delay_resolution():
    saved = json.loads(e.OUT.read_bytes())
    targets = [sqrt(8 / 15), sqrt(2 / 3)]
    for h in ("P", "Q"):
        for values in (saved["rulers"][h], e.ratios(saved["source"], h)):
            np.testing.assert_allclose(values, targets, rtol=0, atol=1e-11)
    assert targets[1] - targets[0] > 0.086
    for ratio in targets:
        for leg in (0.45, 0.45 * ratio):
            # A hypothetical ray. A sends at 0 and the far station waits 4.
            assert [ceil(t) for t in (leg, 4 + leg, 4 + 2 * leg)] == [1, 5, 5]
        # Additional calibrated continuous comparison, worst opposite errors.
        for delta in (-0.02, 0.02):
            assert abs((0.9 * ratio - delta) / (0.9 + delta) - ratio) < 0.043
