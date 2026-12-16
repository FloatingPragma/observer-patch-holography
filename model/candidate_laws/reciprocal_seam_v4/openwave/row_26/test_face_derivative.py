"""One more electric comparison recovers the log derivative on a matched release."""

from collections import defaultdict
from fractions import Fraction as F
import json

import numpy as np

from . import face_derivative as fd


def test_held_calibration():
    saved = json.loads(fd.OUT.read_text())
    fresh = json.loads(json.dumps(fd.report()))
    assert (
        saved["manifest"]
        == fresh["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert saved["taps"] == fresh["taps"] and len(saved["taps"]) == 11
    assert saved["GX"] == fresh["GX"] == [1597177767, 1597177765]
    assert [v["level"] for v in saved["trials"]] == [0, 1, -1]
    for a, b in zip(saved["trials"], fresh["trials"], strict=True):
        assert a.keys() == b.keys()
        for key in a:
            if key in ("AB", "BK"):
                np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-13)
            else:
                assert a[key] == b[key]
        n = b["level"]
        assert list(map(F, b["first_link"])) == [-6, F(-37 - n, 9)]
        assert F(b["GX"][2]) == F(-143 - n, 81)
        assert list(map(F, b["held_b"][3])) == [F(1949 + n, 243)] * 2
        assert list(map(F, b["inferred"])) == [
            F(x + 3898 * n + n * n, 59049) for x in (10628926, 6403642)
        ]
        assert b["electric"] == fresh["trials"][0]["electric"]
        assert b["held_b"][:3] == fresh["trials"][0]["held_b"][:3]


def test_one_sufficient_reading():
    # Withhold every final magnetic record and the last left curl.
    saved = json.loads(fd.OUT.read_text())
    p, _, _, _, bk, _, gx = fd.setup(0)
    g = p.chart
    right = g.boundary[g.index[bk[::-1]]]
    taps = [tuple(d) for d in saved["taps"]]
    assert [d for d in right if tuple(sorted(d)) not in taps] == [gx]
    for r in saved["trials"]:

        def read(d, k):
            t = tuple(sorted(d))
            return (1 if t == d else -1) * F(r["electric"][k][taps.index(t)])

        y = sum(read(d, 2) for d in right if d != gx) + F(r["GX"][2])
        b = F(r["held_b"][2][1]) - y / 3
        a = b + 3 * (read(bk, 3) - read(bk, 2))
        assert [a, b] == list(map(F, r["held_b"][3]))


def test_difference_without_the_material_simulation():
    # All eight field histories and the three more incident links are
    # checked by the adjoint recurrence, independent of the forward code.
    p, _, _, pairs, bk, taps, gx = fd.setup(0)
    g = p.chart
    turns = defaultdict(F)
    for i, j, n in fd.LOOPS:
        turns[g.face(*fd.bs.pw.iw.wave.link(i, j))] += n

    def contrast(d, steps=3):
        return [sum(turns[i] * a for i, a in row.items()) for row in g.series(d, steps)]

    assert all(contrast(d) == [0] * 4 for d in taps)
    assert contrast(fd.bs.pw.iw.wave.link(7772, 7775), 1) == [0, F(-1, 9)]
    assert contrast(gx)[:3] == [0, 0, F(-1, 81)]
    h = p.faces["homes"]
    homes = [h[k] for k in fd.bs.fr.pw.ORDER]
    for a, b, *_ in p.reg["edges"]:
        d = homes[a], homes[b]
        assert turns[g.face(*d)] == turns[g.face(*d[::-1])]
    for edge in (bk, bk[::-1]):
        curl = np.array(
            [contrast(d, 2) for d in g.boundary[g.index[edge]]], dtype=object
        ).sum(axis=0)
        assert list(curl) == [0, 0, F(-1, 81)]
