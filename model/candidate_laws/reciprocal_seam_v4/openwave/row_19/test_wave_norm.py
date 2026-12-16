"""Independent launch, time evolution and current checks for the matched norm."""

import json
from collections import defaultdict
from fractions import Fraction as F

from . import wave_norm as wn


def test_launch_and_entropy_tangents():
    data = wn.report()
    assert data == json.loads(wn.OUT.read_text())
    p, _, e, *_ = wn.fd.setup(0)
    w = defaultdict(int)
    for a, b, n in wn.fd.LOOPS:
        for i, j in p.chart.boundary[p.chart.face(*wn.fd.bs.pw.iw.wave.link(a, b))]:
            w[i, j] += n
            w[j, i] -= n
    assert sum(x != 0 for x in w.values()) == 184
    assert sum(x * x for x in w.values()) == 2 * 284
    assert sum(e[d] * x for d, x in w.items()) == 242
    norm = [F(r["norm_over_chi"]) for r in data["arms"]]
    shifts = [F(r["power_difference_over_chi"]) for r in data["arms"]]
    assert norm == [284, 0, 284] and shifts == [42, 0, 526]
    # Correlate the two fair bits, or change only the first bit's marginal.
    for tangent, slope, raw in [((1, -2, 1), 2, 568), ((-1, 0, 1), 0, 484)]:
        assert sum(tangent) == 0
        assert sum(x * y for x, y in zip(tangent, norm, strict=True)) == 284 * slope
        assert sum(x * y for x, y in zip(tangent, shifts, strict=True)) == raw


def test_pure_wave_and_receiver_balance():
    zero = wn.run(0)
    for m, extra in [(1, wn.EXTRA), (-1, (0, 0, 0, 0))]:
        g, trace, faces, taps, gx = wn.run(m, extra)
        origin = zero[1]
        e = defaultdict(F, {d: v - origin[0][0][d] for d, v in trace[0][0].items()})
        wn.fd.bs.fr.check_charges(e, {})
        b = [F()] * len(g.area)
        f = faces[0]
        energy = F()
        for k in range(1, 4):
            prev = e
            e, b = wn.fd.bs.pw.iw.wave.advance(g, e, b)
            assert all(e[d] == trace[k][0][d] - origin[k][0][d] for d in taps)
            assert b[f] == m * [0, 0, F(1, 243)][k - 1]
            assert e[gx] == m * [0, F(-1, 81), F(-8, 243)][k - 1]
            # Use only face f and the oriented boundary increments.
            z = b[f] / (3 * g.area[f])
            current = sum(
                (e[d] + prev[d]) * ((e[d] - prev[d]) / 2 - z) for d in g.boundary[f]
            )
            energy += current
            stored = sum((e[d] - z) ** 2 / 2 for d in g.boundary[f]) + 6 * z**2
            assert energy == stored == [0, F(1, 13122), F(107, 177147)][k - 1]


def test_invisible_circulations():
    zero = wn.run(0)
    blank, _ = wn.trial(zero, 0)
    original, _ = wn.trial(zero, 1)
    for turns, squared in [(wn.HIDDEN, 284), (wn.RAW, 526)]:
        a, b, c, d = turns
        assert 6 * sum(x * x for x in turns) - 2 * (a * b + c * d) == squared
        observed, rec = wn.trial(zero, 0, turns)
        assert rec["norm_over_chi"] == rec["power_difference_over_chi"] == str(squared)
        assert observed == blank
    same, shifted = wn.trial(zero, 1, wn.EXTRA)
    assert same == original and shifted["norm_over_chi"] == "286"
