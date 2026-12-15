"""Two independent constructions of match rates. Inertia and gluing use Arb."""

import json
import numpy as np
from flint import arb, ctx

from . import interval_ruler as r


def test_all_means_on_the_two_full_and_one_partial_stops():
    v = r.s.modes()
    w = np.array([float(x) for x in r.s.reference()[0]])
    old, new = r.rates()

    def swap(i, j):
        return v.reshape((3,) * 6 + (3,)).swapaxes(i, j).reshape(-1, 3)

    def check(m):
        for i, j in r.PAIRS:
            p = w[-1] / 3 + np.sum(abs(v - swap(i, j)) ** 2, axis=0) @ w[:-1] / 4
            assert abs(float(m[i, j]) - p) < 2e-10

    check(old)
    for steps, m in [(r.B, old), ((1,), new), ((3,), old)]:
        for i in steps:
            v = (v + 1j * swap(i, i + 1)) / (1 + 1j)
        check(m)
    assert float(new[1, 3] - old[1, 3]) > 0.0518


def test_flat_and_weak_curvature_allowances():
    r.flat()
    with ctx.workprec(128):
        gap = arb(r.BRACKETS[0][0]) - arb(r.BRACKETS[1][1])
        assert 20 * arb(".000098") < gap
        k = arb(".0008")
        maximum = arb(".66")
        assert maximum**2 * (k * maximum).sqrt().cosh() / 24 < arb(".019")
        bound = 5 * (maximum / 2 + k * arb(".019"))
        assert bound < arb("1.651") and 6 - k * bound > arb("5.99")
        assert 5 * arb(".019") + bound**2 / arb("5.99") < arb(".551")
        assert 4 * k * arb(".551") + 20 * arb(".000009") < gap
        for m in r.rates():
            for i, j in r.PAIRS:
                assert arb(".027") < m[i, j] < arb(".6399")


def test_de_sitter_offsets_and_common_events():
    k, z, h, h_other, dot = r.curved(arb("1e-9"))
    assert abs(k - arb("13.72075277")) < arb("5e-7")
    assert abs(z + arb(".013861693")) < arb("7e-9")
    assert dot > arb(".4") and h[0, 1] < arb(".5") and h_other[0, 0] < -8
    assert json.loads(r.OUT.read_text()) == json.loads(json.dumps(r.report()))
