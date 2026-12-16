"""Check by separate contact propagation, probability sums and threshold comparisons."""

import json
from math import log

import numpy as np

from . import matched_outside as m


def test_independent_stops():
    model, order = m.rt.guide(1)
    T, later = m.transfer()
    for k, i in enumerate(order):
        v = np.eye(11)[i]
        for t, ref in [(10, T), (15, later)]:
            p = abs(model.evolve(t, v)[order]) ** 2
            np.testing.assert_allclose(p, ref[:, k], atol=1e-12, rtol=0)
    np.testing.assert_allclose(T.sum(axis=1), 1, atol=1e-12, rtol=0)
    assert T[9, 0] == 0 and min(T[m.OUTSIDE, 4]) > 0.01
    assert later[9, 0] > 0.015
    assert np.count_nonzero(T[m.OUTSIDE, 0]) == 6


def test_reweighting_and_new_launch():
    r = m.report()
    old = json.loads(m.OUT.read_text())
    for name in "PQ":
        for key, x in r["panels"][name].items():
            np.testing.assert_allclose(old["panels"][name][key], x, atol=1e-12, rtol=0)
        panel = r["panels"][name]
        assert panel["lost"][0] > 0.8716 and panel["gain"][1] < 0.3860
        assert panel["extra"][0] > 0.313 and panel["extra"][1] < 0.317
        assert panel["L"][0] == 0 and panel["L"][1] > 0.015
    for key in set(r) - {"panels"}:
        np.testing.assert_allclose(old[key], r[key], atol=1e-12, rtol=0)
    p, q, u = map(np.array, (r["G"], r["matched"], r["reference"]))
    assert abs(r["loss"] - r["gain"] - r["relative_entropy"]) < 1e-13
    assert abs((p[-1] - q[-1]) * log(7)) < 1e-13
    assert 0.3149 < r["matched_gain"] < 0.3151 and r["fixed_mix_cost"] < 0.000006
    for origin, expected in [(q, r["matched_slope"]), (u, r["loss"])]:
        tangent = p - origin
        delta = 1e-5 * tangent
        rate = (m.H(origin + delta) - m.H(origin - delta)) / 2e-5
        assert abs(rate - expected) < 1e-8
