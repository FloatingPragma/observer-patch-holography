"""Independent comparator audit of the selected outcomes and finite bounds."""
import json
from math import comb, log

import numpy as np

from ..chime import memory, sphere
from ..unison_dwell.read import receive
from . import gate, law


def test_replay_all_and_count_controls():
    saved = json.loads((law.HERE / "gate.json").read_bytes())
    replay = gate.run()
    for key, expected in [("Weave", [163, 152, 131, 136]), ("Arc", [561, 567, 497, 567])]:
        panel = replay[key]
        assert panel["trials"] == saved[key]["trials"]
        out = panel["result"]
        assert out["seats"] == expected
        q, b, d = np.array(out["reports"])/out["n"]
        gap = q*log(2*q)+b*log(4*b)+d*log(4*d)
        np.testing.assert_allclose(gap, out["empirical_gap"], atol=1e-14)
        assert min(out["log_advantage"].values()) > 0
        assert all(lo < .5 < hi for lo, hi in out["simultaneous_ranges"].values())
    assert replay["Arc"]["trials"]["L0-1801"]["rows"] == 0


def test_delivery_against_independent_pointer_reader():
    log, tape, _, _ = receive(law.HERE / "records/L2-7303")
    n = len(log["neighbors"])
    ranks = log["ballots"]
    order = [sorted(row, key=ranks.__getitem__, reverse=True) for row in log["neighbors"]]
    edge = memory.chart(log)[2]
    words = sphere._codes(log).reshape(n, -1, 3)
    total = np.zeros((2, 4), int)
    def winner(x, y, double, t):
        k = edge[x, log["neighbors"][x].index(y)]
        low_gets_more = tape["lo"][t, k] > tape["hi"][t, k]
        return min(x, y) if double == low_gets_more else max(x, y)
    for a, row in enumerate(order):
        b, c, _ = row
        d = order[b][1]
        if b < a or any(order[i][0] != j for i, j in [(b, a), (c, a), (d, b)]):
            continue
        for t in range(log["passes"]):
            x, y, z, w = words[[c, a, b, d], t, 0]//27
            if x == w == 1 and (y == 1) != (z == 1):
                double = 2 in (y, z)
                inner = winner(a, b, double, t)
                final = winner(inner, c if inner == a else d, double, t)
                total[int(double), [c, a, b, d].index(final)] += 1
    np.testing.assert_array_equal(gate.seats(log)[1], total)
    assert total.sum() == 65


def test_sequential_endpoints_by_binomial_coefficients():
    assert gate.interval(0, 0) == [0., 1.]
    lo, hi = gate.interval(0, 9)
    assert lo == 0. and hi < 1.
    for p in gate.interval(7, 13):
        mixture = comb(14, 7)*comb(12, 6)/(4**13*comb(13, 7))
        np.testing.assert_allclose(mixture/(p**7*(1-p)**6), 120., rtol=1e-10)
