"""Check the clock and direction comparison by independent short-path products."""

from itertools import combinations

import pytest
import sympy as sp

from . import fork as f

Q = sp.Rational


def test_reciprocal_single_and_mixed_echoes():
    chart = f.setup()
    bank, d, lap, ports = chart
    assert ports[8] == bank[:, 2] == -ports[0]-ports[2]
    base = f.clock.replay()
    # This calculation uses free legs only. It never feeds back a pulse.
    step = 2*sp.eye(d.rows)-d*lap/3
    free = [d, step*d, (step**2-sp.eye(d.rows))*d]
    e = Q(1, 2000000)
    for port, v in ports.items():
        local = sp.Matrix.hstack(bank[:, 0], bank[:, 1], v, bank[:, 3])
        blocks = [local.T*m*local for m in free]
        assert all(m == m.T for m in blocks)
        legs = {}
        for i, j in combinations(f.CHANNELS, 2):
            legs[i, j] = legs[j, i] = next(
                (n, m[i, j]) for n, m in enumerate(blocks, 1) if m[i, j])
        total = sum(k for k, _ in legs.values())//2
        loop = 2*legs[0, 2][1]*legs[2, 3][1]*legs[3, 0][1]
        panel = {i: f.returns(chart, port, i) for i in f.CHANNELS}
        for source, (peers, records) in panel.items():
            odd, even, mixed = f.contrasts(records)
            for i, j in enumerate(peers):
                length, amp = legs[source, j]
                for series, stop, want in ((odd[i], 2*length, amp**2),
                                           (even[i], 2*length+1, amp**2*blocks[0][j, j]),
                                           (mixed, total, loop)):
                    assert all(x[0, 0] == 0 for x in series[:stop-1])
                    assert series[stop-1][0, 0] == want
                    assert abs(want) > 2*e
        answer = f.read(panel)
        assert answer["delay"] == 0
        assert answer["legs"] == [2 if port == 8 else 1, 3, 2]
        assert answer["mixed"] == [total]*3
        p = blocks[legs[0, 2][0]-1][:2, 2]
        r = blocks[2][:2, 3]
        assert sp.Matrix(answer["near"]) == p*p.T
        assert sp.Matrix(answer["far"]) == r*r.T
        assert sp.Matrix(answer["cross"]) == legs[2, 3][1]*(p*r.T+r*p.T)
        j = blocks[0][:2, :2].inv()
        measured = 1-p.dot(j*r)**2/(p.dot(j*p)*r.dot(j*r))
        assert measured == answer["area_squared"]
        columns = sp.Matrix.hstack(p*p[0], r*r[0])
        assert abs(columns.det()) > e*sum(map(abs, columns))+2*e**2
        if port == 8:
            assert answer["odd"] == base["single_onsets"]
            assert measured == base["normalized_area_squared"] == Q(20102, 511503)
            assert answer["flat_sine_squared"] == Q(7, 16)
        else:
            assert answer["flat_sine_squared"] == 0
            assert measured == Q(85291, 86859)
            assert loop == (Q(-1, 39366) if port == 0 else Q(1, 78732))


def test_delay_without_a_strict_triangle():
    # Sender delay one, mirror waits zero. One-way legs 1, 3 and 2.
    t = sp.Matrix([[0, 3, 7], [3, 0, 5], [7, 5, 0]])
    v = t+sp.ones(3)-sp.eye(3)
    assert f.resolve(t, v, [7]*3) == (1, [1, 3, 2])
    with pytest.raises(ValueError):
        f.resolve(t, v, [7, 8, 7])
    v[1, 2] += 1
    with pytest.raises(ValueError):
        f.resolve(t, v, [7]*3)


def test_delayed_copy_and_fixed_gains():
    result = f.replay()
    a, b = result[0], result[2]
    assert a["near"] == b["near"] and a["far"] == b["far"]
    assert sp.Matrix(a["cross"]) == -2*sp.Matrix(b["cross"])
    first = sp.Matrix(f.clock.replay()["first_at_H"])
    near, far, cross = (sp.Matrix(a[k]) for k in ("near", "far", "cross"))
    # A proportional delayed path reproduces both H8 single reports.
    copy = near*far[0, 0]/near[0, 0]
    assert copy[0, 0] == far[0, 0]
    assert f.clock.observables(first, near, copy, cross)[0] == 0
    left, right = sp.Matrix([[1, 2], [3, 4]]), sp.Matrix([[2, -1], [1, 1]])
    matrices = [left*m*right for m in (first, -2*near, 3*far, -6*cross)]
    assert f.clock.observables(*matrices)[0] == a["area_squared"]
