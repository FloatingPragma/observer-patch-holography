"""Exact response over every angular copy and independent finite work checks."""

from math import sqrt

import numpy as np
from sympy import Matrix, Rational

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_kick as k


# Coefficients in 1 and 1/sqrt(10), ordered by 44 times the moment eigenvalue.
F = Rational
EXACT = {
    -26: (F(839, 3080), F(1831, 9240)),
    -11: (F(167, 840), F(181, 840)),
    -5: (F(1403, 3696), F(239, 1232)),
    10: (F(281, 924), F(169, 924)),
    25: (F(349, 924), F(125, 924)),
}


def entry(words, edge):
    """Five full-word lifts on an elementary unordered pair."""
    x, y = sorted(edge)
    a, b = words[:, x], words[:, y]
    labels = 4*np.minimum(a, b)+np.maximum(a, b)
    first = 2*(labels == 10)-(labels == 6)
    other = 2*(labels == 7)-(labels == 11)
    return np.column_stack([first, 9*other-5*first, np.isin(labels, [6, 10]),
                            np.isin(labels, [7, 11]), labels == 15]).astype(np.int64)


def test_all_moment_eigenspaces():
    assert [CHARGE_THIRDS[i] for i in (0, 4, 5, 6)] == [0, 0, -3, -3]
    words = k.angular.inventory()
    # Row-zero pair vector 01-12+23-03 has norm squared four, and
    # incidence norm squared two at 0 and zero at 4.
    v = sum((-1)**i*entry(words, (i, (i+1) % 4)) for i in range(4))
    gram = Matrix(v.T@v)/(4*126)
    inside, outside = [v[words[:, i] >= 2] for i in (0, 4)]
    moment = Matrix(inside.T@inside-outside.T@outside)/(2*126)
    eigenspaces = (44*gram.inv()*moment).eigenvects()
    assert {val for val, _, _ in eigenspaces} == set(EXACT)

    # Every edge has the same angular trace. Count all crossings for one.
    x, y = k.w.ob.marker.frame_turns.CELL_SEAMS[0]
    v = words[(words[:, x] >= 2) != (words[:, y] >= 2)]
    swap = np.arange(12)
    swap[x], swap[y] = y, x
    blocks = {}
    out = np.empty((5, 5, 66, 66), dtype=np.int64)
    for i, left in enumerate(k.w.PAIRS):
        for j, right in enumerate(k.w.PAIRS):
            key = (x in left, y in left, x in right, y in right, len(set(left) & set(right)))
            if key not in blocks:
                blocks[key] = entry(v, left).T@entry(v, swap[list(right)])
            out[:, :, i, j] = blocks[key]
    assert len(blocks) == 26
    h, c, _ = k.w.chamber()
    forms = [Matrix(np.einsum("abij,ji->ab", out, m))/(126*60*4)
             for m in (c, 10*c-h@c)]
    for val, multiplicity, vectors in eigenspaces:
        assert multiplicity == 1
        col, = vectors
        for form, coeff in zip(forms, EXACT[val], strict=True):
            assert form*col == coeff*gram*col
        a, b = EXACT[val]
        assert b > 0 and a+b/3 < F(4, 9) < F(145, 324)


def test_slow_reference_and_axis_average():
    x, y = k.w.ob.marker.frame_turns.CELL_SEAMS[0]
    r = k.uniform_fill(k.w.ob.WORDS, 5)
    assert r.shape == (33264, 12)
    v = r[(r[:, x] >= 2) != (r[:, y] >= 2)]
    labels = (v == 2).astype(int)-(v == 1)
    swap = np.arange(12)
    swap[x], swap[y] = y, x
    trace = labels.T@labels[:, swap]
    adj = k.w.ob.marker.geometry()[0]
    unit = np.eye(12, dtype=int)
    opposite = unit[k.w.ob.chamber()[2]]
    odd = unit-opposite
    assert [F(int((trace*m).sum()), 24*252*3*4) for m in (odd, odd@adj)] == [
        F(145, 324), F(29, 324)]
    # Coefficients of 1 and 1/sqrt(5) in the twelve axial projections.
    side = 2*adj+unit+opposite-1
    for i, j in k.w.ob.marker.frame_turns.CELL_SEAMS:
        differences = zip(odd[:, i]-odd[:, j], side[:, i]-side[:, j], strict=True)
        assert sorted(differences) == sorted(
            [(1, -1), (-1, 1), (0, 2), (0, -2)]*2+[(0, 0)]*4)


def test_source_and_held_out_work():
    panels = k.run()["panels"]
    lower = 5-sqrt(10)/2
    response = (2093/90+323/(30*sqrt(10)))/66
    readings = {
        "zero": (0., 6/11),
        "last": ((5-sqrt(5))/2, (145+29/sqrt(5))/324),
        "prepared": (lower, response),
        "direct": (lower, response),
        "copied": (lower+15*response, 0.),
        "one": (0., 35/66),
        "bare": (0., 1/6),
    }
    for name, words, v, prob, copied in k.preparations():
        assert abs(np.linalg.norm(v)-1) < 1e-12
        if name in ("prepared", "direct", "one"):
            assert abs(prob-k.source.fringe(0, name)[0]) < 1e-14
        price, coeff = readings[name]
        predicted = [price+15*coeff*k.shape(q) for q in k.SETTINGS]
        np.testing.assert_allclose(30*k.rates(words, v, copied), predicted, atol=1e-12, rtol=0)
        data = panels[name]
        assert data["origin"][0] <= price <= data["origin"][1]
        for (lo, hi), q in zip(data["work"], (1, 3), strict=True):
            assert lo < 15*coeff*k.shape(q) < hi
        a, b = data["prediction"]
        assert a < 15*coeff*k.shape(3) < b
        assert data["work"][1][0] < b and a < data["work"][1][1]
    for ref in ("zero", "last"):
        for (lo, _), (_, hi) in zip(panels[ref]["work"], panels["prepared"]["work"], strict=True):
            assert hi < lo
