"""Independent three-loop calculation and controls for the changed opening."""

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.wall_scale import check as c


def test_only_four_openings():
    def active(labels):
        return {(x, y) for x, y in c.w.EDGES if {labels[x], labels[y]} == {0, 6}}

    assert active(c.prepare()) == set(c.w.OPEN)
    assert active(c.prepare(False)) == set(c.w.OPEN) | {(970, 1017)}
    assert set(c.schedule(c.prepare(False))) == set(c.w.OPEN) ^ {
        (970, 1017),
        (970, 973),
    }
    assert sum(c.Q[q] for q in c.w.STOCK.values()).expand() == -12 * c.T
    assert sum(c.Q[q] for q in c.prepare().values()) == 0


def test_projection_and_peak():
    # Independent basis of circulations. The rim points forward through each chord.
    loops = sp.zeros(26, 3)
    loops[:20, 0] = sp.ones(20, 1)
    for j, (i, k) in enumerate(((5, 16), (17, 14)), 1):
        assert c.w.BYPASS[j - 1][::3] == [c.w.RIM[i], c.w.RIM[k]]
        while i != k:
            loops[i, j] = -1
            i = (i + 1) % 20
        loops[17 + 3 * j : 20 + 3 * j, j] = sp.ones(3, 1)
    gradient = sp.eye(26) - loops * (loops.T * loops).inv() * loops.T
    contact = gradient[:20:5, :20:5]
    assert sum(contact) / 4 == sp.Rational(681, 880)
    costs = c.check()
    for word, cost in costs.items():
        flux = sp.zeros(26, 1)
        for i, b in enumerate(word):
            y = c.T if b == "0" else 1 - c.T
            for j, q in enumerate((3 * y - 3, -3 * y, 1, 1, 1)):
                k = 5 * i + j
                flux[k] = flux[k - 1] + q
        assert sp.expand(flux.dot(gradient * flux) / 36 - cost) == 0
    for t, difference in [
        (0, 0),
        (1, 0),
        (sp.S.Half, -sp.Rational(51, 220)),
        (sp.Rational(1, 4), -sp.Rational(153, 880)),
        (-1, sp.Rational(102, 55)),
    ]:
        values = [f.subs(c.T, t) for f in costs.values()]
        assert max(values) - c.BEFORE == difference
        assert values.count(max(values)) == (16 if t == sp.S.Half else 8)
