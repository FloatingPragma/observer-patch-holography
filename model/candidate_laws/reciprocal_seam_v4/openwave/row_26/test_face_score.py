"""Read names, then check distinct held score operators and sign controls."""

from itertools import combinations
import json
import sympy as s

from . import face_score as m

pair = m.h.m
R = s.Rational


def test_projectors_and_steady_transfer():
    v, g, f, q, d = m.operators()
    change, ref, tilts = m.sweep(v, g, f, d)
    left = g.inv() * v.T
    for face, proj in zip(m.FACES, d, strict=True):
        labels = [
            1 - R(4, 3) * sum(w[i] == w[j] for i, j in combinations(face, 2))
            for w in pair.WORDS
        ]
        assert left * s.diag(*labels) * v == proj
    assert change.det() == -R(128, 105)
    assert s.Matrix([[9, *m.ONE]]) * change == s.Matrix([[0, 10, 4, 2, 0]])
    assert m.rate(q, ref) == R(156, 17)
    odd = pair.panel()[2]
    for tilt, expected, score in zip(
        tilts, m.TILTS, (R(91, 4), -R(11, 4)), strict=True
    ):
        assert pair.canon(f * tilt - tilt * f) == s.zeros(5)
        assert m.rate(tilt, tilt) < 25 and tilt.trace() == 0
        assert [m.rate(op, tilt) for op in d] == list(expected)
        assert m.rate(q, tilt) == score
        assert (
            10 * m.rate(odd[0], tilt)
            + 4 * m.rate(odd[1], tilt)
            + 2 * m.rate(odd[2], tilt)
            == score
        )
    assert sum(map(abs, m.ONE)) == R(91, 4)
    assert sum(map(abs, m.FIVE)) == R(479, 20)


def test_five_stops_and_held_scores():
    rec = json.loads(m.OUT.read_bytes())
    assert rec == m.report()
    assert rec["stop_ranks"] == [[5, 6], [9, 10], [13, 14], [16, 17], [17, 17]]
    minus, plus = rec["controls"]
    assert minus["rates"][0] == plus["rates"][0] and minus["single"] == plus["single"]
    for arm in (minus, plus):
        assert arm["five"] == arm["direct"] != arm["single"]
    assert R(plus["direct"]) - R(minus["direct"]) == R(64, 3315)
    # Pull back an operational score using matching signs on successive live
    # stops and compare to the complete six-site price on every singlet.
    _, g, _, q, _ = m.operators()
    odd = pair.panel()[2]
    u = s.eye(5)
    rows = []
    for layer in (odd[1::2], odd[::2], odd[1::2], odd[::2]):
        rows.append([pair.canon(g.inv() * u.H * g * p * u) for p in layer])
        u = pair.canon(pair.step(layer) * u)
    a, b, c, last = rows
    # End sites 2P01, 2P45 and the interior scores q1,q4 use a and b.
    # The two central weights are the separate price_profile signs.
    live = 2 * (odd[0] + odd[4]) + a[0] + 2 * b[0] + a[1] + 2 * b[2]
    live += 2 * b[1] - b[0] - b[2] + c[0] + c[1] + 2 * last[0] + 2 * last[2]
    assert pair.canon(live) == q
