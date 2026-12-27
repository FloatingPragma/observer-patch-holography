"""Audit the memory bound with all settings and an independent discrete reader."""

from itertools import product
import json
from math import isclose, sqrt

import pytest

from .turn import HERE, SIGNS, TABLE, dot, pair, report, volume, weights

PORTS = range(12)
A = 1/sqrt(5)
C = (1 - A)/2
RADIUS = (sqrt(5) - 1)/4
B = RADIUS**2
SINE = sqrt(1 - RADIUS**2)


def port(q, s):
    return q if s == 1 else TABLE[q].index(6)


def flag_mean(previous, current, q):
    """Implement one pentagon step by signs and incidence, without angles."""
    if abs(dot(current, previous)) == 1 or abs(dot(q, current)) == 1:
        return 0
    turned, = (k for k in PORTS if TABLE[k][current] == TABLE[previous][current]
               and TABLE[previous][k] == 2 and volume(current, previous, k) > 0)
    return (dot(turned, q) - dot(current, q)*dot(current, turned)) * 5/4


def choices(previous, current, active, q):
    """Finite branch probabilities of (verdict, next flag) on each input."""
    a = dot(current, q)
    if abs(a) == 1:
        yield int(a), False, 1
        return
    yield (1 if a > 0 else -1), False, A
    mean = flag_mean(previous, current, q) if active else 0
    for s in SIGNS:
        yield s, True, C/2
        yield s, False, C*(1 + s*mean)/2


def test_discrete_update_on_every_private_input_and_next_question():
    magnitudes = set()
    for previous, current, q in product(PORTS, repeat=3):
        z = flag_mean(previous, current, q)
        magnitudes.add(round(abs(z), 10))
        if abs(dot(previous, current)) != 1 and abs(dot(current, q)) != 1:
            transverse, turn = weights(previous, current, q)
            assert abs(z - (RADIUS*transverse + SINE*turn)*5/4) < 1e-12
        for flag in (False, True):
            if flag and abs(dot(previous, current)) == 1:
                continue
            draws = list(choices(previous, current, flag, q))
            assert all(p >= -1e-15 for _, _, p in draws)
            assert isclose(sum(p for _, _, p in draws), 1)
            assert abs(sum(s*p for s, _, p in draws)
                       - dot(current, q) - C*z*flag) < 1e-12
            if abs(dot(current, q)) == 1:
                assert draws == [(int(dot(current, q)), False, 1)]
            else:
                for s in SIGNS:
                    assert sum(p for w, f, p in draws if f and w == s) == C/2
    assert magnitudes == {0, 1, round(RADIUS, 10), round(RADIUS + 0.5, 10)}


def test_all_triples_expose_both_components_despite_equal_adjacent_pages():
    totals = {s: [0., 0.] for s in SIGNS}
    for u, q, v in product(PORTS, repeat=3):
        x, y = weights(u, q, v)
        handedness = (y > 1e-8) - (y < -1e-8)
        contracted = pair(TABLE[u][q], TABLE[q][v], TABLE[u][v], handedness)
        assert all(abs(a-b) < 1e-12 for a, b in zip(contracted, (x, y), strict=True))
        for s in SIGNS:
            row = []
            for first in SIGNS:
                m = port(u, first)
                after = [(active, p) for w, active, p in choices(u, m, False, q) if w == s]
                assert isclose(sum(p for _, p in after), (1+s*dot(m, q))/2)
                row.append(sum(p*t*r for f, p in after
                               for t, _, r in choices(m, port(q, s), f, v)))
            assert abs(sum(row) - s*dot(q, v)) < 1e-12
            contrast = row[1] - row[0]
            assert abs(contrast - dot(u, q)*dot(q, v)
                       - B*(RADIUS*x + s*SINE*y)) < 1e-12
            for i, weight in enumerate((x, y)):
                totals[s][i] += 9 * weight * contrast/(2 * 12**3)
    for s in SIGNS:
        assert totals[s] == pytest.approx((B*RADIUS, s*B*SINE), abs=1e-12, rel=0)


def test_native_repeats_and_both_scores():
    raw = json.loads((HERE / "turn.json").read_text())
    assert raw["digest"] == "da72bfc13480a5b396051f3d7471ba2af9b5215fa8766e0c621cac135abc208d"
    neg, pos, width, left, right = report(raw)
    assert neg[:2] == (-1, 13627) and neg[2] < 0.000352
    assert pos[:2] == (1, 13740) and pos[2] < 0.000349
    assert 0.07361 < width < 0.07362
    for result, target in [(left, (-1, 0.00799, -0.00392)), (right, (1, -0.01567, -0.00234))]:
        assert result == pytest.approx(target, abs=5e-6, rel=0)
        s, x, y = result
        assert max(abs(x), abs(y)) < width
        assert min(abs(x-0.2), abs(y-0.2)) > width
        assert abs(x-B*RADIUS) < width < abs(y-s*B*SINE)
    raw["repeats"][0][-1] += 1
    with pytest.raises(ValueError, match="Repeat test failed"):
        list(report(raw))
