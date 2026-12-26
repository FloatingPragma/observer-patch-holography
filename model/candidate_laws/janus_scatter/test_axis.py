"""An axis lottery at the first contact and a prediction at the next."""

from itertools import product
import json
from math import cos, fsum, pi, sqrt

import numpy as np
import pytest

from . import axis, law, reader, trial


D = 1/sqrt(5)
PORTS = tuple(range(12))


def joint(p, m, b, hand):
    # Average the flag branches for signed replies m and b.
    dot = reader.turn.dot
    x, y = dot(p, m), dot(m, b)
    result = (1+x)*(1+y)
    if hand and abs(x) != 1 and abs(y) != 1:
        angle = law.turn.phase(m, b)-law.turn.phase(m, p)+2
        result += ((1-D)/2)**2*cos(pi*angle/5)
    return result/144


@pytest.mark.parametrize("hand", (False, True))
def test_lottery_and_route(hand):
    labels = [i for i in PORTS if i < law.network.opp[i]]
    totals = []
    for m, b in product(PORTS, repeat=2):
        targets = []
        for v in labels:
            pair = (v, law.network.opp[v])
            assert axis.target(v, m, b) == axis.target(pair[1], m, b)
            mass = sum(joint(p, m, b, hand) for p in pair)
            assert mass/2 == pytest.approx((1+reader.turn.dot(m, b))/144)
            if axis.target(v, m, b):
                targets.append(axis.target(v, m, b))
                for p in pair:
                    score = axis.target(p, m, b)*law.turn.orientation(b, m, p)
                    totals.append((joint(p, m, b, hand)/12, score))
        assert not targets or sorted(targets) == [-1, -1, 1, 1]
    n = fsum(x for x, _ in totals)
    assert n/6 == pytest.approx(5/54)
    assert fsum(x*s for x, s in totals)/n == pytest.approx(D)


def test_one_path_and_sign_majority():
    k = np.array([[(1+reader.turn.dot(i, j))/12 for j in PORTS] for i in PORTS])
    for r in range(1, 12):
        power = np.linalg.matrix_power(k, 2*r-1)
        assert np.allclose(power, 1/12+9.0**(1-r)*(k-1/12), atol=1e-14, rtol=0)
    for u in (-1, 1):
        votes = [1 if x+y+u*x*y > 0 else -1 for x, y in product((-1, 1), repeat=2)]
        assert sum(votes)/4 == -u/2


def test_detector_in_the_delivered_word():
    count = 0
    for level in range(2):
        record = law.turn.record(level, law.settle(level, 32))
        near, books = record["near"], record["books"]
        for h, book in enumerate(books):
            for _, delta, left, right in axis.observe(near, h, book):
                _, r, l = reader.turn.inputs(near, h, book[2][1])
                a = next(reader.turn.first_pages(near, books, h, 2))
                assert delta == book[2][0][0]
                assert axis.value(left) == reader.turn.dot(a, l)
                assert axis.value(right) == reader.turn.dot(a, r)
                count += 1
    assert count


def test_declared_comparisons():
    evidence = json.loads((trial.HERE / "axis.json").read_text())
    source = json.loads((trial.HERE / "alignment.json").read_text())
    assert [r["digest"] for r in evidence] == [
        r["digest"] for r in source["runs"] if r["rule"] == "scatter"]
    for row, n in zip(evidence, (463, 3709), strict=True):
        assert sum(x[-1] for x in row["counts"]) == n
        for mean, threshold in axis.report(row["counts"]):
            assert mean > threshold
