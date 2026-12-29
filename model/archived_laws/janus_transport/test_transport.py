"""Exercise every allowed edge and replay both complete screen surveys."""

import json
from itertools import product
from math import log, sqrt
from pathlib import Path

import pytest

from ..janus import network
from ..janus_balance import menu, proof
from ..janus_balance.exact import Q
from . import audit, certificate, law, trial

HERE = Path(__file__).parent
OBSERVED = json.loads((HERE / "trial.json").read_text())
EXACT = json.loads((HERE / "certificate.json").read_text())


def test_certificate():
    assert certificate.certificate() == EXACT
    assert EXACT["faces"] == [[[1, 1, 4], 60]]
    assert sum(n for _, n in EXACT["loops"]) == 111


def test_registration_for_every_pair():
    normals = set()
    for p, q in product(network.ports, repeat=2):
        if abs(menu.dot(p, q)) == 1:
            with pytest.raises(ValueError):
                law.half(p, q)
            continue
        change = law.half(p, q)
        normals.add(change)
        assert change == audit.flip(p, q)
        assert all(change[change[i]] == i for i in network.ports)
        for i in menu.AXES:
            y = law.axis(i)
            plus = law.carry(p, q, y)
            minus = law.carry(p, network.opp[q], y)
            assert law.carry(q, p, plus) == y
            for k in (0, 1, 4):
                assert law.inner(minus, law.axis(change[k])) == law.inner(
                    plus, law.axis(k)
                )
    assert len(normals) == 15


def test_period_and_all_late_probes():
    for p, i in product(network.ports, repeat=2):
        assert law.carry(p, p, law.axis(i)) == law.axis(i)
        with pytest.raises(ValueError):
            law.carry(p, network.opp[p], law.axis(i))
    expected = set()
    for n in range(10):
        path = (0, 1, 7) * n + (0,)
        vec = audit.expected(path)
        expected.add(vec)
        assert audit.expected((0, 7, 1) * (10 - n) + (0,)) == vec
        for sign, i in product((1, -1), menu.AXES):
            y = tuple(sign * vec[j] for j in menu.AXES)
            code, table = law.question(0, y, i, Q(1))
            assert code == law.balance.JOINT
            a, b = proof.probabilities(table, 0)
            assert a - b == sign * vec[i]
    assert len(expected) == 10


@pytest.mark.parametrize("level", [0, 1])
def test_three_schedules_and_tamper(level):
    seed = 14251111
    books = law.settle(level, seed, "turn", 0)
    audit.replay(level, seed, books, "turn")
    for order in (1, 2):
        assert books == law.settle(level, seed, "turn", order)
    damaged = books[0][1]._replace(received=())
    with pytest.raises(ValueError):
        audit.replay(
            level, seed, ((books[0][0], damaged, *books[0][2:]), *books[1:]), "turn"
        )


def test_same_first_records():
    assert [(a["level"], a["arm"]) for a in OBSERVED] == list(product((0, 1), law.ARMS))
    for k in (0, 1):
        turn, fixed, matched = OBSERVED[3 * k : 3 * k + 3]
        assert turn["early"] == fixed["early"] == matched["early"]
        for key in ("forward", "reverse"):
            assert fixed[key][0] == matched[key][0]
            assert len(turn[key]) == 2 ** (3 + 6 * k)
            assert all(
                a[0] == b[0] == c[0]
                for a, b, c in zip(turn[key], fixed[key], matched[key], strict=True)
            )


@pytest.mark.parametrize("row", OBSERVED, ids=lambda r: f"{r['level']}-{r['arm']}")
def test_survey(row):
    level, arm = row["level"], row["arm"]
    assert trial.survey(level, arm) == row
    for direction in ("forward", "reverse"):
        a, b, d = EXACT["forecasts"][level][direction][arm]
        n, v = map(sum, zip(*row[direction], strict=True))
        assert abs(v / n - (a + b * sqrt(5)) / d) < sqrt(2 * log(480) / n)
