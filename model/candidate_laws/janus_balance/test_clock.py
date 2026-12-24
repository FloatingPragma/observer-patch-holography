"""Audit the detector settings, inversion and the held comparisons."""

import json
from itertools import product
from math import sqrt, log
from pathlib import Path

import pytest

from . import clock, fringe, matched, menu, proof
from .exact import Q


def receipt(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))


def test_repeated_turns_match_closed_fringe_for_both_old_signs():
    for k, q in enumerate(clock.PORTS):
        for n in range(-5, 6):
            setting = clock.register(clock.at(k, n))
            for p, sign in ((q, 1), (menu.network.opp[q], -1)):
                plus, minus = proof.probabilities(setting, p)
                assert sign * (plus - minus) == fringe.response(n)[k]


def test_angles_and_commensurate_control_by_exact_trace():
    # The six outer products sum to twice the identity.
    for word, c in zip(
        (*clock.WORDS, (0, 1, 4, 9)), (Q(-3) / 5, Q(-23) / 25, Q(-7) / 25), strict=True
    ):
        trace = Q()
        for k, q in enumerate(menu.AXES):
            first = clock.change(menu.sharp(q).outlets, word)[0]
            trace += menu.H * first.flow[k]
        assert trace == 1 + 2 * c
    assert fringe.cosine(Q(-3) / 5, 2) == Q(-7) / 25


def test_distribution_recovery_needs_joint_readings():
    a, b = fringe.design(1), fringe.design(2)
    for partial in (a, b, a[:2] + b[:2]):
        with pytest.raises(ValueError, match="ambiguous"):
            fringe.inverse(partial)
    for n in range(6):
        result = fringe.predict((*fringe.response(n - 1), *fringe.response(n - 2)))
        assert [p for p, _ in result[:6]] == [int(n == i) for i in range(6)]
        assert [p for p, _ in result[6:]] == list(fringe.response(n - 4))


def test_same_marginals_same_mixed_fringes_but_distinct_histories():
    pairs = list(matched.pairs(True))
    assert all(p >= 0 for i, j, p in pairs)
    for n, mass in enumerate(matched.P):
        assert sum(p for i, j, p in pairs if i == n) == mass
        assert sum(p for i, j, p in pairs if j == n) == mass
    assert sum(p for i, j, p in pairs if i != j) == Q(569) / 2625
    for i, j in product(range(6), repeat=2):
        assert matched.expectation(False, i, j) == matched.expectation(True, i, j)
    assert matched.expectation(False, 2, 2, matched=True) > matched.expectation(
        True, 2, 2, matched=True
    )


def test_same_count_witness_without_known_marginals():
    c = Q(-3) / 5
    for i, j in product(range(6), repeat=2):
        x, u = [fringe.response(i - k)[0] for k in (0, 1)]
        y, v = [fringe.response(j - k)[0] for k in (0, 1)]
        witness = (x * y + u * v - c * (u * y + x * v)) / (1 - c * c)
        assert witness == fringe.cosine(c, i - j)
        assert (witness == 1) == (i == j)


def test_schedules_and_auditor():
    for law in (clock, matched):
        for flag in (True, False):
            books = law.settle(19, flag, 0)
            assert all(law.settle(19, flag, i) == books for i in (1, 2))
            law.replay(19, flag, books)
            wrong = [list(book) for book in books]
            wrong[0][-1] = wrong[0][-1]._replace(received=())
            with pytest.raises(ValueError):
                law.replay(19, flag, wrong)


def test_count_reconstruction():
    result = clock.survey()
    assert result == receipt("clock.json")
    a, b = result["blocks"]
    for x, y in ((a, b), (b, a)):
        assert not any(row[-1] for row in fringe.check_forecast(x, x))
        assert sum(row[-1] for row in fringe.check_forecast(x, y)) == 6
    assert min(v for v, e in fringe.estimate(b)) < 0


def test_matched_followup():
    result = matched.survey()
    assert result == receipt("matched.json")
    radius = sqrt(2 * log(80) / 3072)
    for block in result["blocks"]:
        z = sum(block["sums"]) / 3072
        for other in (False, True):
            forecast = fringe.real(matched.expectation(other, 2, 2, matched=True))
            assert (abs(z - forecast) < radius) == (other == block["rival"])
