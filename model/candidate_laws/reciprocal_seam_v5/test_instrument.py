"""Contact and receiver controls independent of sphere histories."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from model.evaluation import evaluate
from model.executable_model import laws

from . import NAME, candidate, checks, sharp
from . import dynamics as d


def test_registered_channel_and_cell():
    assert laws.load(NAME) is candidate
    assert evaluate.parameter_check(candidate)["status"] == "pass"
    result = evaluate.carrier_checks(candidate)
    assert len(result) == 7
    assert all(
        q["status"] == ("partial" if k == "federation" else "pass")
        for k, q in result.items()
    )
    assert checks.band(candidate)["rank"] == 3


def test_signed_outcomes_and_directed_balancing():
    changed = 0
    for a, b in d.STOCKS:
        x, y = d.LOADS[a], d.LOADS[b]
        p = d.write(a, b, -7)
        expected = min(
            u * u + (x + y - u) ** 2 for u in range(3) if 0 <= x + y - u <= 2
        )
        assert sum(abs(t.amplitude) ** 2 for t in p) == pytest.approx(1)
        assert {d.LOADS[t.left] for t in p} == {(x + y) // 2, (x + y + 1) // 2}
        for t in p:
            u, v = d.LOADS[t.left], d.LOADS[t.right]
            assert u * u + v * v == expected and u + v == x + y
            assert t.flux + 7 == d.Q[t.left] - d.Q[a] == d.Q[b] - d.Q[t.right]
            assert d.price(t) == Fraction(t.flux**2 - 49, 18)
        if (x + y) % 2:
            changed += 1
            assert all(abs(t.amplitude) ** 2 == pytest.approx(0.5) for t in p)
        for shot in (0, 1, 123):
            f = sharp.draw(a, b, -7, 4, 13, 1234, shot)
            g = sharp.draw(b, a, 7, 13, 4, 1234, shot)
            assert (f.left, f.right, f.flux) == (g.right, g.left, -g.flux)
            assert d.price(f) == d.price(g)
            if f.collar:
                assert g.collar == (f.collar[0] ^ ((x + y) % 2), y - x)
    assert changed == 20
    # A zero-work veto would reject an arm from a fresh charged offer.
    unpaid = [t for t in d.write(0, 1) if d.price(t) <= 0]
    assert len(unpaid) == 1 and unpaid[0].left == 0


def test_load_record_preserves_colour_but_separates_different_loads():
    start = {((a, 0), (0,), ()): 1 / np.sqrt(2) for a in (1, 2)}
    end = d.visit(start, (0, 1, 0))
    assert len({tape for _, _, tape in end}) == 2
    # Arrival has one common record and a common link, leaving a coherent colour pair.
    hit = [(w, f, tape) for w, f, tape in end if w[0] == 0]
    assert len(hit) == 2 and hit[0][1:] == hit[1][1:]
    assert abs(sum(end[k] for k in hit) / np.sqrt(2)) ** 2 == pytest.approx(0.5)
    opposite = {((a, 6 - a), (0,), ()): 1 / np.sqrt(2) for a in (0, 6)}
    arms = d.visit(opposite, (0, 1, 0))
    assert {tape[0][2:4] for _, _, tape in arms} == {(2, 0), (0, 2)}
    assert sum(d.distribution(arms).values()) == pytest.approx(1)


def test_registered_and_coherent_ties_separate_on_release():
    contact = [(0, 16)]
    y = d.primary([4, 0], [(0, 1)], [0])
    coherent = {((4, 0), (0,), ()): (1 - 1j) / 2, ((0, 4), (0,), ()): (1 + 1j) / 2}
    assert d.distribution(y) == pytest.approx(d.distribution(coherent))
    assert checks.probability(d.release(y, contact, 1), 1, 4) == pytest.approx(0.5)
    assert checks.probability(d.release(coherent, contact, 1), 1, 4) == pytest.approx(
        1.0
    )
    assert checks.probability(
        d.release(checks.mark(coherent), contact, 1), 1, 4
    ) == pytest.approx(0.5)
    with pytest.raises(ValueError, match="vacancies and singles"):
        d.release(d.launch([6, 0], [0]), contact, 1)


def test_one_pass_can_leave_a_strict_comparison():
    y = d.primary((0, 4, 6), [(0, 1), (1, 2)], (0, 0))
    gross = defaultdict(float)
    for (w, _), mass in d.distribution(y).items():
        gross[tuple(d.LOADS[v] for v in w)] += mass
    assert gross[0, 2, 1] == pytest.approx(0.25)
    with pytest.raises(ValueError, match="One primary"):
        d.primary((0, 4, 6), [(0, 1), (1, 2), (1, 0)], (0, 0, 0))
    for a, b in product((-1, 7), (0, 1)):
        with pytest.raises(ValueError):
            d.write(a, b)
