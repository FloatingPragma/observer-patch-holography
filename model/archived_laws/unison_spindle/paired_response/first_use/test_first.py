"""Check the two settlement bounds independently of any external simulation."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product

import numpy as np
import pytest

from ....chime import sphere
from ..run import settle
from . import forecast
from .contrasts import contrasts
from .report import equilibrium, score
from .rule import Allocate, inventory, verify


def test_conditional_and_unconditional_stationary_counts():
    for n in range(1, 8):
        openings = Counter()
        accepted = Counter()
        for word in product((0, 1, 2), repeat=n):
            d = sum(word) - n
            weight = 5 ** word.count(1)
            openings[d] += weight
            if 0 not in word or 2 not in word:
                accepted[d] += weight
        assert Fraction(sum(accepted.values()), 7**n) == equilibrium(n)
        for d in openings:
            assert Fraction(accepted[d], openings[d]) == equilibrium(n, d)
    assert 10001 * equilibrium(320) < Fraction(1, 10**17)
    assert equilibrium(320, 0) < equilibrium(320, 1)
    with pytest.raises(ValueError):
        equilibrium(3, -4)


def matrices(vertices, edges):
    """Build the survival operator **on ordered pairs** by averaging permutations."""
    states = list(permutations(range(vertices), 2))
    identity = np.eye(len(states))
    sweep = identity.copy()
    killed = []
    for i, j in edges:
        p = identity / 2
        swap = {i: j, j: i}
        for k, (x, y) in enumerate(states):
            if {x, y} == {i, j}:
                p[k, k] = 0
            else:
                p[k, states.index((swap.get(x, x), swap.get(y, y)))] += 0.5
        np.testing.assert_array_equal(p, p.T)
        np.testing.assert_array_equal(p @ p, p)
        killed.append(identity - p)
        sweep = p @ sweep
    return states, sweep, sum(killed)


def survive(word, edges):
    """Count all lower-end winner bits, even at deterministic contacts."""
    successes = 0
    for signs in product((0, 1), repeat=len(edges)):
        loads = list(word)
        for (i, j), sign in zip(edges, signs, strict=True):
            total = loads[i] + loads[j]
            loads[i] = total // 2 + sign * (total % 2)
            loads[j] = total - loads[i]
        successes += int(0 in loads and 2 in loads)
    return successes / 2 ** len(edges)


@pytest.mark.parametrize(
    "edges",
    [
        [(0, 1), (1, 2), (2, 3)],
        [(0, 1), (0, 2), (0, 3)],
        [(0, 1), (2, 3), (1, 2), (0, 3)],
        [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)],
    ],
)
def test_pair_contraction_and_survival_cover(edges):
    n = 4
    degree = max(Counter(v for e in edges for v in e).values())
    for order in (edges, edges[::-1]):
        states, p, loss = matrices(n, order)
        c = 2 * (n - 1) ** 2
        assert np.linalg.eigvalsh(loss).min() >= 1 / c
        assert np.linalg.norm(p, ord=2) ** 2 <= 1 - 1 / (c * (1 + 2 * degree) ** 2)
        survival = p.sum(axis=0)
        for word in product((0, 1, 2), repeat=n):
            terms = [
                survival[k]
                for k, (i, j) in enumerate(states)
                if word[i] == 0 and word[j] == 2
            ]
            actual = survive(word, order)
            assert actual <= sum(terms)
            if len(terms) == 1:
                assert actual == terms[0]


def test_fair_motion_can_fail_on_disconnected_graph():
    _, p, _ = matrices(4, [(0, 1), (2, 3)])
    assert np.isclose(np.linalg.norm(p, ord=2), 1)
    assert survive([0, 1, 1, 2], [(0, 1), (2, 3)]) == 1


def test_controlled_first_hold_consumes_the_opportunity_and_strict_loss_renews():
    e = np.array([0])
    layers = [[(e, e, e + 1, e, e)]] * 2
    for replay in (False, True):
        allocate = Allocate(replay)
        loads = np.array([0, 1], dtype=np.uint8)

        # A move is offered but is expensive. The first use holds,
        # the identical next comparison is fair and exchanges the loads.
        def step():
            allocate(loads, layers, np.array([12.0]), np.array([11.0]))
            return loads.tolist()

        assert step() == [0, 1]
        assert not allocate.fresh.any()
        assert step() == [1, 0]
        loads[:] = [2, 0]
        assert step() == [1, 1]
        assert allocate.fresh.all()
        assert step() == [1, 1]
        assert allocate.fresh.all()


def test_full_local_history_and_replay():
    info, tape, _ = settle(1, 1700101, "spindle", "first")
    codes = sphere._codes(info)
    verify(info, None, tape, codes)
    row = score(info, tape)
    matrix = contrasts(info, tape, None)
    for index, field in ((1, "first_moves"), (2, "later_moves")):
        assert matrix[index, 0] + matrix[index, 2] == sum(
            row[key][field] for key in ("vacancy", "double")
        )
    assert matrix[0, 1] == 0
    assert matrix[1, 1] > 0 and matrix[2, 1] > 0
    # A payment depending only on the gain is fixed by the later row.
    # Check that every occupied class has a comparison there.
    assert np.all(matrix[2] > 0)
    assert np.all(matrix[0, [0, 2]] > 0)
    assert row["writes"] >= 1
    assert row["vacancy"]["first"] + row["double"]["first"] + row["unused"] == 80 - abs(
        row["excess"]
    )
    changed = codes.copy()
    changed[0, 0] ^= 1
    with pytest.raises(ValueError, match="Unmatched"):
        inventory(info, changed)
    bad = dict(tape, lo=tape["hi"], hi=tape["lo"])
    with pytest.raises(ValueError, match="Wrong first use"):
        verify(info, None, bad, codes)


def test_hidden_meter_integral():
    from scipy.integrate import quad

    for signed in (-12.0, -1.0, -0.5, 0.0, 1.0, 7.0):

        def weighted(z):
            return (
                0.5
                * np.exp(-max(0, signed + 1 + np.sqrt(3) * z) / 3)
                * np.exp(-z * z / 2)
                / np.sqrt(2 * np.pi)
            )

        pivot = -(signed + 1) / np.sqrt(3)
        integral = quad(weighted, -np.inf, pivot)[0] + quad(weighted, pivot, np.inf)[0]
        np.testing.assert_allclose(
            np.exp(forecast.log_move(signed)), integral, rtol=1e-10
        )


def test_no_current_contact_or_future_report_leaks_into_forecast():
    info, tape, _ = settle(1, 1700101, "spindle", "first")
    words, _, _ = inventory(info, sphere._codes(info))
    flow = words // 3 % 3 - words // 27
    initial = tape["lo"][0] - tape["hi"][0]
    original, other = forecast.previous(info, initial, flow)
    np.testing.assert_allclose(original, other, atol=1e-6, rtol=0)
    assert len(original) > 2
    changed = flow.copy()
    changed[1:, 0] += 1
    trial, _ = forecast.previous(info, initial, changed)
    np.testing.assert_array_equal(original[:2], trial[:2])
    assert abs(original[2, 0] - trial[2, 0]) > 0.9
    new, _ = forecast.previous(info, -initial, flow)
    np.testing.assert_array_equal(original[0], new[0])


def test_growth_bound_with_changing_choices():
    # A balanced motion kernel and its strongest one-use override on the
    # same binary tree. Every history's probability ratio is at most 2^k.
    for signs in product((0, 1), repeat=6):
        used = set()
        mass = 1.0
        for j, s in enumerate(signs):
            single = (j + sum(signs[:j])) % 3
            p = 0.5 if single in used else float((j + single) % 2)
            mass *= p if s else 1 - p
            used.add(single)
        assert mass * 2 ** len(signs) <= 2 ** len(used)
