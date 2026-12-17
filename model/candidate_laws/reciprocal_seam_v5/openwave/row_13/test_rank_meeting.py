"""Check the certificate on all positions and the colour inequality in integer words."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np

from . import rank_meeting as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_turn_and_actual_calendar():
    z = (F(22, 7) / 4) ** 2 + F(1, 36)
    assert z < 1 and (F(314, 400) * (1 - z / 6)) ** 2 > F(24, 49)
    layers = m.o.schedule()
    stamps = m.calendar(layers)
    for odd in range(1, 9, 2):
        for even in (odd - 1, odd + 1):
            assert stamps[even] < stamps[odd] < stamps[even] + 4
    coeffs = m.certificate()
    assert all(-4 <= u <= 4 and (u - k) % 2 == 0 for u, k in coeffs)
    assert max(coeffs.values()) == 11167
    for r in range(5):
        weights = m.tickets(r, stamps)
        used = [i for i, w in enumerate(weights) if w]
        assert min(used) < 4 and max(used) - min(used) <= 20
        assert all(set(layers[t % 4]) & set(range(r, r + 5)) for t in used)
    assert m.tickets(2, stamps) == DATA["tickets_34"]
    assert sum(DATA["tickets_34"]) == 61703


def test_inward_and_spill_on_every_possible_layout():
    # Every disjoint swap pattern is possible support for the remainder
    # of a layer or its inverse. Include moves that leave a rank fixed.
    for seats in combinations(range(10), 6):
        for r in range(5):
            a, b = seats[r] - r, seats[r + 1] - r
            if b == a + 1:
                continue
            right = a + b <= 5
            edge = r + (b - 1 if right else a)
            step = -1 if right else 1
            moving = seats[r + right]
            assert moving + step not in seats
            near = set(seats) - {moving} | {moving + step}
            assert near & {edge, edge + 1} == {moving + step}
            possible = {tuple(sorted(near))}
            for k in range(edge % 2, 9, 2):
                if k != edge:
                    possible |= {
                        tuple(
                            sorted(
                                2 * k + 1 - i if k <= i <= k + 1 else i for i in word
                            )
                        )
                        for word in possible
                    }
            for word in possible:
                i, j = word[r] - r, word[r + 1] - r
                assert (j - i, min(i, 5 - j)) < (b - a, min(a, 5 - b))
                assert (j if right else i) == moving + step - r
                peer, after = (a, i) if right else (b, j)
                assert after in (peer, peer + (1 if (r + peer - edge) % 2 == 0 else -1))


def test_joint_repeat_form_exact():
    c = m.o.c
    columns = []
    for i, j in combinations(range(1, 6), 2):
        group = [0, i, j]
        columns.append(c.sign(group) * c.sign(c.complement(group)))
    d = columns[0]
    basis = np.array(columns).T
    ids = {tuple(row): k for k, row in enumerate(c.WORDS)}
    swapped = [ids[tuple(w[[0, 1, 3, 2, 4, 5]])] for w in c.WORDS]
    assert d @ d == 36 and d @ d[swapped] == 12
    mask = [len(set(word[:3])) < 3 for word in c.WORDS]
    assert mask == [len(set(word[3:])) < 3 for word in c.WORDS]
    overlap = basis.T @ d
    assert np.array_equal(
        48 * basis[mask].T @ basis[mask],
        36 * basis.T @ basis - np.outer(overlap, overlap),
    )
    assert (3 - sqrt(5)) * 4 / 61703 > 0.0000495


def test_registration_and_d_first_arrival():
    run = m.report()
    trials = run.pop("trials")
    assert json.loads(json.dumps(run)) == {
        k: v for k, v in DATA.items() if k != "trials"
    }
    for mode, row in trials.items():
        for stop, value in row.items():
            np.testing.assert_allclose(
                value, DATA["trials"][mode][stop], atol=3, rtol=0
            )
    h = m.o.transfer
    for column, change in ((1, -8), (3, 1)):
        p = h(-8) * h(change) * h(1)
        for mode, expected in (
            ("full", [p, 0, p / 3]),
            ("one_wait", [p, 0, 0]),
            ("spacer", [0, 0, 0]),
        ):
            measured = np.array(trials[mode]["first_D"])[:, column] / m.o.UNIT
            np.testing.assert_allclose(measured, expected, atol=1e-9, rtol=0)
        assert np.array(trials["spacer"]["lottery"])[:, column].sum() == 0
        assert np.array(trials["one_wait"]["lottery"])[1:, column].sum() == 0
    hit, before, after = np.array(trials["full"]["lottery"]) / m.o.UNIT
    assert min(hit) > 0.0408 and min(before + after) / 2 > 0.0297
    assert (before + after > (3 - sqrt(5)) * hit / 4).all()
