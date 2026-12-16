"""Independent small-board comparisons of appointment eligibility and expected counts."""

import json
from fractions import Fraction
from itertools import combinations, product

import numpy as np
import pytest

from . import dynamics as law
from . import marginals as m
from . import spheres as s


def test_all_complete_sharp_cohorts():
    saved = json.loads((s.HERE / "spheres.json").read_bytes())["spheres"]
    for item in saved:
        board = s.preparation(item["level"])
        r, v, e, _ = s.sharp_pass(board)
        _, _, _, stats = s.measured(board, r, v, e)
        assert stats == item["sharp"]
        assert sum(stats["appointment_status"]) == item["holders"]
        assert sum(stats["granted_held_formed"]) == stats["appointment_status"][1]
        for name, a in zip(
            ("rows.u8", "visits.u8", "electric.i8"), (r, v, e), strict=True
        ):
            assert s.sha256(a.tobytes()).hexdigest() == item["sha256"][name]


def test_changed_reading_and_unmatched_history_are_seen():
    board = s.preparation(1)
    r, v, e, _ = s.sharp_pass(board)
    i, k = np.argwhere((r[:, 4:7] >> 4) == 2)[0]
    bad = e.copy()
    bad[i, k] += 1
    with pytest.raises(ValueError, match="current"):
        s.measured(board, r, v, bad)
    bad = v.copy()
    bad[i, 8 + k] ^= 1
    with pytest.raises(ValueError, match="branch"):
        s.measured(board, r, bad, e)
    bad = r.copy()
    bad[i, 4 + k] ^= 32
    with pytest.raises(ValueError, match="classification"):
        s.measured(board, bad, v, e)


def test_marginals_keep_reciprocal_outcomes_and_every_odd_order():
    # Compare variable elimination against the untruncated amplitude law.
    order = [(0, 1), (2, 0), (2, 1)]
    for w in product((0, 4, 6), repeat=3):
        labels = [law.LOADS[x] for x in w]
        reduced = m.distribution(labels, order, {0, 1, 2}, (2, 1))
        predicted = {}
        for (a, b), p in reduced.items():
            key = m.load(a), m.load(b)
            predicted[key] = predicted.get(key, 0) + float(p)
        direct = law.distribution(law.primary(w, order, [0] * 3))
        got = {}
        for (out, _), q in direct.items():
            key = law.LOADS[out[2]], law.LOADS[out[1]]
            got[key] = got.get(key, 0) + q
        assert predicted == pytest.approx(got, abs=1e-12)


def four_owner_control(word):
    """Synthetic three-gateway control with all six contacts and one sibling priority."""
    graph = np.array([[j for j in range(4) if j != i] for i in range(4)], dtype="u4")
    reverse = np.array(
        [[list(graph[j]).index(i) for j in g] for i, g in enumerate(graph)], dtype="u1"
    )
    row = np.zeros((4, 48), dtype="u1")
    row[:, 0] = word
    row[:, 7] = 7
    row[:, 14] = [4, 3, 2, 1]
    gates = list(combinations(range(4), 2))
    current = list(word)
    for k, (a, b) in enumerate(gates):
        x, y = current[a], current[b]
        strict = abs(x - y) == 2
        for i, j in ((a, b), (b, a)):
            slot = list(graph[i]).index(j)
            row[i, 4 + slot] = current[i] + 4 * current[j] + 16 * strict
            row[i, 8 + 2 * slot] = k + 1
        if strict:
            current[a] = current[b] = 1
    return {
        "primary_rows": row,
        "neighbors": graph,
        "reverse": reverse,
        "mouths": s.preparation(1)["mouths"][:4],
    }, gates


@pytest.mark.parametrize(
    "word", [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 0), (2, 0, 2, 1), (1, 0, 1, 2)]
)
def test_exact_appointment_tally_against_every_bit_assignment(monkeypatch, word):
    board, edges = four_owner_control(word)
    exact = m.exact(board, edges)
    labels = np.zeros(12, dtype=int)
    hits = np.zeros(3, dtype=int)
    totals = np.zeros(2, dtype=int)
    bits = {}

    def controlled(a, b, field, i, j, seed, shot):
        del seed, shot
        terms = law.write(a, b, field)
        if len(terms) == 2:
            left = bits[min(i, j), max(i, j)] ^ (i > j)
            return next(t for t in terms if t.collar[0] == left)
        if len(terms) == 4:
            return next(t for t in terms if t.collar[0] == 0 and t.left == 4 + (i > j))
        return terms[0]

    monkeypatch.setattr(s, "draw", controlled)
    for assignment in product((0, 1), repeat=6):
        bits.update(zip(edges, assignment, strict=True))
        r, v, e, _ = s.sharp_pass(board, shot=1)
        *_, stats = s.measured(board, r, v, e)
        labels += np.bincount(r[:, 22], minlength=12)
        hits += np.bincount(v[r[:, 22] == 1, 11], minlength=3)
        totals += [stats["equal_strict_odd_abstained"][1], stats["residual_strict"]]
    assert list(map(Fraction, exact["mean_appointment_status"])) == [
        Fraction(int(x), 64) for x in labels
    ]
    assert list(map(Fraction, exact["mean_acquired_held_formed"])) == [
        Fraction(int(x), 64) for x in hits[1:]
    ]
    assert Fraction(exact["mean_strict"]) == Fraction(int(totals[0]), 64)
    assert Fraction(exact["mean_strict_left"]) == Fraction(int(totals[1]), 64)
