"""Two local reconstructions and their failure controls on the same archives."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

import pytest


ROOT = Path(__file__).parent / "experiments" / "clock_crossing" / "common_source"
SLOTS = run_path(str(ROOT / "slots.py"))
READER = SLOTS["D"]
P = READER["P"]
V = P["READER"]
A, C = V["A"], V["C"]


def test_separated_and_bulk():
    V["check"]()


def test_single_deposits():
    P["check"]()


def test_local_costs():
    READER["check"]()


def test_previous_payer():
    SLOTS["check"]()


def test_repeated_word_needs_a_holdout():
    assert READER["repeated"](bytes([0, 3])*17257) == bytes([0, 3])
    bad = bytearray([0, 3])*17257
    bad[-3] = 4
    with pytest.raises(AssertionError):
        READER["repeated"](bytes(bad))


def test_changed_payload_breaks_pairing():
    data = A["load"](63427)
    words = [bytes.fromhex(w) for w in data["opening"]]
    v = 3
    i = next(i for i, x in enumerate(words[v]) if x % 8 >= 3)
    words[v] = words[v][:i]+bytes([words[v][i] ^ 8])+words[v][i+1:]
    with pytest.raises(AssertionError):
        A["match"](data, words)


def test_current_ellipse_against_every_pair():
    data = A["load"](63428)
    pred = V["calibration"](A["load"](63427))[3]
    log = A["local"](data, data["trials"][0], 3)
    flux = [v for _, v in C["marks"](log, 0)][:61]
    k = pred["k"]
    a, b, d = k[0][0], k[0][1], k[1][1]
    direct = []
    for i, j in combinations(range(len(flux)), 2):
        x, y, z = [v-u-(j-i)*w for u, v, w in
                   zip(flux[i], flux[j], pred["current"], strict=True)]
        assert x+y+z == 0
        direct.append((d*x*x - 2*b*x*y + a*y*y)/(a*d-b*b))
    assert C["diameter"](flux, pred) == max(direct)


def test_star_response_and_joint_consumption():
    j = P["local"](A["load"](63427))
    for u in READER["DOORS"]:
        for v in READER["DOORS"]:
            work = j[u, v]-j[u, 3]-j[3, v]+j[3, 3]
            assert work == (F(13, 20) if u == v else F(7, 40))
    joint = P["from_one_book"](j, [6, 12])[1][3]
    separate = sum(P["from_one_book"](j, [u])[1][3] for u in (6, 12))
    assert joint == F(3278, 3737) < 1 < separate == F(1639, 1319)


def test_recurrence_checks_order_as_well_as_counts():
    # The same receipts on two possible groupings if a shared slot goes missing.
    assert list(SLOTS["readings"]([0, 1, 2, 0])) == [0, 1, 2, 3]
    assert list(SLOTS["groups"]([3, 4, 5, 0, 1, 2, 3])) == [0, 0, 0, 1]
    assert list(SLOTS["groups"]([3, 0, 4, 5, 1, 2, 3])) == [0, 1, 1, 2]


def test_equal_response_distinct_payers():
    run_path(str(ROOT / "order.py"))["check"]()


def test_two_remaining_phases():
    run_path(str(ROOT / "phase.py"))["check"]()
