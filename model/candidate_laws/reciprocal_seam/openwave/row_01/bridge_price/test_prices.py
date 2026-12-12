"""Verify the price calibration without the response or echo in the inverse."""

import json
from fractions import Fraction as F
from itertools import product

from mpmath import mp

from model.candidate_laws.reciprocal_seam.openwave.row_01.bridge_price import (
    infer,
    resident,
    run,
)

DATA = json.loads((run.HERE / "readings.json").read_text())


def test_reproduce():
    assert run.acquire(70) == DATA
    assert resident.record() == json.loads((run.HERE / "visits.json").read_text())


def test_resident_calibration():
    for t, k, f, g in product(
        [F(i, 8) for i in range(-12, 17)],
        [4, 5],
        [0, F(1, 13), -4],
        [F(-7, 5), 0, F(1, 18)],
    ):
        r = resident.replay(t, k, f, g, 11)
        expected = t if k == 4 else 1 - t
        prices = list(map(F, r["prices"]))
        assert prices == [
            g * ((x + 3) ** 2 - x**2) + 11 for x in (f, f - 3, f - 3 * expected)
        ]
        assert r["share"] == (str(expected) if g else None)
        assert [row[:4] for row in r["swaps"] if row[0:2] == [726, 1049]] == [
            [726, 1049, x, 6 - x] for x in [6, 0, 0, 6, 6, 0]
        ]
        # A meter reporting only net work across each reversible visit sees zero.
        assert sum(F(row[-1]) for row in r["swaps"] if row[0:2] == [726, 1049]) == 0


def test_bounds_and_remaining_probe():
    for row, age in product(DATA["rows"], ("base", "late")):
        key = row[age]
        assert abs(key[0][0] - key[1][0]) >= 3704688192
        assert abs(key[0][1] - key[1][1]) <= 1
        assert abs(key[0][2] - key[1][2]) <= 1
        for closing, bound in [(False, F(22, 10**10)), (True, F(6, 10**7))]:
            r = infer.infer(key, closing=closing)
            assert r and r["consistent"]
            assert abs(r["share"]) <= r["radius"]
            assert r["radius"] + abs(r["share"]) < bound
            if not closing:
                assert r["error"] < 7
            shift = 1 if row["inside"] == 0 else -4 if row["inside"] == 1 else 4
            parent = 3 if row["left"] else -3
            assert abs(r["gain_parent"] - F(shift * parent, 9)) < F(1, 10**6)


def test_changed_laws_and_failed_inversion():
    for row in DATA["controls"]:
        answer = infer.infer(row["base"])
        t = F(row["split"])
        if t == F(1, 2):
            assert answer is None
        else:
            assert answer["consistent"]
            assert abs(answer["share"] - t) <= answer["radius"]
            assert answer["radius"] < F(1, 10**7)
    bank = [v.copy() for v in DATA["rows"][18]["base"]]
    bank[-1][2] += 10000
    assert not infer.infer(bank)["consistent"]
    for v in bank:
        v[2] = 42
    assert infer.infer(bank) is None


def test_background_phase_alias():
    with mp.workdps(50):
        c = list(run.geometry())[1]
        whole = run.trial(c, 0, 1, "native")
        mimic = run.trial(c, 0, 1, "native", "3/2", "2.25")
        assert mimic["jump"] == whole["jump"]
        assert [r[:2] for r in mimic["base"][:2]] == [r[:2] for r in whole["base"][:2]]
        assert mimic["base"][0][-1] != mimic["base"][1][-1]
        a = infer.infer(mimic["base"])
        assert a and abs(a["share"] - F(3, 2)) <= a["radius"]


def test_unknown_phase_calibration_and_false_surcharge():
    # Two arbitrary independent changes and a linear combination. No echo needed.
    pairs = [(1, 1), (4, 2), (3, 7), (0, 0)]
    for g, offset in ((-17, 4200), (3, -21)):
        real = [[a, b, offset + g * (a + 3 * b)] for a, b in pairs]
        assert infer.infer(real, error=0)["share"] == F(1, 4)
        false = [[a, b, y + g * (b - a)] for a, b, y in real]
        a = infer.infer(false, error=0)
        assert a["share"] == 0 and a["consistent"]


def test_unsigned_half_mimics_zero_despite_separated_references():
    zero, whole, half = map(F, resident.replay(F(1, 2), 4, F(-3, 4))["prices"])
    assert abs(zero) != abs(whole)
    assert abs(half) == abs(zero) and half != zero
