"""Check both settled sharp outcomes and the actual scope of the booking."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json

from . import settled_bc as s


def test_both_archives_and_booked_sibling():
    data = s.report()
    assert data == json.loads(s.OUT.read_text())
    bank = data["bank"]
    pin = sha256(
        json.dumps(bank, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    assert pin == "d3cc6e37ba58ab94205e547ee40b1fbea6987528ec463a47f6736907c0817e63"
    assert data["settled_charge"] == [0, 0, -3, 0, -3, 1, 1, 1, 1, 1, 0]
    assert data["types"] == [0, 4, 5, 4, 5, 1, 1, 1, 1, 1, 0]
    assert [e["name"] for e in data["edges"]] == "GA AB BC CD DE EH AJ BK DL EF".split()
    assert [e["name"] for e in data["edges"] if "idle" in e] == ["DL"]
    assert data["edges"][8]["idle"] == dict(issuer="L", outward=4, returned=0)
    for i, key in enumerate(data["guide"]):
        target = key // 4 * 4 + (0 if key % 4 == 3 else 3)
        status, slot = bank["terminal"][i]
        assert bank["neighbours"][i][slot] == target
        assert (status == 1) == (data["order"][i] == "L")
    assert bank["terminal"][2:4] == [[3, 1], [7, 1]]
    assert bank["primary"][2][:4] == [2, 1, 2, 0]
    assert bank["primary"][3][:4] == [0, 1, 2, 2]
    for i in [2, 3]:
        assert bank["electric"][i][3:5] == [s.ABSENT] * 2
        assert bank["electric"][i][7] == s.ABSENT
    assert bank["electric"][3][0] == s.ABSENT  # C abstained on another link.


def test_strict_pair_one_draw_and_opposite_control():
    data = s.report()
    assert data["edges"][2]["receipts"] == [18, 24]
    for i, j, stocks, alternative in [(2, 3, (6, 0), 3), (3, 2, (0, 6), -3)]:
        pre = s.electric.CHARGE_THIRDS[stocks[0]]
        outcomes = Counter()
        for term in s.electric.repair_terms(*stocks):
            outcomes[term.flux] += abs(term.amplitude) ** 2
            assert term.flux == s.electric.CHARGE_THIRDS[term.left] - pre
        assert outcomes == {0: Fraction(1, 2), alternative: Fraction(1, 2)}
        primary = dict(
            observer=data["guide"][i],
            unit="e/3",
            seams=[
                dict(
                    peer=data["guide"][j],
                    slot=data["bank"]["primary"][i][3],
                    outward_flux=[dict(flux_change=x) for x in sorted(outcomes)],
                )
            ],
        )
        for shot, change in [(0, 0), (1, alternative)]:
            reading = s.electric.sharp_readings(primary, data["seed"], shot)
            assert reading["seams"][0]["outward_flux_change"] == change
        assert pre == data["settled_charge"][i]


def test_charge_degenerate_swaps_and_unknown_baseline():
    data = s.report()
    allowed = [(1, 2, 3) if k == 1 else (k,) for k in data["types"]]
    for word in product(*allowed):
        for edge in data["edges"]:
            u, v = [word[data["order"].index(k)] for k in edge["name"]]
            a = Fraction(-7, 5)
            forward = s.electric.swap_term(u, v, a)
            delta = edge["settled_swap_if_applied"]
            assert forward.flux == a + delta
            # A free field increment, if present, need not vanish on reversal.
            b = Fraction(1, 17)
            backward = s.electric.swap_term(
                forward.left, forward.right, forward.flux + b
            )
            assert (backward.left, backward.right, backward.flux) == (u, v, a + b)
