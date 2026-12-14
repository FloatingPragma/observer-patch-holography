"""Reverse echo and the two independent timing obstructions."""

from fractions import Fraction as F
import json
from math import ceil

from . import both_replies as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_both_directions():
    check(m.read(), DATA)
    src = json.loads(m.rim.pair.m.flat_strength.finite_surplus.OUT.read_bytes())
    for key, rows in DATA["reverse"].items():
        odd = 3 - 4 * src[key]["repeat_16"]
        for i, r in enumerate(rows):
            assert r["terminal"][-1] == [6, 6, 8][i]
            rates = r["double_difference"]
            exact = (1 + 21 * odd) / 192 if i < 2 else (1 + 11 * odd) / 128
            assert abs(rates[-1] - exact) < 1e-12
            assert all(x == 0 for x in rates[:-1])
            assert (
                abs(sum(r["hit_and_final_match"][1][0]) * 1.5 - (5 + 3 * odd) / 12)
                < 5e-12
            )
    assert DATA["measured_flat_nonflight"] is DATA["measured_epoch"] is None


def test_lengths():
    # Independently bound using a step supported at the greatest x.
    scores = []
    for j in range(2915, 3150):
        a, b = F(j, 10000), F(j + 1, 10000)
        margin = m.lower(a, b)
        if margin is None:
            continue
        u = m.rim.cap(b, 3, F(".0011")) - 1
        end = (1 - 0.22829 / float(u)) ** (1 / 3)
        length = float(m.rim.energy(a, 3, F(".0011"))) / 0.7143
        score = 2 + (0.93 * (1 + float(u) * (1 - end)) - 3) * length
        assert score >= float(margin) - 1e-14
        scores.append(float(margin))
    assert 0.042 < min(scores) < 0.044


def test_all_appointments_and_subcount_guard():
    for key, settings in DATA["synthetic"].items():
        ref = settings["flat"]
        # A truly withheld launch for .05 ticks with the next sample fixed.
        assert ceil(0.05 + ref["leg"] - ref["epoch"]) == (2 if key == "zero" else 1)
        assert (ref["out_of_relay"] - ref["into_relay"] > 0.934) == (key == "zero")
        for row in [ref, *settings["full_endpoints"]]:
            p, leg = row["epoch"], row["leg"]
            # Emissions on every operative contact. Extremes cover all
            # affine tick gains up to the very long two-tag horizon.
            for n in [0, 1, 2, 3, 4, 63, 64, 65, 128, 2**29 + 4]:
                for r in [1, 1 + 3e-14]:
                    for z in [1, 1 + 3e-14]:
                        assert ceil((n * z + leg - p) / r) == n + 1
                        assert ceil((n * r + p + leg) / z) == n + 1
            # Each hit at launch+2. A one-count wait leaves the same reply.
            for launch in [0, 1]:
                for wait in [0, 1, 2]:
                    last_relay = launch + 4 + wait - wait % 2
                    for r in [1, 1 + 3e-14]:
                        for z in [1, 1 + 3e-14]:
                            physical = last_relay * r + p + leg
                            assert ceil(physical / z) - launch == [5, 5, 7][wait]
                            extra = physical - launch * z - 4 * leg - 2 * (wait // 2)
                            assert 0 < extra < 2
                            if key == "zero":
                                assert abs(extra - 1.9995) < 1e-12
            assert abs(row["extra"] - (3 - 2 * leg + row["into_relay"])) < 1e-13
        for row in settings["full_endpoints"]:
            change = row["epoch"] - ref["epoch"]
            assert (change > 0.021) == (key == "zero")
            if key == "zero":
                # Keeping the original epoch loses the changed inbound bin.
                assert ceil(row["leg"] - ref["epoch"]) == 2
