"""Physical contact equations, far-electron ambiguity, and a held terminal-word test."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOBILE = HERE.parent.parent
TWO = run_path(str(MOBILE / "centre/cycle.py"))
SINGLE = run_path(str(MOBILE / "single_redemption/read.py"))
C, N, T, M, Z, P, W, Y = SINGLE["CREW"]
NEAR, NEXT, SHARED, BACK, FAR = TWO["R"]["PAIRS"]
assert NEAR == (P, Y)
workers = set(SINGLE["CREW"]) | set(TWO["WORK"])
neighbours = SINGLE["G"]["PEERS"]


def alternative(v):
    h = {C: 0, N: 0, T: 1, M: -2, Z: 1, W: -1 - v}
    for pair, weight in zip(
        (NEAR, NEXT, SHARED, BACK, FAR),
        (v, 2 * v, 5 * v - 1, 8 * v - 2, 1),
        strict=True,
    ):
        h.update(dict.fromkeys(pair, weight))
    # Fill actual perimeter contracts on the eight- and ten-worker apertures.
    h.update(
        {
            32674305: 0,
            33360898: 1,
            33363996: 3 - 2 * v,
            33358340: 3,
            33358348: -3,
            33358366: -3,
            32670726: -3 * (1 + v),
            32676864: 0,
            33363999: 19 * v - 6,
            33360926: 19 * v - 6,
            33363982: 4 - 8 * v,
            33360919: 4 - 8 * v,
        }
    )
    for u in workers:
        adj = neighbours(u)
        assert 3 * h[u] == sum(h[x] for x in adj), (u, adj)
        offsets = [h[u] - h[x] for x in adj]
        assert sum(offsets) == 0
        for k in range(3):
            assert -h[u] + h[adj[k]] + offsets[k] == 0
    return h


# Six Y and eleven F less five P; zero at the eighth outlet is a control.
EXIT_DIFFERENCE = {
    32674305: 2,
    33358336: -1,
    33360898: 1,
    33360919: 2,
    33360926: 1,
    33363973: 0,
    33363982: 5,
    33363999: 2,
}


# Eight P and three far mates less three Y and eight F, eleven admissions each.
EQUAL_DIFFERENCE = dict.fromkeys(EXIT_DIFFERENCE, 0)
EQUAL_DIFFERENCE.update({N: 3, T: 1, 33363982: -3, 33363999: -1})


def settlement(start, deposits):
    state = start
    exits = Counter()
    for source in deposits:
        state, outlet = TWO["pay"](state, source)
        exits[outlet] += 1
    return state, exits


def payment_relation():
    # Every move uses the native three ordered doors. These two finite words
    # differ in paid amounts but end at the very same full detector setting.
    states = set(TWO["decoder"]()[0].values())
    assert len(states) == 11880
    F = FAR[0]
    control_matches = 0
    assert TWO["COUNT"] == 59049
    for start in range(TWO["COUNT"]):
        left, a = settlement(start, [P] * 5)
        right, b = settlement(start, [Y] * 6 + [F] * 11)
        control_matches += left == right
        if start in states:
            assert left == right
        b.subtract(a)
        assert b == Counter(EXIT_DIFFERENCE)
        left, a = settlement(start, [P] * 8 + [FAR[1]] * 3)
        right, b = settlement(start, [Y] * 3 + [F] * 8)
        assert left == right
        a.subtract(b)
        assert a == Counter(EQUAL_DIFFERENCE)
    assert control_matches == 40831
    return len(states)


def account_checks():
    unit, half = alternative(Fraction(1)), alternative(Fraction(1, 2))
    anchors = (T, Z, C, N, *FAR)
    assert (
        [unit[u] for u in anchors] == [half[u] for u in anchors] == [1, 1, 0, 0, 1, 1]
    )
    assert [unit[u] for u in NEAR] == [1, 1] and [half[u] for u in NEAR] == [
        Fraction(1, 2)
    ] * 2
    for h in (unit, half):
        assert h[P] + 11 * h[FAR[0]] == sum(
            n * h[u] for u, n in EXIT_DIFFERENCE.items()
        )
        assert 5 * h[P] == 6 - 3 * h[33363982] - h[33363999]
        assert h[P] - h[Y] == 0
        assert 5 * h[P] - (6 * h[Y] + 11 * h[FAR[0]]) == -h[P] - 11
    print(len(workers), "distinct workers on the two instruments; P = Y = 1 or 1/2")
    print(
        payment_relation(),
        "recurrent detector settings; 5P and 6Y+11F close identically",
    )
    print("Equal-admission challenge matches all 59,049 openings:", EQUAL_DIFFERENCE)
    print("5P versus 6Y+11F matches 40,831 working settings:", EXIT_DIFFERENCE)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def native_books():
    reader = run_path(str(MOBILE / "centre/continuous_read.py"))
    data = load(HERE / "receipts.json.gz")
    anchors = load(MOBILE / "centre/books.json.gz")
    F = FAR[0]
    doses = {
        "eightPthreeMate": (8, False, {P: 7, FAR[1]: 3}),
        "threeYeightF": (8, True, {Y: 3, F: 8}),
        "fiveP": (8, False, {P: 4}),
        "sixYelevenF": (8, True, {Y: 6, F: 11}),
        "threePthreeF": (8, False, {P: 2, F: 3}),
        "blank": (8, True, {}),
        "F": (8, True, {F: 1}),
        "farMate": (8, True, {FAR[1]: 1}),
        "P": (8, False, {}),
        "Y": (8, True, {Y: 1}),
    }
    assert set(data) == {"1/5", "-1/6"}
    # Four actual turns give the second, two-outlet calibration identity.
    a, upper, lower = NEXT[0], SHARED[0], BACK[0]
    near_neutral, near_unit = N, T
    far_edge, lower_edge = 33363982, 33363999
    assert set(neighbours(P)) == {Y, a, near_neutral}
    assert set(neighbours(a)) == {P, upper, near_unit}
    assert set(neighbours(FAR[0])) == {FAR[1], lower, far_edge}
    assert set(neighbours(lower)) == {FAR[0], upper, lower_edge}
    for key, rows in data.items():
        assert set(rows) == set(doses)
        width = int(key.split("/")[1])
        for k, row in rows.items():
            reader["bilateral"](row, anchors[key], width, doses[k])
            for worker in (P, a, FAR[0], lower):
                emissions = [
                    c for c in bytes.fromhex(row["pages"][str(worker)]) if c < 3
                ]
                assert len(emissions) >= 3
                assert all(b == (a + 1) % 3 for a, b in zip(emissions, emissions[1:]))

        def outlet_receipts(row, outlet):
            words = bytes.fromhex(row["pages"].get(str(outlet), ""))
            return sum(code >= 3 for code in words)

        for first, second, deltas in [
            ("sixYelevenF", "fiveP", EXIT_DIFFERENCE),
            ("eightPthreeMate", "threeYeightF", EQUAL_DIFFERENCE),
        ]:
            x, y = rows[first], rows[second]
            for outlet, excess in deltas.items():
                assert outlet_receipts(x, outlet) - outlet_receipts(y, outlet) == excess
                (payer,) = [u for u in TWO["WORK"] if outlet in neighbours(u)]
                slot = neighbours(payer).index(outlet)

                def paid(row):
                    return bytes.fromhex(row["pages"][str(payer)]).count(slot)

                assert paid(x) - paid(y) == excess
        for i, (receiver, _, pilot) in enumerate(reader["READERS"]):
            words = {
                k: bytes.fromhex(row["pages"][str(receiver)]) for k, row in rows.items()
            }
            tick = bytes([reader["R"]["SLOT"](pilot, receiver)])
            marks = {k: w.split(tick) for k, w in words.items()}
            assert all(len(m) == 772 and not m[-1] for m in marks.values())
            tails = {k: tick.join(m[387:]) for k, m in marks.items()}
            values = {
                k: reader["BASE"]["C"]["value"](reader["BASE"]["read"](i, v.hex()))
                for k, v in tails.items()
            }
            assert (
                (values["P"] - values["blank"]) % 30
                == (values["Y"] - values["blank"]) % 30
                == 11
            )
            assert (values["F"] - values["blank"]) % 30 == 29
            assert (
                values["threePthreeF"] == values["blank"]
                and tails["threePthreeF"] != tails["blank"]
            )
            assert (
                words["fiveP"] != words["sixYelevenF"]
                and tails["fiveP"] == tails["sixYelevenF"]
            )
            assert marks["sixYelevenF"][:386] == marks["fiveP"][:386]
            assert tails["eightPthreeMate"] == tails["threeYeightF"]
            assert marks["eightPthreeMate"][:386] == marks["threeYeightF"][:386]
            assert (words["eightPthreeMate"] == words["threeYeightF"]) == (i == 0)
            assert (
                len(marks["eightPthreeMate"][386]) - len(marks["threeYeightF"][386])
            ) == -i
            price = {k: reader["income"](i, v.hex()) for k, v in words.items()}
            expected = {
                "eightPthreeMate": (385, 275),
                "threeYeightF": (385, 770),
                "F": (14, 91),
                "farMate": (19, 41),
                "P": (41, 19),
                "Y": (91, 14),
                "blank": (0, 0),
                "fiveP": (205, 95),
                "sixYelevenF": (700, 1085),
                "threePthreeF": (165, 330),
            }
            assert price == {k: pair[i] for k, pair in expected.items()}
            # In each work account an incoming receipt is priced 495 at its
            # own terminal and zero elsewhere. P and Y prices need not agree.
            assert receiver not in (near_neutral, near_unit, far_edge)
            assert (
                8 * price["P"] - 3 * price["Y"]
                == 8 * price["F"]
                - 3 * price["farMate"]
                - 495 * (receiver == lower_edge)
                == (55, 110)[i]
            )
            assert len(marks["sixYelevenF"][386]) - len(marks["fiveP"][386]) == i + 1
            print(
                key,
                receiver,
                price,
                "work units; extra intake receipts for seventeen versus five admissions",
                i + 1,
            )


if __name__ == "__main__":
    assert __debug__
    account_checks()
    native_books()
