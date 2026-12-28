"""Decode the remote source differences, retained signed aperture and held second pulse."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
old = runpy.run_path(str(HERE.parent / "read.py"))
read_books, assay, meter, signed, moment = (
    old[k] for k in ("read_books", "assay", "meter", "signed", "moment")
)
T, A, B, RECEIVER, Z, D, W, M = (
    32676884,
    32676979,
    32676891,
    32676887,
    32670723,
    32676880,
    32676882,
    32676893,
)
CUTS = tuple(
    map(
        F,
        (
            ".001",
            ".05",
            ".065",
            ".99",
            "1.01",
            "1.99",
            "2.01",
            "2.26",
            "2.27",
            "3.999",
            "4.001",
        ),
    )
)


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def purchase(row, roster, stock, hand):
    z, status, words = row
    local, paid = read_books(words, roster)
    if stock[z] < 2:
        assert status == 8 and not local
        return None
    v = roster[str(z)][0][hand[z]]
    assert status == 0 and paid == {(z, v, 0): 1}
    assert local == {z: [("out", v, 0)], v: [("in", z, 0)]}
    stock[z] -= 1
    stock[v] += 1
    hand[z] = (hand[z] + 1) % 3
    return v


def panel(p, roster, q, offsets, stock):
    sides = assay(p["doors"], roster, offsets)
    assert set(map(int, p["prices"])) == {T, A, B, RECEIVER, Z}
    first = {}
    for u in (T, A, B, RECEIVER, Z):
        w = p["prices"][str(u)]
        local, payments = read_books(w["words"], roster)
        assert len(local[u]) == sum(payments.values()) == w["free"] + 1
        assert (
            w["free"] == max(0, stock[u] - 1) and 2 + w["free"] - w["cost"] == stock[u]
        )
        doors = roster[str(u)][0]
        h = doors.index(local[u][0][1])
        assert local[u] == [
            ("out", doors[(h + i) % 3], 0) for i in range(len(local[u]))
        ]
        assert sides[u] == offsets[u][h]
        first[u] = doors[h]
    return {v: signed(sides[v] + q.get(v, 0) * stock[v]) for v in sides}, first


def prefix(row, roster, q, offsets, mode, x):
    live = mode in ("live", "held")
    active = [z for z, state in ((A, x == 1), (B, x >= 0)) if live and state]
    grants = [T] * (3 if live else (4 + x if mode == "direct" else 4))
    for z in (A, B):
        if z in active:
            grants.extend([z] * 3)
        else:
            grants.extend(v for v in roster[str(z)][0] if v != T)
            if live:
                grants.append(Z)
    grants += [Z] * (9 - len(grants))
    assert Counter(grants) == Counter(row["grants"]) and len(grants) == 9
    stock = Counter([A, B] + grants)
    hand = {z: (roster[str(z)][0].index(T) + 1) % 3 for z in (A, B)}
    hand[T] = roster[str(T)][0].index(RECEIVER)
    assert [z for z, _, _ in row["prime"]] == [z for z in active for _ in range(2)]
    for action in row["prime"]:
        assert purchase(action, roster, stock, hand) != T
    ready, starts = panel(row["ready"], roster, q, offsets, stock)
    assert starts[T] == RECEIVER
    if live:
        assert stock[T] == 3
    assert [z for z, _, _ in row["release"]] == ([] if mode == "held" else [A, B])
    for action in row["release"]:
        assert purchase(action, roster, stock, hand) == (
            T if action[0] in active else None
        )
    captured, starts = panel(row["capture"], roster, q, offsets, stock)
    assert (
        starts[T] == RECEIVER
        and stock[T] == {"live": 4 + x, "direct": 4 + x, "held": 3, "hand": 4}[mode]
    )
    return ready, captured, stock, hand


def measure(row, roster, q, offsets, stock, hand, mode, end, dose, sig, ref):
    stock, hand = stock.copy(), hand.copy()
    stock[D] += 42
    hand[D] = 0
    clocks = []
    aperture = None
    assert len(row["slots"]) == end
    for tick, slot in enumerate(row["slots"], 1):
        paid = Counter()
        if tick == 2:
            stock[A] += 3 * dose
            stock[Z] += 6 - 3 * dose
        if tick == end:
            stock[T if ref else Z] += 3
        actors = ([T] if sig and tick == 1 else []) + (
            [A] * (3 * dose) if tick == 2 else []
        )
        if tick == end:
            actors += [T] * 3 if (ref or mode == "echo") else []
        assert actors == [a[0] for a in slot["actions"]]
        for a in slot["actions"]:
            v = purchase(a, roster, stock, hand)
            if v is not None:
                paid[a[0], v, 0] += 1
                if tick == 1:
                    assert (a[0], v) == (T, RECEIVER)
                    aperture, newhand = panel(row["first"], roster, q, offsets, stock)
                    assert newhand[T] == B
        if paid[T, RECEIVER, 0]:
            assert paid[T, RECEIVER, 0] == 1
            clocks.append(tick)
        else:
            for _ in range(3):
                v = roster[str(D)][0][hand[D]]
                paid[D, v, 0] += 1
                stock[D] -= 1
                stock[v] += 1
                hand[D] = (hand[D] + 1) % 3
            assert stock[D] >= 1
        local, seen = read_books(slot["words"], roster)
        assert seen == +paid and local[RECEIVER] == [
            ("in", T if tick in clocks else D, 0)
        ]
    assert (aperture is None) == (row["first"] is None)
    assert row["receiver"] == "".join(s["words"][str(RECEIVER)] for s in row["slots"])
    end_inv, _ = panel(row["final"], roster, q, offsets, stock)
    center, err = F(len(clocks)), F(0)
    if len(clocks) == 2:
        re, _, delta = moment(4, clocks[1] - clocks[0])
        center += 2 * re
        err = 2 * delta
    results = []
    for bits, value, error in zip(
        row["reports"], (center, F(len(clocks))), (err, 0), strict=True
    ):
        above = []
        for words, cut in zip(bits, CUTS, strict=True):
            local, sends = read_books(words, roster)
            assert sends == {
                (u, v, 0): 1 for u in (RECEIVER, M) for v in roster[str(u)][0]
            }
            assert abs(value - cut) > error
            yes = local[W] == [("in", RECEIVER, 0), ("in", M, 0)]
            assert yes or local[W] == [("in", M, 0), ("in", RECEIVER, 0)]
            assert yes == (value > cut)
            above.append(yes)
        results.append(
            (
                max([0] + [t for t, v in zip(CUTS, above) if v]),
                min(t for t, v in zip(CUTS, above) if not v),
            )
        )
    return aperture, end_inv, clocks, results


def diff(a, b):
    return {z: signed(a[z] - b[z]) for z in a if a[z] != b[z]}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = read(HERE / "books.json.gz")
    prior = read(PI / "joint/recurring_charge/books.json.gz")
    assert len(data) == 24
    for pr in (0, 1):
        (roster,) = [
            p["roster"] for p in prior["panels"] if p["priority"] == pr and not p["gap"]
        ]
        q, offsets = meter(roster, prior["support"], prior["reporters"])
        assert len(offsets) == 85 and [q.get(z, 0) for z in (T, A, B, RECEIVER, Z)] == [
            1,
            0,
            0,
            0,
            0,
        ]

        def key(mode, x):
            return data[f"{pr}/{mode}/{x}"]

        observed = {}
        brackets = {}
        for role in ("live", "direct", "hand", "held"):
            for x in (-1, 0, 1):
                opening = key(role, x)
                ready, captured, stock, hand = prefix(
                    opening["start"], roster, q, offsets, role, x
                )
                observed[role, x, "ready"] = ready
                observed[role, x, "capture"] = captured
                for code, row in opening["trials"].items():
                    mode, clock, shutters = code.split("/")
                    end = int(clock)
                    dose, sig, ref = (
                        (int(shutters), 1, 0)
                        if mode == "echo"
                        else (0, *map(int, shutters))
                    )
                    aperture, final, hits, powers = measure(
                        row, roster, q, offsets, stock, hand, mode, end, dose, sig, ref
                    )
                    if sig:
                        assert aperture == captured
                    observed[role, x, code] = final
                    if mode == "first":
                        assert hits == ([1] if sig else []) + ([end] if ref else [])
                        zero = key("live", 0)["trials"][code]
                        assert (
                            row["receiver"] == zero["receiver"]
                            and row["reports"] == zero["reports"]
                        )
                        if role == "live" and x == 0:
                            brackets[end, sig, ref] = powers[0]
                    else:
                        more = stock[T] + dose >= 5
                        assert hits == ([1, end] if more else [1])
                        if more:
                            assert powers[0] == (
                                (F(".05"), F(".065"))
                                if end == 7
                                else (F("3.999"), F("4.001"))
                            )
                        else:
                            assert powers[0] == (F(".99"), F("1.01"))
                    if role == "direct":
                        assert row == key("live", x)["trials"][code]
                if role == "live":
                    aligned = opening["aligned"]
                    extra = stock.copy()
                    h = hand.copy()
                    extra[A] += 3
                    credit = []
                    for action in aligned["turn"]:
                        assert action[0] == A
                        credit.append(purchase(action, roster, extra, h))
                    assert len(credit) == len(set(credit)) == 3 and credit.count(T) == 1
                    absolute, doors = panel(aligned["cut"], roster, q, offsets, extra)
                    assert (
                        absolute[T] == x and doors[T] == RECEIVER and extra[T] == 5 + x
                    )
                    observed[role, x, "aligned"] = absolute
                    for code, row in aligned["trials"].items():
                        mode, end, switch = code.split("/")
                        sig, ref = map(int, switch) if mode == "first" else (1, 0)
                        aperture, _, hits, _ = measure(
                            row,
                            roster,
                            q,
                            offsets,
                            extra,
                            h,
                            mode,
                            int(end),
                            0,
                            sig,
                            ref,
                        )
                        if sig:
                            assert aperture == absolute
                        if mode == "first":
                            standard = key("live", 0)["trials"][code]
                            assert (
                                row["receiver"] == standard["receiver"]
                                and row["reports"] == standard["reports"]
                            )
                        else:
                            assert hits == ([1, int(end)] if x >= 0 else [1])
                    for label, z in (("park", Z), ("local", T)):
                        held = opening["triplet"][label]
                        extra = stock.copy()
                        extra[z] += 3
                        same, doors = panel(held["cut"], roster, q, offsets, extra)
                        assert same == captured and doors[T] == RECEIVER
                        for time, row in held["trials"].items():
                            end = int(time)
                            aperture, _, hits, _ = measure(
                                row,
                                roster,
                                q,
                                offsets,
                                extra,
                                hand,
                                "echo",
                                end,
                                0,
                                1,
                                0,
                            )
                            assert aperture == captured
                            assert hits == (
                                [1, end] if label == "local" or x == 1 else [1]
                            )
        for x in (-1, 1):
            for code in ("ready", "capture", "aligned", *key("live", x)["trials"]):
                expected = A if x == 1 else B
                assert diff(observed["live", x, code], observed["live", 0, code]) == {
                    expected if code == "ready" else T: x
                }
        widths = []
        for end in (8, 11):
            widths.append(
                sum(b - a for (time, _, _), (a, b) in brackets.items() if time == end)
            )
        assert widths == [F(".056"), F(".051")]
        re, _, rad = moment(4, 3)
        assert abs(re) + rad < F(".118")
        assert sum(v * v for v in widths) < F(".041") ** 2 * 4 * F(".989") * (
            1 - F(".118")
        )
    print(
        "Remote signed differences at A (+1) or B (-1) arrive at T. All 85 readings agree pointwise before and after the first T→O aperture."
    )
    print(
        "Same-credit first-pulse shutters are identical at both reference phases. An unfunded second pulse returns only from the transported surplus."
    )
    print(
        "A neutral donor turn enables the reference pulse; a second enables the shortage pulse. All direct cut substitutes reproduce the complete trial."
    )
    print(
        "Three additional units preserve the complete signed inventory and enable the missing unfunded second pulse on the shortage."
    )
    print(
        "A common neutral turn places absolute target readings at -1,0,+1; the matching first pulse preserves each, across both reference phases."
    )
    print("420 exposures, 9240 positively reported thresholds, both priorities.")


if __name__ == "__main__":
    main()
