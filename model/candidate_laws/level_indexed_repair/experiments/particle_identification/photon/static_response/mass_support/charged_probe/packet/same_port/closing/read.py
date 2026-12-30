"""Reconstruct each local closing bill and read its independent exterior catchers."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PACKET = HERE.parents[1]
OLD = run_path(str(PACKET / "read.py"))
STATIC = OLD["OLD"]["STATIC"]
load, payment = OLD["load"], OLD["payment"]
BANKS = ((0, 0, 0, 1, 0, -1), (2, -2, -2, 1, 0, 1))


def audit(book, chart):
    sent, got = Counter(), Counter()
    for name, raw in book.items():
        u = int(name)
        for op in bytes.fromhex(raw):
            assert op < 6
            if op < 3:
                sent[u, chart[name][0][op]] += 1
            else:
                got[chart[name][1][op - 3], u] += 1
    assert sent == got
    return sent


def quote(bid, u, chart):
    price, ticket = bid
    sender, _, side = payment(ticket, chart)
    assert sender == u and price in (0, 1)
    return 2 - price, side


def signed_totals(book, sites, dose):
    catches = [len(bytes.fromhex(book.get(str(u), ""))) for u in sites[12:]]
    return tuple(
        F(sum(n * weights[k // 2] for k, n in enumerate(catches)), dose)
        for weights in BANKS
    )


def payouts(data, chart, initial):
    sites = data["sites"]
    result = {}
    for key, (dose, book) in data["payout"].items():
        recipe = tuple(map(int, key.split(",")))
        assert (
            len(recipe) == 12 and min(recipe) >= 0 and set(map(int, book)) <= set(sites)
        )
        edges = audit(book, chart)
        for j, u in enumerate(sites):
            ops = bytes.fromhex(book.get(str(u), ""))
            sent = [v for v in ops if v < 3]
            if j < 12:
                assert len(sent) % 3 == 0 and all(
                    v == (initial[j] + n) % 3 for n, v in enumerate(sent)
                )
                assert (len(ops) - len(sent)) + dose * recipe[j] == len(sent)
            else:
                assert not sent and all(v in sites[:12] for v, w in edges if w == u)
        assert sum(
            len(bytes.fromhex(book.get(str(u), ""))) for u in sites[12:]
        ) == dose * sum(recipe)
        result[recipe] = signed_totals(book, sites, dose)
    return result


def local_bill(test, owners, chart, initial, finish):
    edges = audit(test["book"], chart)
    grants = {int(u): n for u, n in test["grants"].items()}
    assert set(grants) == set(owners) and min(grants.values()) >= 0
    assert all(u in owners for u, v in edges)
    signed = Counter()
    for u in owners:
        stock, hand = initial[u]
        ops = bytes.fromhex(test["book"][str(u)])
        paid = [v for v in ops if v < 3]
        assert all(v == (hand + j) % 3 for j, v in enumerate(paid))
        assert len(paid) in (4, 5, 6) and chart[str(u)][0][paid[-1]] == finish[u]
        assert stock + grants[u] + len(ops) - 2 * len(paid) == 1
        assert quote(test["closed"][str(u)], u, chart) == (1, (paid[-1] + 1) % 3)
        signed[u] -= grants[u]
    for (u, v), n in edges.items():
        if v not in owners:
            signed[v] += n
    return signed


def main():
    data = load(HERE / "books.json.gz")
    prior = load(PACKET / "books.json.gz")
    static = load(STATIC / "books.json.gz")
    sites = data["sites"]
    chart = prior["chart"]
    assert sites == prior["sites"] == static["sites"]
    scores = payouts(data, chart, static["initial"])
    gains = [scores[tuple(int(k == j) for j in range(12))] for k in range(12)]
    # Check each new single-source standard against the previous singly
    # cleared six-source flights; they used different catcher permissions.
    ring = run_path(str(STATIC / "read.py"))
    paths, _, _ = ring["read_records"](static, ring["MOUNTS"])
    for j in range(6):
        shots = paths[f"far/{j}"]
        assert (
            tuple(
                F(sum(bank[(path[-1] - 12) // 2] for path in shots), len(shots))
                for bank in BANKS
            )
            == gains[j]
        )
    unit = gains[3]
    assert unit == (F(16, 55), F(4, 55))
    assert gains[4] == (0, 3 * unit[1])
    rows = data["rows"]
    terminals = set(sites[12:])
    landmarks = [u for u in terminals if len(chart[str(u)][1]) == 2]
    assert landmarks == [33358340]
    (companion,) = terminals.intersection(chart[str(landmarks[0])][1])
    assert companion == 32670723
    landmark_counts = []
    slots = []
    for x_index in (3, 5, 1):
        recipe = tuple(int(j == x_index) for j in range(12))
        dose, book = data["payout"][",".join(map(str, recipe))]
        assert dose == 770
        counts = Counter(
            code - 3 for u in sites[12:] for code in bytes.fromhex(book.get(str(u), ""))
        )
        slots.append(tuple(counts[k] for k in range(3)))
        landmark_counts.append(
            tuple(
                len(bytes.fromhex(book.get(str(u), "")))
                for u in (landmarks[0], companion)
            )
        )
    assert landmark_counts == [(36, 27), (36, 69), (148, 69)]
    assert slots == [(36, 358, 376), (36, 386, 348), (148, 246, 376)]
    used = set()
    rotated_books = {}

    def convert(diff, origin, setting):
        arms = []
        for sign in (1, -1):
            recipe = tuple(max(0, sign * diff[u]) for u in sites[:12])
            assert all(u in sites[:12] for u in diff)
            used.add(recipe)
            dose, journals = data["payout"][",".join(map(str, recipe))]
            # The terminal books contain only receipts from one known neighbour.
            # Decoding the payer identity removes arbitrary incoming port numbers.
            report = []
            for k in range(6):
                j = (origin + k) % 6
                pair = []
                for terminal in sites[12 + 2 * j : 14 + 2 * j]:
                    raw = bytes.fromhex(journals.get(str(terminal), ""))
                    assert all(
                        chart[str(terminal)][1][code - 3] == sites[6 + j]
                        for code in raw
                    )
                    pair.append(len(raw))
                report.append(tuple(pair))
            complete = (dose, tuple(report))
            assert complete == rotated_books.setdefault((setting, sign), complete)
            arms.append(scores[recipe])
        return tuple((a - b) / n for a, b, n in zip(*arms, unit, strict=True))

    assert len(rows) == 21
    for i in (1, 3, 5):
        loc = [(i + k) % 6 for k in range(5)]
        s, a, x, y, z = [sites[k] for k in loc]
        normalized = [
            tuple(v / n for v, n in zip(gains[j], unit, strict=True)) for j in loc[2:4]
        ]
        gx, gy = normalized
        ref = {}
        observed = {}
        for mode in ("blank", "flight", "local"):
            for cut in (2,) if mode == "blank" else (2, 3, 4):
                row = rows[f"{i}/{mode}/{cut}"]
                assert set(row["quotes"]) == {str(x), str(y)}
                if mode == "blank":
                    assert not row["science"]
                    old_panel = prior["rows"][f"{i}/0/bypass"]["quiet"]
                else:
                    original = prior["rows"][
                        f"{i}/0/" + ("both" if mode == "flight" else "bypass")
                    ]
                    old = original["science" if mode == "flight" else "localX"]["cuts"][
                        cut if mode == "flight" else cut - 2
                    ]
                    assert row["science"] == old["book"]
                    assert OLD["route"](
                        row["science"], s if mode == "flight" else x, chart
                    ) == (
                        [s, a, x, y, x][: cut + 1]
                        if mode == "flight"
                        else [x, y, x][: cut - 1]
                    )
                    old_panel = old["panel"]
                stocks, hands = OLD["panel"](old_panel, chart)
                initial = {u: quote(row["quotes"][str(u)], u, chart) for u in (x, y)}
                assert all(initial[u] == (stocks[u], hands[u]) for u in (x, y))
                assert len(row["assays"]) == 8
                for key, test in row["assays"].items():
                    side, label, order = key.split("/")
                    owners = {"X": [x], "Y": [y], "pair": [x, y]}[label]
                    assert order == "0" or (label == "pair" and order == "1")
                    final = (
                        {x: sites[6 + loc[2]], y: sites[6 + loc[3]]}
                        if side == "rim"
                        else {x: a, y: z}
                    )
                    bill = local_bill(test, owners, chart, initial, final)
                    if mode == "blank":
                        ref[key] = bill
                        continue
                    bill.subtract(ref[key])
                    # These are actual external grants/deliveries, in source
                    # units before choosing any signed terminal valuation.
                    first, middle, last = ({x: 1}, {x: 1, y: -1}, {x: 2, y: -1})
                    y_bills = ({}, {y: 1}, {y: 1, x: -1})
                    wanted = (
                        (first, middle, last)[cut - 2]
                        if label == "X"
                        else y_bills[cut - 2]
                        if label == "Y"
                        else first
                    )
                    assert {u: n for u, n in bill.items() if n} == wanted
                    actual = convert(bill, loc[2], (cut, label))

                    expected = []
                    for qx, qy in zip(gx, gy, strict=True):
                        xx, yy = {
                            2: (qx, 0),
                            3: (qx - qy, qy),
                            4: (2 * qx - qy, qy - qx),
                        }[cut]
                        expected.append({"X": xx, "Y": yy, "pair": xx + yy}[label])
                    assert actual == tuple(expected)
                    assert actual == observed.setdefault((cut, label), actual)
        print(
            "Launcher",
            s,
            "exterior readings at X,Y on return:",
            observed[4, "X"],
            observed[4, "Y"],
        )
        if i == 1:
            assert observed[4, "X"] == (2, -1) and observed[4, "Y"] == (-1, 2)
            assert observed[3, "X"] == (1, -2) and observed[3, "Y"] == (0, 3)
            for cut in (2, 3, 4):
                assert observed[cut, "pair"] == (1, 1)
            assert [sum(observed[k, "X"]) / 2 for k in (2, 3, 4)] == [
                1,
                F(-1, 2),
                F(1, 2),
            ]
    for j in range(12):
        used.add(tuple(int(k == j) for k in range(12)))
    assert used == scores.keys() and len(rotated_books) == 18
    print(
        "Both local cash-outs, joint closure, alternate last doors, reversed service and local replacement agree."
    )
    print(
        "Independent X standards per 770 grants: 224 and 56; the midpoint meter attains maximum lift error 3/2."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
