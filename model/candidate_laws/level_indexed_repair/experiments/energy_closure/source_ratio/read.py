"""Reprice the upstream source, missing work and six-catcher basket from bilateral books."""

from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
import gzip, json

HERE = Path(__file__).resolve().parent
PARENT = (
    HERE.parents[2]
    / "experiments/particle_identification/photon/static_response/target_work/paired_releases"
)
DRIVE = 0
ARMS = (1, 4)
CASH = (6, 11)
BUYERS = tuple(range(6, 12))


def load(p):
    with gzip.open(p) as f:
        return json.load(f)


class Books:
    def __init__(self, chart, hands):
        self.chart = chart
        self.hand = list(hands)
        self.value = [int(u < 6) for u in range(len(chart))]
        self.dates = Counter()

    def read(self, row):
        words = defaultdict(bytearray)
        issues = []
        for op, u, date, *args in row["ops"]:
            assert date == self.dates[u]
            if op == "grant":
                (n,) = args
                assert n > 0
                self.value[u] += n
                continue
            assert not args
            if op == "refused":
                assert self.value[u] < 2
                continue
            assert op == "paid" and self.value[u] >= 2
            d = self.hand[u]
            v = self.chart[u][0][d]
            assert v is not None
            r = self.chart[v][1].index(u)
            self.value[u] -= 1
            self.value[v] += 1
            self.dates.update([u, v])
            self.hand[u] = (d + 1) % 3
            words[u].append(d)
            words[v].append(3 + r)
            issues.append((u, v))
        assert {str(u): w.hex() for u, w in words.items()} == row["words"]
        return issues

    def quote(self, row, orders):
        b = deepcopy(self)
        successes = b.read(row)
        assert [u for u, v in successes] == [u for u, n in orders for _ in range(n)]
        prices = Counter()
        previous = None
        for op, u, _, *args in row["ops"]:
            if op == "grant":
                assert args == [1] and previous == ("refused", u)
                prices[u] += 1
            if previous and previous[0] == "refused":
                assert op == "grant" and u == previous[1]
            previous = (op, u)
        assert all(prices[u] == max(0, 1 + n - self.value[u]) for u, n in orders)
        return tuple(prices[u] for u, n in orders)


def replay_trial(b, rows, mode):
    out = []
    for row in rows:
        b.read(row["admission"])
        assert all(a[:2] == ["grant", 0] for a in row["admission"]["ops"])
        (source_price,) = b.quote(row["bought"], [(0, 6)])
        missing = 0
        for phase in row["stages"]:
            checks = [(op, u) for op, u, *_ in phase["ops"]]
            assert checks[:6] == [
                ("grant", 5),
                ("paid", 5),
                ("paid", 5),
                ("refused", 5),
                ("paid", 0),
                ("paid", 0),
            ]
            assert len(checks) == 8 and checks[6][1] == 0 and checks[7][1] == 5
            assert phase["ops"][0][-1] == 2 and checks[6][0] == checks[7][0]
            full = checks[6][0] == "paid"
            prev = b.read(phase)
            assert prev == [(5, 0), (5, 11), (0, 1), (0, 6)] + (
                [(0, 5), (5, 4)] if full else []
            )
            missing += int(not full)
        assert missing == int(mode in ("missing", "repaired"))
        if row["gap"] is not None:
            assert mode == "repaired"
            assert b.quote(row["gap"]["arms"], [(u, 3) for u in ARMS]) == (1, 2)
            assert b.quote(row["gap"]["side"], [(u, 1) for u in CASH]) == (0, 0)
            assert row["gap"]["resolution"]["ops"][0][0:2] == ["grant", 0]
            assert row["gap"]["resolution"]["ops"][0][-1] == 1
            assert b.read(row["gap"]["resolution"]) == [(0, 5), (5, 4)]
        arms = b.quote(row["arms"], [(u, 3) for u in ARMS])
        side = b.quote(row["side"], [(u, 1) for u in CASH])
        before = b.quote(row["before"], [(u, 6) for u in BUYERS])
        assert all(op[0] in ("refused", "paid") for op in row["flight"]["ops"])
        flights = b.read(row["flight"])
        assert all(u < 6 for u, v in flights)
        assert [a[:2] for a in row["flight"]["ops"][-6:]] == [
            ["refused", i] for i in range(6)
        ]
        after = b.quote(row["after"], [(u, 6) for u in BUYERS])
        assert all(b.value[u] == 1 for u in range(6))
        arrived = 6 - sum(arms)
        assert (
            sum(before) - sum(after)
            == arrived
            == 6 - source_price + int(mode == "repaired")
        )
        assert all(
            x - y == flights.count((u - 6, u))
            for u, x, y in zip(BUYERS, before, after, strict=True)
        )
        out.append((source_price, arms, side, sum(before), sum(after)))
    return out


def audit():
    d = load(HERE / "books.json.gz")
    original = load(PARENT / "books.json.gz")
    assert original["sites"] == d["sites"]
    chart = {int(u): row for u, row in d["chart"].items()}
    s = d["sites"]
    for i, u in enumerate(s):
        assert chart[i] == [
            [s.index(v) if v in s else None for v in r]
            for r in original["chart"][str(u)]
        ]
    assert set(chart[1][0]).isdisjoint([4]) and all(
        set(chart[u][0]).isdisjoint(BUYERS) for u in BUYERS
    )
    assert list(ARMS) == [1, 4] and min((4 - 1) % 6, (1 - 4) % 6) == 3
    idx = list(combinations_with_replacement(range(6), 2)).index(ARMS)
    panels = {}
    for setting, opening in d["layouts"].items():
        hands = (
            list(opening)
            + [chart[c][0].index(12 + 2 * (c - 6)) for c in BUYERS]
            + [0] * 12
        )
        n = list(product(range(3), repeat=6)).index(tuple(opening))
        store = {}
        for mode in ("blank", "low", "high", "missing", "repaired", "two_lows"):
            b = Books(chart, hands)
            rows = d["arms"][f"{setting}/{mode}"]
            prices = replay_trial(b, rows, mode)
            store[mode] = (prices, rows, b)
        panels[setting] = dict((mode, x[0]) for mode, x in store.items())
        expected = {
            "blank": [(6, (3, 3), (2, 2), 42, 42)],
            "low": [(4, (2, 2), (1, 1), 40, 38)],
            "high": [(2, (1, 1), (0, 0), 38, 34)],
            "missing": [(3, (1, 2), (0, 0), 38, 35)],
            "repaired": [(3, (1, 1), (0, 0), 38, 34)],
            "two_lows": [(4, (2, 2), (1, 1), 40, 38), (4, (2, 2), (0, 0), 36, 34)],
        }
        assert panels[setting] == expected

        def science(mode):
            words = defaultdict(str)
            for row in store[mode][1]:
                for u, w in row["flight"]["words"].items():
                    words[u] += w
            return words

        assert science("low") == original["pairs"][n][idx]
        assert science("high") == science("repaired") == science("two_lows")
        for mode in ("repaired", "two_lows"):
            assert store[mode][2].hand == store["high"][2].hand
            assert store[mode][2].value == store["high"][2].value
    audit_replay(panels)
    return panels


def audit_replay(panels):
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "priced-antipodal-source" and deck["rows"] == ["OW-11"]
    cells = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    p = panels["straight"]

    def show(values):
        return " / ".join(str(v) for v in values)

    def output(row):
        return row[3] - row[4]

    assert cells[0] == [
        show(p[a][0][0] for a in ("blank", "low", "high")),
        show(p["low"][0][1]),
        show(p["high"][0][1]),
    ]
    assert cells[1] == [
        show(p["missing"][0][1]),
        show(p["repaired"][0][1]),
        show(output(p[a][0]) for a in ("high", "missing")),
    ]
    assert cells[2] == [
        show(output(row) for row in p["two_lows"]),
        str(output(p["high"][0])),
        str(len(panels)),
    ]


def invariant_thresholds():
    # The original scan supplies these sensitivities; the native work books supply no yields.
    working = tuple(map(F, ("0.902", "1.886", "2.640")))
    check = tuple(map(F, ("0.995", "1.994", "2.984")))
    err = F(1, 100)
    levels = (1, 2, 3)
    assert all(w - err > j - 1 for w, j in zip(working, levels, strict=True))
    biggest = max((y + err) / (j + 1) for y, j in zip(check, levels, strict=True))
    assert biggest == F(1497, 2000)

    def c_squared(r):
        return (1 + 1 / (2 * r * r)) ** 2 * (1 - 1 / (r * r))

    assert c_squared(F(2)) == F(243, 256)
    assert c_squared(F(5, 4)) == F(99, 125) ** 2 > biggest**2
    assert c_squared(F(1203, 1000)) < biggest**2 < c_squared(F(1204, 1000))
    assert 4 * (1 - F(39, 64)) == F(5, 4) ** 2
    assert 4 * (1 - F(3, 4)) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    invariant_thresholds()
    for name, result in audit().items():
        print(name, result)
