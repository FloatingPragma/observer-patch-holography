"""Decode the two-catcher bills, including the uncredited collector outlet."""

from collections import Counter, defaultdict, deque
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
U, V, A = 416, 387, 389
BIDS = (2, 3, 4)


def dist(chart, u, v):
    q = deque([(u, 0)])
    seen = {u}
    while q:
        s, n = q.popleft()
        if s == v:
            return n
        for z in chart[s][0]:
            if z in chart and z not in seen:
                seen.add(z)
                q.append((z, n + 1))
    raise ValueError("Unconnected catchers")


def phase(book, chart, sink):
    paid = []
    heard = []
    for name, raw in book.items():
        u = int(name)
        for word in bytes.fromhex(raw):
            assert 0 <= word < 6
            if word < 3:
                paid.append((u, chart[u][0][word], word))
            else:
                donor = chart[u][1][word - 3]
                assert donor in chart
                heard.append((donor, u))
    assert paid and len({u % 2 for u, _, _ in paid}) == 1
    assert Counter((u, v) for u, v, _ in paid if v != sink) == Counter(heard)
    return paid


def decode(source, cut, science, c, chart, sink, start_hands):
    stock = Counter({A: -1, c: -1})  # deviations from one resident per working site
    stock.update(source if cut is None else source[:1])
    count = Counter()
    hands = {}
    notes = defaultdict(str)
    for j in range(len(science) + 1):
        if j == cut:
            stock.update(source[1:])
        if j == len(science):
            break
        b = science[j]
        paid = phase(b, chart, sink)
        for u, v, h in paid:
            init = start_hands.setdefault(u, h) if u not in hands else hands[u]
            assert h == init and stock[u] >= 1
            hands[u] = (h + 1) % 3
            stock[u] -= 1
        for u, v, h in paid:
            stock[v] += 1
            count[u, v, h] += 1
        for name, s in b.items():
            notes[int(name)] += s
    assert all(n == 0 for k, n in stock.items() if k not in (A, c, sink))
    assert stock[A] in (-1, 0) and stock[c] in (-1, 0)
    holdings = (1 + stock[A], 1 + stock[c])
    assert sum(holdings) + stock[sink] == len(source)
    return holdings, stock[sink], count, dict(notes)


def bill(w, chart, sink, c, bid, occupied, known, counts):
    paid = phase(w, chart, sink)
    assert all(u in (A, c) and v != sink for u, v, h in paid)
    for station in (A, c):
        slots = [h for u, _, h in paid if u == station]
        phase_shift = sum(n for (u, _, _), n in counts.items() if u == station)
        first_door = known.setdefault(station, (slots[0] - phase_shift) % 3)
        assert slots == [(first_door + phase_shift + j) % 3 for j in range(len(slots))]
    issued = Counter(u for u, _, _ in paid)
    assert list(issued[u] for u in (A, c)) == [
        min(3, n + m - 1) for n, m in zip(bid, occupied)
    ]
    independent = Counter((u, v) for u, v, h in paid)
    six = Counter((u, v) for u in (A, c) for v in chart[u][0])
    assert len(six) == 6 and len({v for _, v in six}) == 6
    return independent == six


def test(raw):
    chart = {int(u): v for u, v in raw["chart"].items()}
    sink = raw["sink"]
    summary = {}
    total_trials, total_bids = 0, 0
    for seed in range(1477, 1485):
        known = {}
        for c, separation in ((83, 4), (417, 6)):
            assert dist(chart, A, c) == separation and (A % 2) == (c % 2)
            rows = raw["rows"][f"{seed}/{c}"]
            arms = {}
            for name, donors in (
                ("blank", []),
                ("u", [U]),
                ("v", [V]),
                ("joint", [U, V]),
            ):
                row = rows[name]
                occ, loss, counts, notes = decode(
                    donors, None, row["science"], c, chart, sink, known
                )
                wins = []
                for i, j in product(BIDS, repeat=2):
                    if bill(
                        row["bids"][f"{i}/{j}"],
                        chart,
                        sink,
                        c,
                        (i, j),
                        occ,
                        known,
                        counts,
                    ):
                        wins.append((i + j, i, j))
                price, ai, ci = min(wins)
                assert (ai, ci) == (4 - occ[0], 4 - occ[1])
                arms[name] = dict(
                    occupied=occ, loss=loss, price=price, counts=counts, notes=notes
                )
                total_bids += 9
            check_orders = 0
            distinct_notes = set()
            for first, a, b in (("u", U, V), ("v", V, U)):
                n = len(rows[first]["science"])
                cuts = range(n + 1) if seed == 1477 else sorted({0, n // 2, n})
                for cut in cuts:
                    row = rows[f"{first}/{cut}"]
                    assert row["science"][:cut] == rows[first]["science"][:cut]
                    occ, loss, counts, notes = decode(
                        [a, b], cut, row["science"], c, chart, sink, known
                    )
                    assert (occ, loss, counts) == (
                        arms["joint"]["occupied"],
                        arms["joint"]["loss"],
                        arms["joint"]["counts"],
                    )
                    assert row["winning_bid"] == [4 - occ[0], 4 - occ[1]]
                    assert bill(
                        row["work"],
                        chart,
                        sink,
                        c,
                        row["winning_bid"],
                        occ,
                        known,
                        counts,
                    )
                    if cut == n:
                        distinct_notes.update(
                            u
                            for u, words in notes.items()
                            if words != arms["joint"]["notes"][u]
                        )
                    total_bids += 1
                    check_orders += 1
            assert check_orders + 4 == len(rows)
            blank, u, v, pair = [arms[k] for k in ("blank", "u", "v", "joint")]
            connected = u["price"] + v["price"] - pair["price"] - blank["price"]
            assert connected == u["loss"] + v["loss"] - pair["loss"] - blank["loss"]
            total_trials += len(rows)
            if seed == 1477:
                assert dist(chart, U, V) == 3
                assert [dist(chart, s, c) for s in (U, V)] == [5, 6]
                assert all(
                    u == 273
                    for arm in arms.values()
                    for u, v, h in arm["counts"]
                    if v == sink
                )
                assert 385 in distinct_notes
                assert u["notes"][385].startswith("05") and v["notes"][385].startswith(
                    "04"
                )
                assert chart[385][1][2] == U and chart[385][1][1] == 390
                for arm in arms.values():
                    assert arm["notes"].get(273, "") == ("0401" if arm["loss"] else "")
                assert chart[273][1][1] == U and chart[273][0][1] == sink
                assert [blank["price"], u["price"], v["price"], pair["price"]] == (
                    [8, 7, 7, 7] if c == 83 else [8, 8, 8, 7]
                )
                assert pair["occupied"] == ((0, 1) if c == 83 else (1, 0))
                print(
                    "seed",
                    seed,
                    "second catcher",
                    c,
                    "schedule controls",
                    check_orders,
                    "changed pages",
                    sorted(distinct_notes)[:10],
                )
            summary[seed, c] = connected
    print(
        "Recovery contrasts, second catcher 83 / 417:",
        [(summary[s, 83], summary[s, 417]) for s in range(1477, 1485)],
    )
    print(total_trials, "science schedules and", total_bids, "paid two-catcher assays.")
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
