"""Time the peer comparison with signed books and separate calibration pulses."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "payer_time.py"))
C = A["C"]
PEER = C["OLD"] / "peer_turn"
ORDER = run_path(str(PEER / "order.py"))
FLIGHT = HERE.parents[1] / "energy/rest_pair/optical_x/mobile_meter/flight_clock"
K = run_path(str(FLIGHT / "rate_context.py"))
load, add, graph, span = C["R"]["load"], A["add"], K["graph"], K["span"]
HASHES = {
    "span": "a50d711b1ff292422773c3bbeeecf9af1f45d9939b0a09f34af600ff0adbbf21",
    "unit": "dc4d32eec0065f0e99b7e74d92fd33185de74662157db74ecdf766519bf89e00",
    "change": "018a47aa793b5fa4e61bc394efbd7f210c8f9bd6bff099005ffd822d4cfd8d08",
    "extra": "905cef536e72c55ee7b9c8d2770d179676b35475ea1843da41c2c433a9746531",
    "race": "164b19acfa4808edad1af5992d459041aed56c9bfe2a5c7716ef65d454ca3735",
}
TURN = [7, 29, 33, -33, -7, -29]


def inputs():
    original = A["original_pulse"]()
    previous = load(PEER / "books.json.gz", "0dfd0842748c774e9d2140b59daa81d644f5527144f8005b20a796475c16c009")
    chart = {int(k): pair for k, pair in original["roster"].items()}
    for h, pair in previous["roster"].items():
        assert chart.setdefault(int(h), pair) == pair
    data = {s: load(f"peer_{s}.json.gz", pin) for s, pin in HASHES.items()}
    pulses = load("payer_pulses.json.gz", "86fe60855ffdbcb498d215d452834b154229216c5741fb265d5d10d22ae92ef0")
    for archive in (pulses, *data.values()):
        A["extend"](chart, archive)
    training = [original["panels"]["97"]["source"]]
    for archive, buyers in ((pulses, (46, 5)), (data["unit"], (0, 7, 16, 18, 29, 33, 52, 54)),
                            (data["extra"], (44, 67, 94, 35, 25, 42))):
        assert set(archive["records"]) == set(map(str, buyers))
        for u in buyers:
            packet = archive["records"][str(u)]
            assert packet["grant"][::2] == [u, 97]
            training.append(packet["books"])
    homes = {12, 16, 5, 0, 7, 27}
    for _ in range(2):
        homes |= {v for u in homes for v in chart[u][0]}
    assert len(homes) == 26 and 35 in homes
    return chart, homes, training, data, previous["arms"]


def bracket(books, chart):
    """16's entries strictly between the two receipts, using only signed order."""
    pages, parents, order, _, _ = ORDER["ledger"](books, chart, 6452)
    a, d = [v for v in sorted(pages) if v[0] == 12 and not pages[v].sent and pages[v].other == 27][:2]
    children = defaultdict(list)
    for vertex, before in parents.items():
        for u in before:
            children[u].append(vertex)
    inside = ORDER["reachable"](a, children, order) & ORDER["reachable"](d, parents, reversed(order))
    return [(v[1], -pages[v].other if pages[v].sent else pages[v].other)
            for v in sorted(inside) if v[0] == 16]


def check_launch(chart, row, trigger, enclosed, projection, route):
    books = row["books"]
    grants = [[12, 328, 1], [46, 179, 1]]
    assert row["grants"] == grants + [[16, 172, 3]] * (trigger != "off")
    paid = defaultdict(bytearray)
    before = {}
    for (u, index, amount), v in row["actions"]:
        assert amount == 1
        assert before.setdefault(u, index-len(paid[u])) + len(paid[u]) == index
        paid[u].append(chart[u][0].index(v))
        paid[v].append(3 + chart[v][1].index(u))
    assert {str(u): w.hex() for u, w in paid.items()} == row["paid"]
    for u, index, _ in grants:
        if u in before:
            assert before[u] + len(paid[u]) == index
    prefix = row["prefix"]
    if trigger in ("early", "late"):
        p, h = (0, 7) if trigger == "early" else (5, 12)
        receipt = 3 + chart[h][1].index(p)
        assert bytes.fromhex(prefix[str(h)]).count(receipt) == 1
        assert "16" not in prefix and all(books[u].startswith(w) for u, w in prefix.items())
    else:
        assert not prefix
    assert bracket(books, chart) == (list(enumerate(TURN, 4)) if enclosed else [])
    assert C["preserve"](C["tickets"](chart, books), route) == projection
    return books


def panel(chart, homes, books, intake, launch):
    edges = A["local_passages"](chart, books, homes, launch)
    if not intake:
        return list(edges)
    groups = K["intakes"](chart, books)
    return [(a, b, (*term, groups[b]), payers) for a, b, term, payers in edges]


def gap(adj, payer, home, n=1):
    row = span(adj, (payer, home, n), (payer, home, n+1))
    assert row
    return row


def models(chart, homes, training, intake):
    panels = [panel(chart, homes, b, intake, False) for b in training]
    cal = A["Calibration"](*panels, select=K["W"]["thin"])
    if intake:
        unit = gap(graph(panels[0]), 5, 12, 2)
        assert cal.implies(add(gap(graph(panels[3]), 7, 16, 3), unit, -1))
    else:
        unit = gap(graph(panels[1]), 27, 12, 4)
    assert sum(unit.values()) == 2

    def multiple(row, count):
        assert cal.implies(add(row.copy(), unit, -count))

    def measure(books):
        return graph(panel(chart, homes, books, intake, True))

    return measure, multiple


def first_trials(chart, homes, training, data, previous, route):
    measure, multiple = models(chart, homes, training[:11], False)
    for name, a, b in (("early/3", 3, 5), ("late/3", 3, 5), ("early/6", 2, 3)):
        adj = measure(previous[name]["books"])
        multiple(gap(adj, 7, 16), a)
        multiple(gap(adj, 33, 16), b)
    cases = data["span"]["cases"]
    assert len(cases) == 12
    for aim, n, kept, word in ((27, 4, (13, 12, 21, 21), C["EARLY"]),
                               (69, 5, (32, 11, 32, 32), C["MATCH"]),
                               (67, 6, (23, 11, 23, 23), C["LATE"])):
        for when, length in zip(("off", "opening", "early", "late"), kept, strict=True):
            enclosed = when == "early" and n >= 5
            books = check_launch(chart, cases[f"{aim}/{when}"], when, enclosed, length, route)
            if when == "opening":
                assert C["entries"](chart, books, 12)[1:7] == C["LATE"]
                continue
            assert C["entries"](chart, books, 12)[1:7] == word
            adj = measure(books)
            multiple(gap(adj, 27, 12), n)
            if when != "off":
                multiple(gap(adj, 7, 16), 3)
                multiple(gap(adj, 33, 16), 5)
    print("Both delayed triggers: 4, 5 and 6 returns at 12 and 3 and 5 at 16.")


def changes(chart, homes, training, data, route):
    area = homes | {94}
    simple, payer = models(chart, area, training[:11], False)
    richer, compare = models(chart, area, training[:11], True)
    cases = data["change"]["cases"]
    assert len(cases) == 8
    for trigger in ("early", "late"):
        base = cases[f"0/0/{trigger}"]["books"]
        before = richer(base)
        for i in (0, 1):
            for j in (0, 1):
                row = cases[f"{i}/{j}/{trigger}"]
                books = check_launch(chart, row, trigger, trigger == "early", 23+3*i, route)
                # The prefix stays the same at 12. The entire local book stays the same at 16.
                assert books["12"][:14] == base["12"][:14]
                assert books["16"] == base["16"]
                assert C["entries"](chart, books, 31)[:2] == (
                    [14, 46] if i and trigger == "early" else [46, -46])
                raw, changed = simple(books), richer(books)
                payer(gap(raw, 27, 12), 6+i)
                payer(gap(raw, 33, 16), 5+j)
                compare(gap(changed, 27, 12), 6+i)
                compare(add(gap(changed, 33, 16), gap(before, 33, 16), -1), j)
    print("Both paths add one matched return under the receiving-intake model.")


def race_word(chart, books, n):
    """Use only the issue and receipt sequence of 16 for the forecast test."""
    word = C["entries"](chart, books, 16)
    assert word[:11] == [-33, -7, -29] + TURN + [7, -33]
    expected = [33, -7, 29] if n < 7 else [29, 33, -7] if n == 7 else [29, -7, 33]
    assert word[11:14] == expected


def race(chart, homes, training, data, route):
    area = homes | {94, 79, 110, 75, 73, 102, 50}
    simple, payer = models(chart, area, training, False)
    richer, compare = models(chart, area, training, True)
    cases = data["race"]["cases"]
    assert len(cases) == 8
    for trigger in ("early", "late"):
        assert cases[f"5/{trigger}"]["books"]["16"] == cases[f"6/{trigger}"]["books"]["16"]
        start = richer(cases[f"5/{trigger}"]["books"])
        for n in range(5, 9):
            row = cases[f"{n}/{trigger}"]
            race_word(chart, {"16": row["books"]["16"]}, n)
            books = check_launch(chart, row, trigger, trigger == "early", 23, route)
            raw = simple(books)
            for p, h, count in ((27, 12, 6), (7, 16, 3), (33, 16, n), (29, 16, 7)):
                payer(gap(raw, p, h), count)
            # At seven the last intake changes on both contacts.
            adj = richer(books)
            compare(gap(adj, 27, 12), 6)
            if n != 7:
                for p, diff in ((33, n-5), (29, 0)):
                    compare(add(gap(adj, p, 16), gap(start, p, 16), -1), diff)
    print("Eight forecasts at 16: 33 first, joint intake and 29 first.")


def check():
    chart, homes, training, data, previous = inputs()
    route = json.loads((PEER.parent / "forecast.json").read_text())["source"]
    assert len(route) == 33 and route[-1] == 207
    for books in training:
        ORDER["ledger"](books, chart, 6452)
    first_trials(chart, homes, training, data, previous, route)
    changes(chart, homes, training, data, route)
    race(chart, homes, training, data, route)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
