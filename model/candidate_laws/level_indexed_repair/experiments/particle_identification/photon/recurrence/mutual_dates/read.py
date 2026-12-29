"""Predict the isolated returns from paid jobs and test both clocks on each shot."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
A, B, G, P = 1357, 1358, 1765, 1674
PAIRS = ((1712, 1719), (1358, 1353))


def verify_sale(ticket, ports):
    cost, u, v, out, inc, debit, credit = ticket
    assert cost >= 0 and 0 <= out < 3 and debit >= 1 and ports[u][0][out] == v
    if v is None:
        assert inc is None and credit is None
    else:
        assert 3 <= inc < 6 and ports[v][1][inc - 3] == u and credit >= 1


def prices(raw, ports):
    doors, stocks = {}, {}
    for uid, menu in raw.items():
        u = int(uid)
        for ordinal, ticket in enumerate(menu, 1):
            verify_sale(ticket, ports)
            assert ticket[1] == u and ticket[5] == ordinal
        assert [t[6] for t in menu if t[2] is not None] == [1] * sum(
            t[2] is not None for t in menu
        )
        costs = [t[0] for t in menu]
        assert costs in ([1, 2, 3], [2, 3, 4])
        assert len(set(t[3] for t in menu)) == 3
        doors[u], stocks[u] = [t[2] for t in menu], 2 - costs[0]
    return doors, stocks


def forecast(opening, sources):
    """Route admitted units successively through measured, continuing work menus."""
    doors, stocks = opening
    stocks = stocks.copy()
    used, paid, flights = Counter(), Counter(), []
    for source in sources:
        u, path = source, [source]
        stocks[u] += 1
        while stocks[u] > 1:
            v = doors[u][used[u] % 3]
            assert v in stocks and len(path) < 1000
            paid[u, v] += 1
            used[u] += 1
            stocks[u] -= 1
            stocks[v] += 1
            u = v
            path.append(v)
        flights.append(path)
    return flights, paid, stocks


def tickets(books, ports):
    paid, heard, words = Counter(), Counter(), {}
    for uid, block in books.items():
        u = int(uid)
        notes = []
        for w in bytes.fromhex(block):
            assert w < 6
            if w < 3:
                v = ports[u][0][w]
                paid[u, v] += 1
                notes.append(("debit", v))
            else:
                v = ports[u][1][w - 3]
                heard[v, u] += 1
                notes.append(("credit", v))
        words[u] = notes
    assert paid == heard
    return words, paid


def solo_books(path):
    notes = {}
    for u, v in zip(path, path[1:]):
        notes.setdefault(u, []).append(("debit", v))
        notes.setdefault(v, []).append(("credit", u))
    return notes


def reporting(shot, words):
    marks = {}
    for pair in PAIRS:
        for u, book in zip(pair, shot["clocks"][str(pair[0])], strict=True):
            assert book[0]["owner"] == [str(u // 2), u % 2]
            decoded = []
            credit = 0
            dates = []
            for i, entry in enumerate(book[1:], 1):
                half, lane = entry["peer"]
                decoded.append((entry["kind"], 2 * int(half) + lane))
                if entry["kind"] == "credit":
                    credit += 1
                    dates.append(entry["latestForeignCredit"])
                assert entry["clock"]["credit"] == credit and entry["version"] == i
            assert decoded == words.get(u, [])
            marks[u] = dates
    return marks


def predicted_dates(path):
    dates = {}
    for a, b in PAIRS:
        n = Counter()
        for u in (a, b):
            dates[u] = []
        for u in path[1:]:
            if u in (a, b):
                n[u] += 1
                dates[u].append(n[b if u == a else a])
    return dates


def check():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    ports = {int(u): chart for u, chart in raw["ports"].items()}
    stock0 = None
    surveys, results = {}, {}
    for door in (0, 1):
        surveys[door] = prices(raw["menus"][str(door)], ports)
        turns, stocks = surveys[door]
        assert len(turns) == 123 and {u for u, s in stocks.items() if s == 0} == {G, P}
        assert stock0 in (None, stocks)
        stock0 = stocks
    assert [u for u in surveys[0][0] if surveys[0][0][u] != surveys[1][0][u]] == [A]
    assert [
        raw["menus"][str(d)][str(A)][surveys[d][0][A].index(1714)][0] for d in (0, 1)
    ] == [1, 3]
    sources = {"blank": (), "A": (A,), "B": (B,), "AB": (A, B)}
    for key, shot in raw["shots"].items():
        door, arm = key.split("/")
        initial = surveys[int(door)]
        flights, want, final = forecast(initial, sources[arm])
        words, got = tickets(shot["books"], ports)
        assert got == want
        for u in (G, P):
            sale = shot["bids"][str(u)]
            verify_sale(sale, ports)
            assert sale[0] == 2 - final[u]
            assert (
                sale[2]
                == initial[0][u][
                    sum(n for (payer, _), n in got.items() if payer == u) % 3
                ]
            )
        marks = reporting(shot, words)
        if len(flights) == 1:
            assert solo_books(flights[0]) == words
            assert predicted_dates(flights[0]) == marks
        if arm == "AB":
            _, reverse, stocks = forecast(initial, (B, A))
            assert reverse == want and stocks == final
        results[key] = marks
    assert set(results) == {"0/blank", "0/A", "1/blank", "1/A", "1/B", "1/AB"}
    for door, (a, b) in enumerate(((1712, 1719), (1353, 1358))):
        marks = results[f"{door}/A"]
        assert marks[a] == [1, 1, 1, 4] and marks[b] == [0, 3, 3, 3]
        # Positive received dates alone certify b1 < a1 < a3 < b2 < b4 < a4.
        # Each enclosing interval therefore exceeds two individually positive intervals.
    # For the two witness clocks, rational strictly ordered dates approach stretch two.
    for e in (Fraction(1, 10), Fraction(1, 10000)):
        a = [e, 1 + e, 2 + e, 4 + 3 * e]
        b = [0, 2 + 2 * e, 3 + 2 * e, 4 + 2 * e]
        t = [b[0], *a[:3], *b[1:], a[3]]
        assert all(x < y for x, y in zip(t, t[1:]))
        for clock in (a, b):
            gaps = [y - x for x, y in zip(clock, clock[1:])]
            assert max(gaps) / min(gaps) == 2 + 2 * e
    shots = raw["shots"]
    assert shots["1/A"]["clocks"]["1712"] == shots["1/AB"]["clocks"]["1712"]
    assert shots["1/B"]["clocks"]["1712"] != shots["1/A"]["clocks"]["1712"]
    # 1358 also knows its own funding. 1353's incoming reports distinguish the pair.
    assert results["1/A"][1353] == [1, 1, 1, 4] and results["1/AB"][1353] == [
        0,
        0,
        0,
        4,
    ]
    tasks = [shots[f"1/{arm}"]["bids"][str(P)] for arm in ("blank", "A", "B", "AB")]
    assert [row[0] for row in tasks] == [2, 2, 2, 1] and all(
        row[1:] == tasks[0][1:] for row in tasks
    )
    assert tasks[0][1:3] == [1674, 1679]
    return {
        "sellers": len(stock0),
        "prices": [row[0] for row in tasks],
        "arms": results,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = check()
    print(
        f"{data['sellers']} sellers forecast both crossed clocks. At least one varies by a factor above two."
    )
    print(
        f"1674 prices the same payment four ways: {data['prices']}. Both 1712/1719 journals match on A and AB."
    )
