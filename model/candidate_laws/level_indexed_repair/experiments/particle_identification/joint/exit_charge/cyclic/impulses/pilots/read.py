"""Cross-check the two arrival readings against paid clock and guide records."""

from collections import Counter
from itertools import permutations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parents[2] / "return_clock/read.py"))
load = OLD["load"]


def decode(frame, doors, drains):
    """The compact file uses physical door numbers for both issues and receipts."""
    issued, received, books = Counter(), Counter(), {}
    for key, raw in frame.items():
        u = int(key)
        books[u] = []
        last = None
        for b in bytes.fromhex(raw):
            assert b < 6
            v = doors[key][b % 3]
            books[u].append((b < 3, v))
            if b >= 3:
                received[v, u] += 1
            else:
                assert last is None or b == (last + 1) % 3
                last = b
                if v not in drains:
                    issued[u, v] += 1
    assert issued == received
    return books


def check_opening(books, stock, first):
    """Audit the apparatus separately from the decision using both books."""
    for u in books.keys() | stock.keys():
        word = books.get(u, [])
        n = stock.get(u, 0)
        if not word:
            assert n <= 1
            continue
        lead = first.get(u)
        for issue, v in word:
            if issue:
                assert n >= 2
                if lead is not None:
                    assert v == lead
                    lead = None
                n -= 1
            else:
                n += 1
        # A touched station keeps its last unit. Settlement leaves no surplus.
        assert n == 1


def gate(word, middle):
    """The catcher alone. Require a positive closing contact to report dark."""
    spent = False
    for issue, v in word:
        if v == middle:
            if issue:
                return "dark"
            return "return" if spent else "direct"
        spent |= issue
    return "silent"


def reading(word, middle, clock, order):
    """Retrospective raw pilot date even if the gate would veto the event."""
    k = word.index((False, middle))
    return word[:k].count((False, clock)) - int(order.index(clock) < order.index(middle))


def certify_drives(books, doors, p, s, catcher):
    direct = [v for issue, v in books[p] if issue]
    assert all(set(direct[k:k+3]) == set(doors[str(p)]) for k in (0, 3, 6))
    drivers = set(doors[str(s)]) - {catcher}
    assert len(drivers) == 2
    for u in drivers:
        powered = [v for issue, v in books[u] if issue]
        assert all(set(powered[k:k+3]) == set(doors[str(u)]) for k in (0, 3))
    stamps, outgoing, receipts = [], [], Counter()
    for issue, v in books[s]:
        if not issue:
            receipts[v] += 1
        else:
            outgoing.append(v)
            if v == catcher:
                stamps.append((len(outgoing), receipts.copy()))
                if len(stamps) == 2:
                    break
    assert [i for i, _ in stamps] == [1, 4]
    for n, (_, measured) in enumerate(stamps, 1):
        assert all(measured[v] == n for v in drivers)
    assert stamps[0][1][catcher] == 0
    return stamps[1][1][catcher]


def check(data):
    ring, rim, doors = data["ring"], data["rim"], data["doors"]
    cases = [decode(frame, doors, data["drains"]) for frame in data["frames"]]
    totals, seen = Counter(), set()
    for i, p, s, order, arm, device, index in data["rows"]:
        key = (i, p, s, tuple(order), arm, device)
        assert key not in seen
        seen.add(key)
        a, m, tip = ring[i:i+3]
        c = rim[i+1]
        assert set(order) == {m, p, s} == set(doors[str(c)])
        books = cases[index]
        word = books.get(c, [])
        decision = gate(word, m)
        stock = dict.fromkeys(ring, 1)
        stock[a] += int(arm != "dark")
        if device not in ("bare", "S"):
            stock[p] = 10
        if device not in ("bare", "P"):
            stock[s] = 1
            stock.update(dict.fromkeys(set(doors[str(s)]) - {c}, 7))
        cd, sd = doors[str(c)], doors.get(str(s))
        first = {a: m, m: c if arm == "direct" else tip, tip: m,
                 c: cd[(cd.index(m) + (device != "early")) % 3]}
        if s in stock:
            first[s] = sd[(sd.index(c) + (device == "skip")) % 3]
        check_opening(books, stock, first)
        totals[device, arm, decision] += 1
        if arm == "dark":
            if device == "both":
                assert decision == "dark"
            if device == "S" and decision == "return":
                # With P off the S drive can fund A through a side path.
                pump, link = {(0, 19): (22, 17), (13, 50): (55, 48)}[a, s]
                assert [v for issue, v in books[pump] if issue][:6].count(link) == 2
                assert books[link][:3] == [(False, pump), (False, pump), (True, a)]
                assert books[a][:2] == [(False, link), (True, m)]
                assert books[m][:4] == [(False, a), (True, tip), (False, tip), (True, c)]
            continue

        late = int(arm == "return")
        assert books[a][0] == (True, m)
        usual = [(False, a)]
        if late:
            usual += [(True, tip), (False, tip)]
            assert books[tip][:2] == [(False, m), (True, m)]
        usual.append((True, c))
        through_issue = books[m][:books[m].index((True, c)) + 1]
        if device == "early" and late:
            assert decision == "dark"
            assert through_issue.count((False, c)) == 1
            assert [e for e in through_issue if e != (False, c)] == usual
        else:
            assert through_issue == usual
        if device in ("P", "both", "early", "skip"):
            assert reading(word, m, p, order) - a % 2 == late
        if device in ("S", "both", "early"):
            assert reading(word, m, s, order) == late
        if device == "skip" and late:
            assert reading(word, m, s, order) == 0
        if device == "both":
            assert decision == arm
            if late:
                extra = certify_drives(books, doors, p, s, c)
                assert extra in (0, 1)
                totals["extra", extra] += 1

    arms = ("direct", "return", "dark")
    devices = ("bare", "P", "S", "both", "early", "skip")
    expected = set()
    for i in (0, 3):
        m, c = ring[i+1], rim[i+1]
        for p, s in permutations(set(doors[str(c)]) - {m}):
            if any(row[:3] == [i, p, s] for row in data["blocked"]):
                continue
            for order, arm, device in product(permutations((m, p, s)), arms, devices):
                expected.add((i, p, s, order, arm, device))
    assert seen == expected
    return totals


def verify():
    data = load(HERE / "books.json.gz")
    big = data["202"]
    assert big["blocked"] == [[0, 33358338, 33358340, [32670723, 33358365]]]
    assert big["drains"] == [33358365] and not data["1"]["blocked"]
    # Audit the communication path of the original priced experiment separately.
    original = load(OLD["HERE"] / "books.json.gz")
    assert original["ring"] == big["ring"] and original["rim"] == big["rim"]
    for i in (0, 3):
        a, m, t = big["ring"][i:i+3]
        c = big["rim"][i+1]
        cuts = original["cases"][f"return/{i}"]["cuts"]
        for cut, (u, v) in zip(cuts, [(a, m), (m, t), (t, m), (m, c)], strict=True):
            words = cut["entries"]
            assert set(words) == {str(u), str(v)}
            issue, receipt = int(words[str(u)], 16), int(words[str(v)], 16)
            assert issue < 3 <= receipt < 6
            assert original["roster"][str(u)][0][issue] == v
            assert original["roster"][str(v)][1][receipt-3] == u
    totals = check(big) + check(data["1"])
    assert [totals["both", r, r] for r in ("direct", "return", "dark")] == [42] * 3
    assert totals["S", "dark", "return"] == 12
    assert totals["P", "return", "direct"] == 24
    assert totals["early", "return", "dark"] == 42
    assert totals["skip", "return", "direct"] == 24
    assert sum(count for key, count in totals.items() if len(key) == 3) == 756
    assert (totals["extra", 0], totals["extra", 1]) == (12, 30)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
