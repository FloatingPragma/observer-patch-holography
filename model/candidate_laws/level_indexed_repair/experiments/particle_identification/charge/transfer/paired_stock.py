"""Two disjoint groups read the same redistribution on the Level 202 chart."""

from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
panel = run_path(str(HERE / "launch_panel.py"))
replay = run_path(str(HERE / "junction_read.py"))
near, q = panel["near"], panel["q"]
sites = set(panel["offsets"])
relays = sites - q.keys()
edge = {u: k for u in q for k, v in enumerate(near(u)) if replay["geom"]["drains"](202, v)}
inside = sorted(q.keys() - edge.keys())
DIGEST = "0e6d7252d9c8edea2fe436e4c0e8144c47900923b3bb848d91bb70491499fe04"


def group(books, roster, stations):
    return {u: (bytes.fromhex(books.get(str(u), "")), roster.get(str(u))) for u in stations}


def balances(reports):
    """Own deposits and counterparties' issues less receipts over observed contacts."""
    own, other = {}, Counter()
    for u, (words, ports) in reports.items():
        counts = [words.count(op) for op in range(6)]
        assert sum(counts) == len(words)
        own[u] = sum(counts[:3]) - sum(counts[3:])
        if words:
            for k, v in enumerate(ports[0]):
                other[v] -= counts[k]
            for k, v in enumerate(ports[1]):
                other[v] += counts[3 + k]
    return own, other


def relay_sign(reports, size):
    """The supplied size is modulo three for the 85 stations only."""
    assert reports.keys() == relays
    neutral, opposite = balances(reports)
    negatives = sum(opposite[u] for u in inside if q[u] == 2)
    return (size - sum(neutral.values()) - 2 * negatives) % 3


def opening(reports, issuing):
    """Stop at the first event of opposite kind. Do not retain the stopping word."""
    stop = b"\x03\x04\x05" if issuing else b"\x00\x01\x02"
    result = {}
    for u, (words, ports) in reports.items():
        i = next(k for k, symbol in enumerate(words) if symbol in stop)
        result[u] = words[:i], ports
    return result


def short_issues(first):
    return {(u, v) for u, (paid, (doors, _)) in first.items()
            for k, v in enumerate(doors) if k not in paid}


def missing_receipts(first):
    return {(u, v) for v, (paid, (_, payers)) in first.items()
            for k, u in enumerate(payers) if u in q and k + 3 not in paid}


def changes(deposits):
    return {u: deposits[u] - 3 for u in inside if deposits[u] != 3}


def archive():
    raw = lzma.decompress((HERE / "paired_stock.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    words, names, columns = data["words"], data["names"], data["columns"]
    assert names == sorted(set(names)) and words[0] == ""
    assert all(len(col) == len(names) for col in columns.values())
    return data["rosters"], {
        name: {u: words[col[i]] for u, col in columns.items() if col[i]}
        for i, name in enumerate(names)
    }


def sparse():
    region = panel["read"]("transfer/junction_region")
    for section, size in (("edges", 1), ("triples", 0)):
        for name, rows in region[section].items():
            roster = region["rosters"][int(name[0])]
            for row in rows:
                books = row["issue"]["books"]
                a = panel["local_count"](books)
                b = relay_sign(group(books, roster, relays), size)
                assert a == b == sum(q.get(u, 0) for u in row["issue"]["grants"]) % 3


def audit(full=False):
    assert len(edge) == 3 and all(q[u] == 1 for u in edge)
    assert all(set(near(u)) <= relays for u in inside)
    sparse()
    rosters, rows = archive()
    assert len(rosters) == 2 and len(rows) == 2130
    totals = Counter()
    for rev, roster in enumerate(rosters):
        replay["launch"]["check_roster"](roster, rev)
        directions = {u: (u // 8 + u) % 3 for u in sites}

        def verify(books, changes, initial):
            if full:
                grants = [u for u in sites for _ in range(3 + changes.get(u, 0))]
                last = {u: (k - 1) % 3 for u, k in initial.items()}
                replay["segment"](roster, (Counter(sites), last), dict(books=books, grants=grants))

        first = {}
        for u, v in [(None, None), *permutations(inside, 2)]:
            label = "blank" if u is None else f"{u}/{v}"
            books = rows.pop(f"{rev}/{label}")
            a, b = group(books, roster, q), group(books, roster, relays)
            x, y = opening(a, True), opening(b, False)
            gap = short_issues(x)
            assert gap == missing_receipts(y)
            assert first.setdefault(u, (x, y)) == (x, y)
            expected = {} if u is None else {u: -1, v: 1}
            expected_gap = set() if u is None else {(u, near(u)[(directions[u] + 2) % 3])}
            assert gap == expected_gap
            assert changes(balances(a)[0]) == changes(balances(b)[1]) == expected
            sign = sum(q[t] * n for t, n in expected.items()) % 3
            assert panel["local_count"](books) == relay_sign(b, 0) == sign
            if u is not None:
                totals[sign] += 1
            verify(books, expected, directions)

        seen, signs = set(), set()
        for mask in range(8):
            books = rows.pop(f"{rev}/edge/{mask}")
            seen.add(replay["outside"](books, set(edge)))
            short = {u: -1 for i, u in enumerate(sorted(edge)) if mask & (1 << i)}
            size = -len(short) % 3
            b = group(books, roster, relays)
            assert panel["local_count"](books) == relay_sign(b, size) == size
            signs.add(size)
            start = {u: (door + int(u in short)) % 3 for u, door in edge.items()}
            verify(books, short, directions | start)
        assert len(seen) == 1 and signs == {0, 1, 2}
    assert not rows and totals == {0: 1032, 1: 540, 2: 540}
    return totals


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--replay"]):
        raise SystemExit("Enable assertions. Use --replay to verify every entry independently.")
    print(audit(bool(sys.argv[1:])))
