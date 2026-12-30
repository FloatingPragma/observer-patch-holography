"""Identify the late answers from isolated books and check every paid contact."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLAN = (HERE / "RELEASE_PLAN.md").read_text(encoding="utf-8")
ROWS = [line.strip("| ").split(" | ") for line in PLAN.splitlines()
        if line.startswith("| ") and line[2].isdigit()]
OPEN, MATCH = ROWS[:8], ROWS[8:]
TOUR = [""] + PLAN.split("```text\n")[1].splitlines()[0].split()
MOVES = {c: tuple(int(row[k]) for row in OPEN) for c, k in (("U", 2), ("V", 3))}
IDENTITY = tuple(range(8))
HIT = {0: "45", 4: "12", 1: "42", 7: "15"}


def action(word):
    p = IDENTITY
    for c in word:
        p = tuple(MOVES[c][j] for j in p)
    return p


def check_group():
    # Compare with the previously fixed lift only after defining the paid answers.
    chart = (4, 5, 2, 0, 6, 1, 3, 7)
    target = run_path(str(HERE / "ticket_read.py"))["TARGET"]
    for c in MOVES:
        assert sorted(MOVES[c]) == list(IDENTITY)
        assert [chart[MOVES[c][i]] for i in IDENTITY] == [int(target[c][j]) for j in chart]
    z = action("UUU")
    assert z == action("VVV") == action("UVUV") == action("VUVU") == (4, 7, 5, 6, 0, 2, 3, 1)
    assert action("UVVU") == tuple(z[j] for j in action("VUUV"))
    active = {action(s) for s in TOUR}
    assert len(active) == 24
    assert {(action(s[:-1]), s[-1]) for s in TOUR if s} == {
        (p, c) for p in active for c in MOVES
    }
    for i, left, right, *_ in MATCH:
        assert Counter(left) == Counter(right)
        assert action(left) == tuple(z[j] for j in action(right))


def hear(data, books, panel, survey):
    """Only records delivered at the ends of the specified two arms."""
    positions, hits = [], []
    for i in panel:
        path = data["arms"][str(i)]
        u = str(path[-2])
        priority = data["roster"][u][1]
        word = bytes.fromhex(books.get(u, ""))
        arrival = 3 + priority.index(path[-3])
        if survey:
            marker = 3 + priority.index(path[-1])
            assert len(word) == 8 and word.count(marker) == 7 and word.count(arrival) == 1
            positions.append(str(word.index(arrival)))
        elif word:
            assert word == bytes([arrival])
            hits.append(str(i))
    if survey:
        a = 0 if panel == (0, 1) else 2
        lookup = [row[4][a:a+2] for row in OPEN]
        assert len(set(lookup)) == 8
        return lookup.index("".join(positions))
    assert len(hits) <= 1
    return "".join(hits)


class Ledger:
    """Trace grants independently using the paid doors, including all stopping cuts."""

    def __init__(self, data, case):
        self.roster = {int(k): row for k, row in data["roster"].items()}
        self.pages = {int(k): bytes.fromhex(v) for k, v in case["books"].items()}
        self.count, self.sent = Counter(), Counter()
        self.stops = []

    def take(self, u):
        self.count[u] += 1
        return self.pages[u][self.count[u]-1]

    def pay(self, u):
        row, _, f = self.roster[u]
        d = self.take(u)
        assert d == (f + self.sent[u]) % 3
        self.sent[u] += 1
        v = row[d]
        assert self.take(v) == 3 + self.roster[v][1].index(u)
        return v

    def mark(self, pilots):
        for p in pilots:
            assert {self.pay(p) for _ in range(3)} == set(self.roster[p][0])

    def finish(self, stops):
        assert self.stops == stops
        assert dict(self.count) == {u: len(t) for u, t in self.pages.items()}


class Ring:
    def __init__(self, ledger, ring, rim):
        self.book, self.ring, self.rim = ledger, ring, rim
        for i, u in enumerate(ring):
            row, _, f = ledger.roster[u]
            assert row[f:] + row[:f] == [ring[i-1], ring[(i+1) % 6], rim[i]]

    def flight(self, digit):
        u = self.ring[int(digit)]
        while u in self.ring:
            u = self.book.pay(u)
        return self.rim.index(u)

    def done(self):
        issues = self.book.sent
        return all(issues[self.ring[i]] > 0 and issues[self.ring[i]] % 3 == 0 for i in (0, 1, 3))

    def stop(self, group):
        for n in range(1, 41):
            for t in group:
                self.flight(t)
            if self.done():
                self.book.stops.append(n)
                return group*n
        raise AssertionError("Group never stopped")

    def blocks(self, c):
        groups = ("5", "00145") if c == "U" else ("04", "2234")
        return "".join(self.stop(group) for group in groups)


def audit(data, case, header, word, mode, fixed=None):
    book = Ledger(data, case)
    ring = Ring(book, data["ring"], data["rim"])
    for t in header:
        ring.flight(t)
    assert ring.done()
    before = sum(book.sent.values())
    if fixed is None:
        drive = "".join(ring.blocks(c) for c in word)
    else:
        drive = fixed
        for t in drive:
            ring.flight(t)
    cost = sum(book.sent.values()) - before
    paths = {int(k): p for k, p in data["arms"].items()}
    assert all(not book.count[u] for p in paths.values() for u in p[1:])
    survey = mode == "survey"
    active = (0, 1, 2, 4) if survey else (1, 2, 4, 5)

    def mark():
        if survey:
            book.mark(paths[i][-1] for i in active)

    mark()
    visited = set()
    for digit in ("103245" if survey else "41" if mode == "swap" else "14"):
        i = ring.flight(digit)
        assert i not in visited
        visited.add(i)
        if i in active:
            path = paths[i][:-2 if mode == "empty" else -1]
            assert path[0] == ring.rim[i]
            for u, v in zip(path[:-1], path[1:], strict=True):
                assert book.pay(u) == v
        mark()
    book.finish(case["rounds"])
    return drive, cost


def verify(data, depth):
    cases = data["cases"]
    for k, path in data["arms"].items():
        assert path[0] == data["rim"][int(k)] and len(path) == depth+2
    survey = TOUR if depth == 3 else ()
    modes = ("bare", "swap", "empty", "reverse") if depth == 3 else ("bare", "swap")
    needed = set()
    for j in range(8):
        header = OPEN[j][1]
        for word in survey:
            key = f"{j}/{word}/survey"
            needed.add(key)
            case = cases[key]
            for pair in ((0, 1), (2, 4)):
                assert hear(data, case["books"], pair, True) == action(word)[j]
            audit(data, case, header, word, "survey")
        _, first, second, grants, cost, end = MATCH[j]
        assert [action(w)[j] for w in (first, second)] == list(map(int, end.split(",")))
        x, y = (HIT[action(w)[j]] for w in (first, second))
        assert x[0] != y[0] and x[1] != y[1]
        amounts = []
        for word in (first, second):
            drive = None
            for mode in modes:
                key = f"{j}/{word}/{mode}"
                needed.add(key)
                case = cases[key]
                reading = [hear(data, case["books"], p, False) for p in ((1, 4), (2, 5))]
                assert reading == (["", ""] if mode == "empty" else list(HIT[action(word)[j]]))
                fixed = drive[::-1] if mode == "reverse" else None
                donors, price = audit(data, case, header, word, mode, fixed)
                if drive is None:
                    drive = donors
                assert donors == (fixed if fixed else drive)
                assert (len(donors), price) == (int(grants), int(cost))
            amounts.append(Counter(drive))
        assert amounts[0] != amounts[1]
    assert set(cases) == needed
    return len(cases)


def main():
    check_group()
    data = json.loads(gzip.decompress((HERE / "release.json.gz").read_bytes()))
    assert set(data) == {f"{w}/{d}" for w in (0, 4, 5) for d in (1, 3)}
    count = sum(verify(v, int(k[-1])) for k, v in data.items())
    assert count == 1464
    print(count, "complete trials. 24 actions. Both bare panels predict all eight comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
