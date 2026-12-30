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


def audit(data, case, header, word, mode, fixed=None):
    """Trace grants independently using the paid doors, including all stopping cuts."""
    ring, rim = data["ring"], data["rim"]
    roster = {int(k): row for k, row in data["roster"].items()}
    pages = {int(k): bytes.fromhex(v) for k, v in case["books"].items()}
    count, sent = Counter(), Counter()
    for i, u in enumerate(ring):
        row, _, f = roster[u]
        assert row[f:] + row[:f] == [ring[i-1], ring[(i+1) % 6], rim[i]]

    def take(u):
        count[u] += 1
        return pages[u][count[u]-1]

    def pay(u):
        row, _, f = roster[u]
        d = take(u)
        assert d == (f + sent[u]) % 3
        sent[u] += 1
        v = row[d]
        assert take(v) == 3 + roster[v][1].index(u)
        return v

    def flight(digit):
        u = ring[int(digit)]
        while u in ring:
            u = pay(u)
        return rim.index(u)

    def done():
        return all(sent[ring[i]] > 0 and sent[ring[i]] % 3 == 0 for i in (0, 1, 3))

    for t in header:
        flight(t)
    assert done()
    before = sum(sent.values())
    drive, reps = "", []
    if fixed is None:
        for c in word:
            for group in (("5", "00145") if c == "U" else ("04", "2234")):
                for n in range(1, 41):
                    for t in group:
                        flight(t)
                    if done():
                        break
                else:
                    raise AssertionError("Group never stopped")
                reps.append(n)
                drive += group*n
    else:
        drive = fixed
        for t in drive:
            flight(t)
    assert reps == case["rounds"]
    cost = sum(sent.values()) - before
    paths = {int(k): p for k, p in data["arms"].items()}
    assert all(not count[u] for p in paths.values() for u in p[1:])
    survey = mode == "survey"
    active = (0, 1, 2, 4) if survey else (1, 2, 4, 5)

    def mark():
        if survey:
            for i in active:
                p = paths[i][-1]
                assert {pay(p) for _ in range(3)} == set(roster[p][0])

    mark()
    visited = set()
    for digit in ("103245" if survey else "41" if mode == "swap" else "14"):
        i = flight(digit)
        assert i not in visited
        visited.add(i)
        if i in active:
            path = paths[i][:-2 if mode == "empty" else -1]
            assert path[0] == rim[i]
            for u, v in zip(path[:-1], path[1:], strict=True):
                assert pay(u) == v
        mark()
    assert dict(count) == {u: len(t) for u, t in pages.items()}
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
