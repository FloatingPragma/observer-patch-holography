"""Identify both panel actions, test their closure and account for every purchase."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
POSITIONS = run_path(str(HERE.parent / "turns/read.py"))["positions"]
PLAN = (HERE / "CHAMBER_PLAN.md").read_text(encoding="utf-8")
ROWS = [s.strip("| ").split(" | ") for s in PLAN.splitlines()
        if s.startswith("| ") and s[2].isdigit()]
WORDS = ("", "X", "Y", "XY"*57, "YX"*57, "XY"*114)


def panel(block, books, parity):
    readings = []
    for i in range(parity, 6, 2):
        u = str(block["rim"][i])
        priority = block["roster"][u][1]
        payer = priority.index(block["ring"][i]) + 3
        mark = priority.index(block["pilots"][i]) + 3
        w = bytes.fromhex(books[u])
        readings.append(POSITIONS(w[w.index(mark):], payer, mark))
    return "".join(str(v) for row in zip(*readings, strict=True) for v in row)


def audit(block, books, initial, drive):
    ring, rim, pilots = (block[k] for k in ("ring", "rim", "pilots"))
    roster = {int(k): row for k, row in block["roster"].items()}
    tickets = {int(k): bytes.fromhex(w) for k, w in books.items()}
    assert tickets.keys() == roster.keys()
    used, issued = Counter(), Counter()
    for i, u in enumerate(ring):
        row, _, first = roster[u]
        assert row[first:] + row[:first] == [ring[i-1], ring[(i+1) % 6], rim[i]]

    def take(u):
        used[u] += 1
        return tickets[u][used[u]-1]

    def pay(u):
        row, _, first = roster[u]
        slot = (first+issued[u]) % 3
        assert take(u) == slot
        issued[u] += 1
        v = row[slot]
        assert take(v) == 3+roster[v][1].index(u)
        return v

    def grant(i):
        u = ring[i]
        while u in ring:
            u = pay(u)
        assert u in rim

    def setting():
        return tuple(issued[u] % 3 for u in ring)

    def stopped():
        return all(issued[ring[i]] and issued[ring[i]] % 3 == 0 for i in (0, 1, 3))

    for digit in "012345"+initial:
        grant(int(digit))
    assert stopped()
    before = setting()
    for letter in drive:
        while True:
            grant(0 if letter == "X" else 2)
            if stopped():
                break
    after = setting()
    for digits in ("012345", "031254"):
        for digit in "-"+digits:
            if digit != "-":
                grant(int(digit))
            for u in pilots:
                for _ in range(3):
                    assert pay(u) not in ring + pilots
        assert setting() == after
    assert used == Counter({u: len(w) for u, w in tickets.items()})
    return before, after


def action(x, y):
    p = tuple(y[i] for i in x)
    left = set(range(24))
    cycles = {}
    while left:
        u = start = min(left)
        cycle = []
        while u in left:
            cycle.append(u)
            left.remove(u)
            u = p[u]
        assert u == start
        cycles[len(cycle)] = tuple(sorted(cycle))
    assert sorted(cycles) == [2, 3, 19] and cycles[2] == (8, 13)
    # Conjugates of (XY)^57 exchange these unordered pairs.
    pairs = [cycles[2]]
    for i, j in pairs:
        for step in (x, y):
            edge = tuple(sorted((step[i], step[j])))
            if edge not in pairs:
                pairs.append(edge)
    assert len(pairs) == 276


def check():
    data = json.loads(gzip.decompress((HERE / "chamber.json.gz").read_bytes()))
    assert set(data) == {"1", "202"}
    assert [int(r[0]) for r in ROWS] == list(range(24))
    calibration = None
    for label, block in data.items():
        panels = []
        cases = block["cases"]
        settings = {}
        for parity in (0, 1):
            answers = [panel(block, group[0], parity) for group in cases]
            assert answers == [s[2][parity::2] for s in ROWS] and len(set(answers)) == 24
            panels.append(answers)
            observed = [[answers.index(panel(block, trial, parity)) for trial in group]
                        for group in cases]
            x, y = ([row[k] for row in observed] for k in (1, 2))
            assert x == [int(row[3]) for row in ROWS]
            assert y == [int(row[4]) for row in ROWS]
            assert sorted(x) == sorted(y) == list(range(24))
            action(x, y)
            for i, (row, group) in enumerate(zip(observed, cases, strict=True)):
                assert row[3:] == [{8: 13, 13: 8}.get(i, i), {16: 19, 19: 16}.get(i, i), i]
                for answer, drive, books in zip(row, WORDS, group, strict=True):
                    expected = i
                    for letter in drive:
                        expected = (x if letter == "X" else y)[expected]
                    assert answer == expected
                    if parity == 0:
                        a, b = audit(block, books, ROWS[i][1].strip("-"), drive)
                        assert settings.setdefault(i, a) == a
                        assert settings.setdefault(answer, b) == b
            assert len(set(settings.values())) == 24
        if calibration is None:
            calibration = x, y, panels
        assert calibration == (x, y, panels)
        print(label, "both panels recover 24 answers and all 276 exchanges follow")
    run_path(str(HERE / "two_rows.py"))["compare"](*calibration)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
