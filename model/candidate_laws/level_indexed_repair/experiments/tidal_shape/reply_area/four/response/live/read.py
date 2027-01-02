"""Receipt-only checks of replies, transferred dates and rival delays."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "f5d22ffaa1db5636fb4bb8b296dd0ee17fa7b60a1375c278ff104e1fe31c8efe"
    rows = json.loads(raw)
    for r in rows:
        r["feeds"] = [(x, y, list(accumulate(a)), list(accumulate(b))) for x, y, a, b in r["feeds"]]
    return rows


def events(row, i):
    return [(v >= 3, row["peers"][i][v-3] if v >= 3 else row["doors"][i][v])
            for v in bytes.fromhex(row["words"][i])]


def arm(drive):
    return [1, 2, 3, 4, 5, 6, 7] if drive == "L" else [6, 5, 4, 3, 2, 1, 0]


def observed(row, v, partner, count):
    """Report replies in the buyer's intakes and dates on the partner's book."""
    order = events(row, v[0])
    groups = [(k, [n for _, n in g]) for k, g in groupby(order, key=lambda a: a[0])]
    first = int(groups[0][0])
    replies = []
    for i in range(first, first + 2*count, 2):
        pay, hear = groups[i:i+2]
        assert not pay[0] and len(pay[1]) == 3 and hear[0] and partner in hear[1]
        replies.append(hear[1].count(v[1]))
    buyers = [j for incoming, j in events(row, partner) if incoming]
    dates = {}
    for x, y, a, _ in row["feeds"]:
        if x == partner and y in v[2::2]:
            dates[y] = [t for j, t in zip(buyers, a, strict=True) if j == v[0]][:count]
    return list(zip(replies, zip(*(dates[y] for y in v[2::2]), strict=True), strict=True))


def offsets(row, v):
    result = []
    for i, x in enumerate(v[1:], 1):
        def offset(j):
            return (row["doors"][x].index(j) - row["h"][x]) % 3

        result.append((offset(v[i-1]), offset(v[i+1]) if i < len(v)-1 else None))
    return result


def signal(taps, lags, count):
    """The pair at an arm is (total replies, dates at its last reply)."""
    blank = (0,) * (len(taps)//2)
    old = previous = [(0, blank)] * len(taps)
    for n in range(1, count+1):
        line = []
        work = n
        for i, (back, forward) in enumerate(taps):
            if forward is None:
                marks = blank
            else:
                history = previous if lags[i] == 1 else old
                returned, marks = history[i+1]
                work += returned
            replies = (work + 2 - back)//3
            if previous[i][0] == replies:
                line.append(previous[i])
            else:
                assert previous[i][0] + 1 == replies
                if i % 2:
                    marks = marks[:i//2] + (work,) + marks[i//2+1:]
                line.append((replies, marks))
            if forward is not None:
                work = (work + 2 - forward)//3
        yield line[0][0] - previous[0][0], previous[0][1]
        old, previous = previous, line


def cleared(taps, count):
    """A competing model clears every purchase before the next."""
    last = [0] * (len(taps)+1)
    for n in range(1, count+1):
        prior = last[0]
        while True:
            work, line = n, []
            for i, (back, forward) in enumerate(taps):
                work += last[i+1]
                line.append((work + 2 - back)//3)
                if forward is not None:
                    work = (work + 2 - forward)//3
            line.append(0)
            if line == last:
                break
            assert all(x >= y for x, y in zip(line, last, strict=True))
            last = line
        yield last[0] - prior


def short(row):
    layout, _, _, drive = row["key"]
    mid = 3 if drive == "Y" else 4
    first = [{3: (4, 2), 2: (3, 1), 4: (4, 1), 5: (7, 2)},
             {3: (8, 3), 2: (3, 1), 4: (9, 3), 5: (9, 3)},
             {3: (10, 3), 2: (7, 2), 4: (8, 2), 5: (5, 1)}]
    for v in (list(range(mid-1, -1, -1)), list(range(mid+1, 8))):
        taps = offsets(row, v)
        actual = observed(row, v, mid, 32)
        assert actual == list(signal(taps, (1, 1), 32))
        other = signal(taps, (2, 1), 32)
        j, a, b = next((i, x[1][0], y[1][0]) for i, (x, y) in
                       enumerate(zip(actual, other), 1) if x[1] != y[1])
        assert (j, a) == first[layout][v[0]] and b == 0


def delays(rows):
    choices = set(product((1, 2), repeat=5))
    any_hit, all_hit, marks = set(), choices.copy(), choices.copy()
    local = [set(product((1, 2), repeat=3)) for _ in range(3)]
    immediate = slow = ties = 0
    for row in rows:
        layout, _, _, drive = row["key"]
        if drive in "YZ":
            short(row)
            continue
        if drive == "X":
            continue
        v = arm(drive)
        taps = offsets(row, v)
        actual = observed(row, v, 0 if drive == "L" else 7, 1100)
        replies = [x for x, _ in actual]
        immediate += sum(x != y for x, y in zip(replies, cleared(taps, 1100), strict=True))
        hit, both = set(), set()
        for choice in choices:
            guess = list(signal(taps, choice, 1100))
            wrong = sum(x != y[0] for x, y in zip(replies, guess, strict=True))
            if choice == (2,)*5:
                slow += wrong
                ties += not wrong
            if not wrong:
                hit.add(choice)
                if actual == guess:
                    both.add(choice)
        any_hit |= hit
        all_hit &= hit
        marks &= both
        local[layout] &= {q[:3] if drive == "L" else q[2::-1] for q in both}
    assert (immediate, slow, ties) == (9160, 4850, 6)
    assert marks == {q for q in choices if q[:3] == (1, 1, 1)}
    assert local == [{(1, 1, 1), (1, 2, 1)}, {(1, 1, 1)}, {(1, 1, 1)}]
    assert len(any_hit) == 32 and len(all_hit) == 16
    print("Fits on any opening, on all, and also on dates:", len(any_hit), len(all_hit), len(marks))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = archive()
    assert len(rows) == 60 and sum(len(r["feeds"]) for r in rows) == 216
    replay = run_path(str(HERE / "replay.py"))["replay"]
    for row in rows:
        replay(row)
    delays(rows)
    run_path(str(HERE / "transfer.py"))["run"](rows, events, arm)
    run_path(str(HERE / "check_echo.py"))["run"]()
