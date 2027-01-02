"""Verify the bilateral relays and compare the two far clocks against free records."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
CHECK = run_path(str(HERE.parents[2] / "read.py"))["check_prefix"]
Q = LAB["Q"]


def contacts(chart, pages, v, incoming):
    return tuple(chart[v][incoming][w-3*incoming] for w in pages[v] if (w >= 3) == incoming)


def frame(chart, changes):
    assert set(map(int, changes)) <= set(chart)
    pages = {v: bytes.fromhex(changes.get(str(v), "")) for v in chart}
    for v, (doors, _) in chart.items():
        assert all(w < 6 for w in pages[v])
        for slot, q in enumerate(doors):
            if q in chart:
                assert pages[v].count(slot) == pages[q].count(3+chart[q][1].index(v))
    return pages


def audit():
    data = decompress(LAB["FILE"].read_bytes())
    assert sha256(data).hexdigest() == (
        "62e94ea79414a032b7c8d67edd590e781831f81c28437a84b99661453c5bbf2a")
    runs = iter(json.loads(data))
    raw = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    counts = Counter()
    for n, scan, key, initial, marks in LAB["openings"]():
        _, readers, circuits, chart, _ = layouts[n]
        arms = LAB["A"]["LAB"]["appointments"](readers, circuits)
        books, _ = Q["validate_release"](chart, circuits, key, raw[f"{n}/{scan}"][key])
        start = dict(zip(sorted(chart), initial, strict=True))
        assert len(marks) == Q["LAB"]["COUNT"][n]
        for k in (1, len(marks)):
            row = next(runs)
            assert row[:4] == [n, scan, key, k]
            words = CHECK(chart, books, marks[k-1][0], readers[1], k)
            copies = row[4]
            assert [t for t, _, _ in copies] == [None, arms[0][1], arms[1][1]]
            for grant, total, changes in copies:
                assert total == copies[0][1] + int(grant is not None)
                first, second, third, fourth = steps = [frame(chart, d) for d in changes]
                if grant is None:
                    for v in chart:
                        assert books[v].startswith(words[v] + b"".join(d[v] for d in steps))
                for (_, b, w), (u, c, p, s) in zip(arms, readers[1:], strict=True):
                    # Read y from the unmodified continuation before testing the copies.
                    future = books[u][len(words[u]):]
                    intake = next(bytes(g) for i,g in groupby(future, lambda a: a >= 3) if i)
                    y = int(3+chart[u][1].index(c) in intake)
                    assert sorted(contacts(chart, {u:intake}, u, True)) == sorted([s]+[c]*y)
                    balance, hand = start[b]
                    for a in words[b]:
                        if a < 3:
                            assert a == hand and balance >= 2
                            hand = (hand+1) % 3
                            balance -= 1
                        else:
                            balance += 1
                    assert balance-1 == 1+y
                    size = 1+y+int(grant == b)
                    issued = tuple(chart[b][0][(hand+j)%3] for j in range(size))
                    assert issued[:2] == (w,c)[:size]
                    assert contacts(chart, first, b, False) == issued
                    bit = int(y or grant == b)
                    assert contacts(chart, second, c, False).count(u) == bit
                    # The reader can split the intakes by its own outgoing jobs.
                    for step in (first, third):
                        assert step[u] and max(step[u]) < 3
                    # The reader spends the earlier payment before its next
                    # primary intake. Check the independent return at C.
                    assert contacts(chart, third, u, False) == (p,) + (c,)*bit
                    assert contacts(chart, third, c, True).count(u) == bit
                    assert len(second[u]) == len(third[u]) == 1+bit
                    assert len(second[u])+len(fourth[u]) == 3
                    for step, clock, companion in ((second, s, bit), (fourth, p, 1-bit)):
                        assert step[u] and min(step[u]) >= 3
                        assert sorted(contacts(chart, step, u, True)) == sorted([clock]+[c]*companion)
                    label = "free" if grant is None else "funded" if grant == b else "opposite"
                    counts[label, y, bit, 1-bit] += 1
    assert next(runs, None) is None and sum(counts.values()) == 768
    assert set(counts.values()) == {128} and len(counts) == 6
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case, count in sorted(audit().items()):
        print(*case, count)
