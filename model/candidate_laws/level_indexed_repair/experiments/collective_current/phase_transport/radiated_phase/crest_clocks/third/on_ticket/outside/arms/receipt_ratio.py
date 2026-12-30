"""Receipt test on ordinary trains. All window and control outcomes retained."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "interval.py"))
ORIGIN = run_path(str(HERE / "count_clock.py"))["origins"]
F, R, B, P = 62737, 62742, 62832, 63112


def strict(panel, paths, groups):
    # Each marked receipt gets a signed path count and fixed payer priority.
    # An unmarked receipt has its own origin. Issues can be inserted just
    # after the preceding receipt, or before all receipts for leading issues.
    def position(key):
        v, u, _ = key
        level = sum(paths.get(key, {}).values())
        return groups.get(key, key), 4*level + panel[u][1].index(v)

    vertices, links = set(), {}
    seen, sent = set(), set()
    for u, (near, order, word) in panel.items():
        prev = None
        count = Counter()
        for x in word:
            count[x] += 1
            if x < 3:
                if near[x] not in panel:
                    continue
                key = (u, near[x], count[x])
                sent.add(key)
            else:
                key = (order[x-3], u, count[x])
                if key[0] in panel:
                    seen.add(key)
            v, h = position(key)
            vertices.add(v)
            if prev is not None:
                a, t = prev
                links[a, v] = max(links.get((a, v), t+1-h), t+1-h)
            if x >= 3:
                prev = v, h
    assert sent == seen
    edges = [(a, b, d) for (a, b), d in links.items()]
    times = ORIGIN(vertices, edges)
    assert all(times[b]-times[a] >= d for a, b, d in edges)


def compare(panel, long_gap=False):
    paths, groups, span = LAB["paths"](LAB["passages"](panel, -1))
    strict(panel, paths, groups)

    def difference(u, v, n):
        a, b = (u, v, n), (u, v, n+1)
        assert groups[a] == groups[b]
        row = paths[b].copy()
        LAB["add"](row, paths[a], -1)
        return row

    ref = difference(P, F, 1)
    assert sum(ref.values()) == 4

    def multiple(row, ratio):
        values = {}
        LAB["add"](values, row, 4)
        LAB["add"](values, ref, -ratio)
        return not span.reduce(values)

    result = []
    for u, v in ((P, F), (F, R), (F, B)):
        assert multiple(difference(u, v, 1), 4)
        test = difference(u, v, 14)
        count = sum(test.values())
        result.append((count, multiple(test, count)))
        if long_gap:
            assert multiple(difference(u, v, 242), 24)
    return result


def check():
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    flights = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
    assert set(flights) == {f"{r}/{w}" for r in (48, 52, 56, 60) for w in (0, 1)}
    for key, row in sorted(flights.items()):
        core = old[key+"/2/three"]["books"]
        extra = row["books"]
        assert all(core[u] == extra[u] for u in extra.keys() & core.keys())
        panel = {int(h): (near, order, bytes.fromhex(word))
                 for h, (near, order, word) in (core | extra).items()
                 if int(h) not in (64158, 64157, 64132, 64146)}
        assert len(panel) == 54
        result = compare(panel, key == "52/0")
        expected = 6 if key.startswith("52/") else 4
        assert result == [(expected, True), (expected, True), (4, True)]
        print(key, result, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
