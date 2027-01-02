"""A six-edge current, its square, and a held-out stationarity prediction."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
L = run_path(str(BASE / "late_dates.py"))
R = L["R"]


def series(chart, ring, pages):
    """Each issue newly in the panel past of the completed intake counts once."""
    positive = set(pairwise(ring + (ring[0],)))
    assert all(b in chart[a][0] for a, b in positive)
    sent = {}
    number = Counter()
    for v, page in pages.items():
        for i, word in enumerate(page):
            if word % 8 < 3:
                b = chart[v][0][word % 8]
                number[v, b] += 1
                sent[v, b, number[v, b]] = i
    seen = Counter()
    position = Counter()

    def follow(v, i):
        value = 0
        while position[v] <= i:
            a = pages[v][position[v]]
            if a % 8 >= 3:
                src = chart[v][1][a % 8 - 3]
                if src in pages:
                    seen[src, v] += 1
                    j = sent[src, v, seen[src, v]]
                    assert pages[src][j] // 8 == a // 8
                    value += follow(src, j)
            else:
                dest = chart[v][0][a % 8]
                value += int((v, dest) in positive) - int((dest, v) in positive)
            position[v] += 1
        return value

    u = ring[0]
    values = []
    for incoming, events in groupby(enumerate(pages[u]), lambda t: t[1] % 8 >= 3):
        if incoming:
            idx = list(events)[-1][0]
            values.append(follow(u, idx))
    return values


def releases():
    tail = decompress((BASE / "later.json.gz").read_bytes())
    assert sha256(tail).hexdigest() == L["DIGEST"]
    ext = {}
    for n, s, key, k, row in json.loads(tail):
        assert s not in ext.setdefault((n, key, k), {})
        ext[n, key, k][s] = row[0]
    for n, key, k, g, layout, prefix, pages, _, charged in L["T"]["trials"]():
        if g != (1, 0):
            continue
        steps = ext.pop((n, key, k))
        assert steps[0] == steps[1] and len(steps[0]) == 12
        chart = layout[2]
        for step in steps[0]:
            for w, page in R["frame"](chart, step).items():
                pages[w] += page
        post = {w: pages[w][len(prefix[w]) :] for w in chart}
        for w, page in post.items():
            for slot, v in enumerate(chart[w][0]):
                if v in chart:
                    reply = 3 + chart[v][1].index(w)
                    assert [t // 8 for t in page if t % 8 == slot] == [
                        t // 8 for t in post[v] if t % 8 == reply
                    ]
        bills = tuple(charged[v] for _, u, a in layout[3] for v in (u, a))
        yield n, key, k, layout, prefix, post, bills
    assert not ext


def audit():
    cases = defaultdict(list)
    errors = Counter()
    local = defaultdict(set)
    for n, key, k, layout, prefix, post, bills in releases():
        readers, rings, chart, roles, _ = layout
        u, c, p, _ = readers[1]
        v, d, _, _ = readers[2]
        b = roles[1][0]
        ring = (u, c, rings[1][2], rings[2][-3], b, p)
        assert R["marks"](post[u], chart, readers[1]) == [1, 0] * 8

        def intake(w):
            return next(
                list(h)
                for incoming, h in groupby(reversed(prefix[w]), lambda a: a % 8 >= 3)
                if incoming
            )

        z = int(3 + chart[v][1].index(d) in intake(v))
        y = len(intake(b)) - 1
        signed = series(chart, ring, post)
        assert all(a * a in (1, 4) for a in signed[2:])
        h = [(2 * a * a - 5) // 3 for a in signed[2:]]
        assert len(h) == 14
        forecast = [(y, 1 - z, 1 - z, y)[i % 4] for i in range(14)]
        miss = next(
            (
                i
                for i, a in enumerate(signed[2:], 3)
                if a * a != 1 + 3 * forecast[i - 3]
            ),
            0,
        )
        errors[n, k, miss] += 2
        local[n, k, key[:2], z].add((post[u], bills, signed[2] ** 2))
        cases[n, k].append(h)
    assert len(local) == 128
    for pair in local.values():
        assert len({(book, bills) for book, bills, q in pair}) == 1
        assert {q for book, bills, q in pair} == {1, 4}
    assert errors == {
        (202, 1, 0): 128,
        (202, 6, 0): 128,
        (5, 1, 0): 128,
        (5, 4, 14): 64,
        (5, 4, 0): 32,
        (5, 4, 16): 32,
    }
    print("First failed mark (0 for none)", errors)
    for condition, panel in cases.items():
        assert len(panel) == 64
        origins = [line[j:] for line in panel for j in range(4)]
        scale = len(origins)

        def dot(i, j):
            return sum(a[i] * a[j] for a in origins)

        target = [scale, scale // 2, 0, scale // 2]
        stop = 8 if condition == (5, 4) else 11
        for i in range(stop):
            assert sum(a[i] for a in origins) == 0
            for j in range(i, stop):
                assert dot(i, j) == target[(j - i) % 4]
        observed = [dot(0, j) for j in range(11)]
        if stop == 8:
            assert observed[8:] == [192, 64, 0]
        for line in panel:
            assert line[:11] == (line[:4] * 3)[:11]
        print(condition, "sums over", scale, "origins", observed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
