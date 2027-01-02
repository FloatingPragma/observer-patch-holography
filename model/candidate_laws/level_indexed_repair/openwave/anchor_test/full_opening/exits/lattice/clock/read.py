"""Paired loop currents on two receipt clocks of 32. Only the archived signed books."""

from collections import Counter
from bisect import bisect_left
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RHYTHM = HERE.parents[1] / "rhythm"
READ = run_path(str(RHYTHM / "relative.py"))
D = READ["R"]["D"]
RINGS = run_path(str(HERE.parent / "loops/read.py"))["EXAMPLE"]
ORIENTED = [list(pairwise(r + r[:1])) for r in RINGS]
U = 32


def cuts(s, pages, offset):
    """Smallest local-prefix cuts through each closing issue at 32."""
    book = [bytes.fromhex(pages[str(v)]) for v in range(38)]
    end = offset + 48
    assert book[U][offset] >= 251 and book[U][end - 1] < 251
    issue = {(u, v): [] for u, row in enumerate(D) for v in row}
    for u, w in enumerate(book):
        for i, op in enumerate(w):
            if op < 251:
                issue[u, D[u][op - 248]].append(i)
    seen = Counter()
    pos = [0] * 38
    busy = set()

    def fill(v, last):
        if pos[v] > last:
            return
        assert v not in busy
        busy.add(v)
        while pos[v] <= last:
            op = book[v][pos[v]]
            if op >= 251:
                u = s[v][op - 251]
                fill(u, issue[u, v][seen[u, v]])
                seen[u, v] += 1
            pos[v] += 1
        busy.remove(v)

    # Count issues in the past, including issues whose other end is outside
    # the cut. Both ends are joined by directed ordinal on the complete books.
    def current():
        return tuple(
            sum(
                bisect_left(issue[u, v], pos[u]) - bisect_left(issue[v, u], pos[v])
                for u, v in ring
            )
            for ring in ORIENTED
        )

    before = {}
    tracks = {21: [], 25: []}
    start = offset - 12
    assert start > 0 and book[U][start - 1] < 251
    payers = set()
    for i in range(start, end):
        op = book[U][i]
        if op >= 251:
            payer = s[U][op - 251]
            assert payer not in payers
            payers.add(payer)
        elif payers:
            fill(U, i)
            cur = current()
            for p in payers:
                if i >= offset:
                    x, y = before[p]
                    tracks[p].append((cur[0] - x, cur[1] - y))
                before[p] = cur
            payers.clear()
    assert all(len(v) == 12 for v in tracks.values())
    return tracks


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def power(a, b):
    u, v = sum(a), sum(b)
    return u * u + v * v + (u + v) ** 2


def check_line(track):
    # No fitted offset, no observed third mark. Forecast recursively.
    pred = track[:2]
    while len(pred) < len(track):
        pred.append(tuple(-x - y for x, y in zip(pred[-2], pred[-1])))
    assert pred == track
    a, b = track[:2]
    assert all(area(x, y) == area(a, b) for x, y in pairwise(track))
    for seq in ([sum(p) for p in track], [sum(p) ** 2 for p in track]):
        # All three phases from the first block. Every target occurs later in the archive.
        x = [3 * v - sum(seq[:3]) for v in seq]
        corr = [sum(u * v for u, v in zip(x[:3], x[k : k + 3])) for k in range(10)]
        assert all(
            2 * c == (2 if k % 3 == 0 else -1) * corr[0] for k, c in enumerate(corr)
        )
        assert (corr[0] == 0) == (power(a, b) == 0)
    return power(a, b), area(a, b)


def savings(answer):
    p, d = answer
    return 2 if p == 38 else 0 if (p, d) == (26, -2) else 1


def cycles():
    # Check one whole causal window per orbit of the existing finite graph,
    # independently of the recorded launch windows.
    c = READ["C"]
    r = READ["R"]
    _, _, cold, _ = r["archive"]()[0]
    slots, h, _ = r["X"]["initial"](1744, False, cold)
    graph = c["census"](h, slots)
    assert len(graph) == 4363
    cover = {U}
    for _ in range(6):
        cover = cover | {v for v in range(38) if cover.intersection(D[v])}
    assert cover == set(range(38))
    seen = set()
    result = set()
    for root in graph:
        path = []
        t = root
        for _ in range(14):
            path.append(t)
            t = graph[t][0]
        if root in seen or root != t:
            continue
        assert len(set(path)) == 14
        seen.update(path)
        for priority in (False, True):
            s = [sorted(row, reverse=priority) for row in slots]
            word = [bytearray() for _ in D]
            for t in path:
                lane, hand, credit, *_ = t
                assert t[-1] == 2
                target = [set() for _ in range(39)]
                for u in range(lane, 38, 2):
                    for j in range(3 if u < 2 else min(3, credit[u])):
                        d = (hand[u] + j) % 3
                        word[u].append(248 + d)
                        target[D[u][d]].add(u)
                assert list(map(len, target)) == graph[t][2]
                for v in range(38):
                    for j, u in enumerate(s[v]):
                        if u in target[v]:
                            word[v].append(251 + j)
            for row in word:
                assert row.count(248) == row.count(249) == row.count(250) > 0
            assert len(word[U]) == 12
            assert word[U].count(251) == word[U].count(252) == 3
            i = next(
                i for i, op in enumerate(word[U]) if op >= 251 and word[U][i - 1] < 251
            )
            data = cuts(
                s, {str(u): (p * 14).hex() for u, p in enumerate(word)}, 9 * 12 + i
            )
            answer = tuple(check_line(data[p]) for p in (21, 25))
            result.add((root[-2], answer))
    assert len(seen) == 98 and len(result) == 7
    return result


def check():
    assert (
        sha256(decompress((RHYTHM / "arrivals.json.gz").read_bytes())).hexdigest()
        == "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    total = Counter()
    controls = Counter()
    misses = Counter()
    outcomes = {}
    example = {}
    one_loop = {249: set(), 252: set()}
    errors = Counter()
    tables = {}
    for seed, s, h, k, label, pages, offset in READ["samples"]():
        data = cuts(s, pages, offset)
        pair = tuple(check_line(data[p]) for p in (21, 25))
        # Offset 240 exclusively denotes the n=96 arrival archive.
        n = 96 if offset == 240 else 8 + offset // 12
        j = 12 * n - 31
        assert offset + 48 <= j - 1
        book = bytes.fromhex(pages[str(U)])
        if (pair[0][0] > 2) != (book[j] >= 251):
            errors[seed, k] += 1
        if seed == 519:
            controls[seed, k] += 1
            continue
        key = tuple(s[U])
        if key not in tables:
            tables[key] = READ["R"]["prices"](h, s)
        prices = tables[key]
        for p, answer in zip((21, 25), pair):
            if savings(answer) != prices[label]:
                misses[k, p] += 1
        if k != 2:
            controls[seed, k] += 1
            continue
        total[label, pair] += 1
        assert book[j] == (252 if pair[0][0] > 2 else 249)
        if n == 16 and s[U][0] == 21:
            example[label] = (book[:161], data[21][:2], book[161])
        # Control for the suggestion that combining the two loops is necessary.
        x, y = (v[0] for v in data[21][:2])
        one_loop[book[j]].add(x * x + y * y + (x + y) ** 2)
        outcomes.setdefault((n, key, book[: j - 1]), Counter())[book[j]] += 1
        assert savings(pair[1]) == prices[label]
        if label == "A":
            assert all(x == -y for x, y in data[25])
            assert any(x for x, y in data[25])
    assert total == {
        ("", ((2, -1), (26, -2))): 8,
        ("A", ((2, 2), (0, 0))): 26,
        ("B", ((8, 4), (6, 2))): 26,
        ("AB", ((6, 4), (38, 12))): 36,
        ("BA", ((6, 4), (38, 12))): 18,
        ("AA", ((2, -1), (6, -2))): 18,
        ("BB", ((42, -3), (26, -3))): 6,
        ("BB", ((26, 2), (26, 6))): 12,
    }
    assert controls == {
        (1744, 1): 42,
        (1744, 3): 42,
        (519, 1): 14,
        (519, 2): 14,
        (519, 3): 14,
    }
    assert misses == {(1, 21): 30, (1, 25): 24, (2, 21): 62, (3, 21): 24, (3, 25): 24}
    assert cycles() == {("".join(sorted(label)), pair) for label, pair in total}
    collisions = [x for x in outcomes.values() if len(x) > 1]
    assert len(collisions) == 10 and sum(sum(x.values()) for x in collisions) == 68
    assert sum(min(x.values()) for x in collisions) == 30
    assert max(one_loop[249]) == 6 and min(one_loop[252]) == 14
    prefix = example["A"][0]
    assert example["A"] == (prefix, [(-1, 0), (2, -2)], 249)
    assert example["B"] == (prefix, [(-2, 0), (4, -2)], 252)
    assert errors == {
        (1744, 1): 18,
        (1744, 3): 18,
        (519, 1): 8,
        (519, 2): 14,
        (519, 3): 14,
    }
    print("Receipt prediction errors", dict(errors))
    print("Clock 21, clock 25 (power, area) and counts", dict(total))
    print("Control counts", dict(controls), "Savings misses", dict(misses))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
