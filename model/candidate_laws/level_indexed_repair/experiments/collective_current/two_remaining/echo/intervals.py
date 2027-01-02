"""Sharp gap ratios under fixed delivery, using the endpoint marks from 1486."""
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[3] / "openRSI" / "thermal" / "shells"
fit = run_path(str(HERE / "dates.py"))["fit"]


def read(name, digest):
    raw = gzip.decompress((SHELLS / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def chains(a, b, n, across):
    """Positive indices are 19. Negative indices name 40 as in purchase C."""
    forth = [-136, 168, 170, -139, 174, 176, -142, 181, 182,
             -144, -145, 187, 191, -148, 194]
    back = [-149, 192, 193, -146, 186, -143, 180, -140, 171, 173, -137]

    def count(path):
        # Add inequalities next >= current + weight. Count strict links.
        x = y = r = strict = 0
        terms = [0, 0, 0, 0]
        events = [i if i > 0 else i + 150 - n for i in path]
        for u, v in zip(events, events[1:]):
            if u > 0 and v > 0:
                assert v > u
                x += v - u
            elif u < 0 and v < 0:
                assert v < u
                y += u - v
            elif u > 0:
                if b[-v - 1] >= u:
                    r += 1
                    terms[0] += 1
                else:
                    assert a[u - 1] < -v
                    strict += 1
                    terms[3] += 1
            elif a[v - 1] < -u:
                assert b[-u - 1] < v
                terms[1] += 1
                r -= 1
                strict += 1
            else:
                terms[2] += 1
        assert terms[0] == terms[1] and terms[2] == terms[3]
        if across:
            assert terms == ([6, 6, 6, 6] if path[0] > 0 else [5, 5, 6, 6])
        assert r == 0 and strict > 0 and abs(events[-1]) == abs(events[0]) + 1
        return x, y

    if across:
        middle = forth + [197, -151, 201, 203, -152, -154, 198, 200] + back
        assert count([164, -135] + middle + [165]) == (19, 4)
        assert count(middle) == (19, 3)
    else:
        assert count([164, -135] + forth + [198] + back + [165]) == (16, 2)
        assert count(back + [165, 167, -134, 162, 164, -135] + forth + [-150]) == (16, 2)


def construct(a, b, n, limits, delay, period):
    """Find weak dates by integer lower bounds, then check every original edge."""
    m = 198
    edges = set()

    def edge(i, j, w):
        # Date at j >= date at i + w. Use a single repeating template.
        edges.add((i, j, w))

    for start, size, (lo, hi) in ((0, m, limits[0]), (m, n, limits[1])):
        for j in range(start, start + size - 1):
            edge(j, j + 1, lo)
            edge(j + 1, j, -hi)
        if period:
            edge(start + size - 1, start, lo - period)
            edge(start, start + size - 1, period - hi)

    # A fully internal purchase supplies comparisons across both ends.
    offset = int(bool(period))
    for i, t in enumerate(a[offset * m:(offset + 1) * m]):
        j = t - offset * n
        if period or j > 0:
            edge(m + (j - 1) % n, i, ((j - 1) // n) * period)
        if period or j < n:
            edge(i, m + j % n, -(j // n) * period)
    for j, t in enumerate(b[offset * n:(offset + 1) * n]):
        i = t - offset * m
        if period or i > 0:
            edge((i - 1) % m, m + j, delay + ((i - 1) // m) * period)
        if period or i < m:
            edge(m + j, i % m, -delay - (i // m) * period)

    dates = [0] * (m + n)
    for _ in range(m + n):
        changed = False
        for i, j, w in edges:
            if dates[j] < dates[i] + w:
                dates[j] = dates[i] + w
                changed = True
        if not changed:
            break
    assert all(dates[j] >= dates[i] + w for i, j, w in edges)
    x = [dates[i % m] + (i // m) * period for i in range(len(a))]
    y = [dates[m + j % n] + (j // n) * period for j in range(len(b))]
    for book, (lo, hi) in zip((x, y), limits, strict=True):
        assert all(lo <= v - u <= hi for u, v in zip(book, book[1:]))
    for i, j in enumerate(a):
        assert j == 0 or y[j - 1] <= x[i]
        assert j == len(b) or x[i] <= y[j]
    for j, i in enumerate(b):
        assert i == 0 or x[i - 1] + delay <= y[j]
        assert i == len(a) or y[j] <= x[i] + delay


def verify():
    cd = read("rate_transfer", "a16c7237789d7ca3d4e6a1204e1df3a91e59aa953cc705a47c0f8dee3adc9fd1")
    middle = read("three_replies", "c2399dc5e3bd15ab2051e764049c204f2a9d6b73e420010ec87057e3fcd79f68")
    periods = {150: (824, 1516), 147: (822, 1514), 144: (823, 1518)}
    for rev, (key, c, d), (other, e, *_) in zip((False, True), cd, middle, strict=True):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        for row, n in ((c, 150), (e, 147), (d, 144)):
            _, start, *laps = row
            assert start == [121, 122] and len(laps) == 104
            a, b = [], []
            for t, (_, (left, right)) in enumerate(laps):
                assert len(left) == 198 and len(right) == n
                a.extend(max(0, v - 122) for v in left)
                b.extend(max(0, v - 121) for v in right)
                single_a = [max(0, v - t * n) for v in a[-198:]]
                single_b = [max(0, v - t * 198) for v in b[-n:]]
                chains(single_a, single_b, n, False)
                if t:
                    assert (single_a, single_b) == (a[:198], b[:n])
                else:
                    fit(single_a, single_b)
                    construct(single_a, single_b, n, ((1, 18), (1, 18)), 22, 0)
            fit(a, b)
            chains(a, b, n, True)
            t1, t2 = periods[n]
            construct(a, b, n, ((1, 23), (1, 22)), 27, t1)
            construct(a, b, n, ((2, 42), (1, 41)), 50, t2)


if __name__ == "__main__":
    verify()
    print("Fixed delays checked on 624 purchases and six full blocks.")
