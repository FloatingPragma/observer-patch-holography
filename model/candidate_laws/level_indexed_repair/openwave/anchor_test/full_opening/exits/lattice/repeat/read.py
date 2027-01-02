"""Linear loop readings on successive issues at 32. Integer tests only."""

from bisect import bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RHYTHM = HERE.parents[1] / "rhythm"
R = run_path(str(RHYTHM / "clocks/read.py"))
F = run_path(str(RHYTHM / "frequency/read.py"))
D = R["D"]
V = range(38)


def basis():
    todo = [0]
    paths = {0: [0]}
    edges = {tuple(sorted((u, v))) for u in V for v in D[u] if v != 38}
    for u in todo:
        for v in D[u]:
            if v == 38 or v in paths:
                continue
            paths[v] = paths[u] + [v]
            edges.remove(tuple(sorted((u, v))))
            todo.append(v)
    assert len(todo) == 38 and len(edges) == 17
    return [paths[u] + paths[v][::-1] for u, v in sorted(edges)]


LOOPS = basis()


def track(s, pages, off):
    b = R["Books"](s, pages)
    j = bisect_right(b.ticks[32], off)
    vectors = []
    for i in b.ticks[32][j - 2 : j + 24]:
        front = b.front(32, i, False)

        def issued(x, y):
            return bisect_right(b.sent[x][y], front[x])

        vectors.append(
            tuple(
                sum(issued(x, y) - issued(y, x) for x, y in pairwise(r)) for r in LOOPS
            )
        )
    assert len(vectors) == 26
    v = tuple(tuple(y - x for x, y in zip(a, b)) for a, b in pairwise(vectors))
    return v[1:], tuple(
        tuple(y - x for x, y in zip(a, b)) for a, b in zip(vectors, vectors[2:])
    )


def constraints(panel, labels, pool):
    for row, k in zip(panel, labels, strict=True):
        w = row
        if pool:
            w = [
                tuple(x + y for x, y in zip(a, b))
                for a, b in zip(row, row[-1:] + row[:-1])
            ]
        if k == 0:
            yield from w
        else:
            for a, b, c in zip(w, w[1:], w[2:]):
                yield tuple(x + (-1) ** k * y + z for x, y, z in zip(a, b, c))


def reduce_rows(rows):
    # Maintain a reduced basis with one pivot in each occupied column.
    pivots = {}

    def clear(v, i, p):
        if not v[i]:
            return v
        t = [p[i] * x - v[i] * y for x, y in zip(v, p)]
        scale = gcd(*t) or 1
        return [x // scale for x in t]

    for row in rows:
        for i, p in pivots.items():
            row = clear(row, i, p)
        if any(row):
            j = next(i for i, x in enumerate(row) if x)
            pivots = {i: clear(p, j, row) for i, p in pivots.items()}
            pivots[j] = row
    return pivots


def evaluate(v, w):
    return tuple(sum(x * y for x, y in zip(r, w, strict=True)) for r in v)


def reading(a):
    if not any(a):
        return 0
    for k in (1, 2):
        if all(x + (-1) ** k * y + z == 0 for x, y, z in zip(a, a[1:], a[2:])):
            return k
    return None


def fit(panel, labels):
    rows = list(constraints(panel, labels, True))
    red = reduce_rows(rows)
    assert len(red) == 16
    (j,) = set(range(17)) - set(red)
    mag = lcm(*(row[i] for i, row in red.items()))
    w = [mag] * 17
    for i, row in red.items():
        w[i] = -row[j] * (mag // row[i])
    assert not any(evaluate(rows, w))
    for row, label in zip(panel, labels, strict=True):
        a = evaluate(row, w)
        assert reading(tuple(x + y for x, y in zip(a, a[-1:] + a[:-1]))) == label
    return tuple(w)


def correlations(a, k):
    # Six origins in the unwrapped record. Predict lags 2..18 from 0,1.
    q = 6 // k
    c = [
        sum(x * y for x, y in zip(a[:6], a[d : d + 6], strict=True)) for d in range(19)
    ]
    sign = (-1) ** (1 + k)
    assert c[0] > 0 and 2 * c[1] == sign * c[0]
    assert all(z == sign * y - x for x, y, z in zip(c, c[1:], c[2:]))
    assert 2 * c[2] == -c[0]
    for d in range(1, 7):
        delta = sum(a[i] ** (d - 1) * (a[i + 1] - a[i - 1]) for i in range(6, 12))
        if d < q:
            assert not delta
        if d in (q, 6):
            assert delta


def check():
    assert (
        sha256(decompress((RHYTHM / "arrivals.json.gz").read_bytes())).hexdigest()
        == "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    records = []
    panel = {}
    other = []
    for seed, s, h, k, label, pages, off in R["U"]["samples"]():
        if k != 2:
            continue
        v, pooled = track(s, pages, off)
        if seed == 519:
            other.append((label, pooled))
            continue
        assert v == v[:6] * 4
        v = v[:6]
        assert all(sum(x) == 0 for x in zip(*v))
        assert (
            pooled
            == tuple(
                tuple(x + y for x, y in zip(a, b)) for a, b in zip(v, v[-1:] + v[:-1])
            )
            * 4
        )
        name = "".join(sorted(label))
        assert panel.setdefault(v, name) == name
        records.append((name, pooled))
    assert len(panel) == 7 and len(records) == 150
    assert Counter(panel.values()) == {"": 1, "A": 1, "B": 1, "AB": 1, "AA": 1, "BB": 2}
    codes = {"": 0, "A": 1, "B": 1, "AB": 2, "AA": 1, "BB": 1}
    labels = tuple(codes[n] for n in panel.values())
    assert len(reduce_rows(constraints(panel, labels, False))) == 17
    w = fit(panel, labels)
    print("Weights", w, flush=True)
    ws = []
    for a in product((1, 2), repeat=6):
        it = iter(a)
        ws.append(fit(panel, [next(it) if n else 0 for n in panel.values()]))
    assert len(set(ws)) == 64
    print("All 64 assignments", flush=True)
    # Use the measured continuation for every distinct signed track.
    verified = Counter()
    for _, a in set(records):
        for u in ws:
            z = evaluate(a, u)
            k = reading(z)
            if k:
                correlations(z, k)
                verified[k] += 1
    assert verified == {1: 192, 2: 192}
    for name, v in records:
        a = evaluate(v, w)
        if name in ("A", "AB"):
            assert a[:3] == (
                (306673, -211526, -518199)
                if name == "A"
                else (965262, 224866, -1190128)
            )
        assert reading(a) == codes[name]
    print("519", Counter((n, reading(evaluate(v, w))) for n, v in other), flush=True)
    transfers = Counter()
    original = 0
    choices = Counter(reading(evaluate(a, u)) for _, a in other for u in ws)
    assert choices == {None: 14 * 64}
    print("All other", choices, flush=True)
    support = Counter()
    for flip, cold, runs in F["archive"]():
        s, h, _ = F["X"]["initial"](1744, flip, cold)
        for (p, o, z), (_, _, pages, _), _ in runs:
            if (o, z) != (240, 240):
                continue
            q = F["price"](F["X"]["RUN"](D, s, h, p)[0])
            v, a = track(s, pages, 120)
            k = reading(evaluate(a, w))
            if tuple(p) in F["P"]:
                assert q == k
                original += 1
                continue
            transfers[q, k] += 1
            support.update(reading(evaluate(a, u)) for u in ws)
    assert original == 14
    assert transfers == {(0, None): 50, (1, None): 70, (2, None): 20, (None, None): 76}
    assert support == {None: 216 * 64}
    print("Control", transfers, support)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
