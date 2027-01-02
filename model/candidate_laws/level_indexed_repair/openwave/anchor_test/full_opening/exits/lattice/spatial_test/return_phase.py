"""Check the opposite displacements, paid paths and measured correlation lags."""

from runpy import run_path
from pathlib import Path
from bisect import bisect_left, bisect_right
from collections import Counter

LAB = run_path(str(Path(__file__).resolve().with_name("read.py")))
L, R = (5, 8), (11, 14)


def window(g, site, n, split=False):
    """Group receipts by local issue count, independent of priority within an intake."""
    v, w = site

    def index(i):
        return i if split else bisect_left(g.ticks[v], i)

    marks = [index(x) for x in g.got[v][0][7 * n : 7 * n + 8]]
    assert len(marks) == 8 and all(a < b for a, b in zip(marks, marks[1:]))
    bins = [[] for _ in range(7)]
    for x in g.got[v][w]:
        k = bisect_right(marks, index(x)) - 1
        if 0 <= k < 7:
            bins[k].append(x)
    return bins


def counts(g, site, n, split=False):
    return tuple(map(len, window(g, site, n, split)))


def turn(x, d):
    return tuple(x[(j - d) % 7] for j in range(7))


def delta(x, y):
    return tuple(u - v for u, v in zip(x, y, strict=True))


def train():
    # Calibrate only on blank and A. Archive order puts B before A.
    sample = {}
    for name, flip, job, g, _ in LAB["records"]():
        if name != "start" or flip:
            break
        if job in ([0, 0, 0, 300], [12, 0, 0, 300]):
            sample[job[0]] = tuple(counts(g, s, 15) for s in (L, R))
    first, last = [delta(x, y) for x, y in zip(sample[12], sample[0], strict=True)]
    assert first == (0, 0, 0, 1, -1, 0, 0)
    (shift,) = [d for d in range(7) if turn(first, d) == last]
    assert shift == 3
    return sample[0], shift


def correlations(x, y, d):
    # Seven actual origins on the leading clock and later recorded continuations.
    assert x == x[:7] * 3 and y == y[:7] * 3
    for lag in range(15):
        k = (lag - d) % 7
        assert sum(x[t] * y[t + lag] for t in range(7)) == 2 * (k == 0) - (k in (1, 6))
    sq = [7 * sum((x[t] * x[t + lag]) ** 2 for t in range(7)) - 4 for lag in range(15)]
    assert sq == [10, 3, -4, -4, -4, -4, 3] * 2 + [10]
    assert sq[0] * sq[2] - sq[1] ** 2 == -49


def paid(g, site, dest, n, outcomes, late):
    v, w = site
    u, r = dest
    offset = 2 if site == L else 1
    p = g.got[v][w][4 * n + offset - 1]
    q = g.got[u][r][4 * n + 2]
    origin = bisect_left(g.ticks[v], p) - 15 * n
    predicted = {5: 10, 6: 12} if site == L else {2: 9, 4: 11}
    assert bisect_left(g.ticks[u], q) == 15 * n + predicted[origin]
    reached = g.via(p, (v, 0, u))
    assert reached < q
    lead = 3 if site == L else 2
    active = origin == min(predicted)
    if active:
        assert window(g, site, n)[lead] == [p]
        assert window(g, dest, n)[lead + 3] == [q]
        later = g.via(g.got[v][0][7 * n + lead + 1], (v, 0, u))
        late[v, later >= q] += 1
    outcomes[v, active] += 1
    return active


def check():
    base, d = train()
    results = Counter()
    late = Counter()
    changed = Counter()
    singles = {}
    for name, flip, job, g, _ in LAB["records"]():
        if name == "records":
            key = job[0] == 34, job[0] == 37
            grants = job[1]
        elif name == "control":
            key = 34 in job[0], 37 in job[0]
            grants = 2
        else:
            key = tuple(map(bool, job[:2]))
            grants = 2
        n = 15 + job[2]
        words = tuple(counts(g, s, n) for s in (L, R))
        if grants != 2:
            x = delta(words[0], base[0])
            y = delta(words[1], base[1])
            assert (x, y) != singles[key] and y == singles[key][1]
            changed["no transfer", grants] += 1
            continue
        a = paid(g, L, R, n, results, late)
        b = paid(g, R, L, n, results, late)
        assert (a, b) == key
        x, y = [delta(w, ref) for w, ref in zip(words, base, strict=True)]
        # Predict the other side of each change from its first local observation.
        left = (0, 0, 0, int(a), -int(a), 0, 0)
        right = (0, 0, int(b), -int(b), 0, 0, 0)
        assert delta(x, left) == turn(right, d)
        assert delta(y, right) == turn(left, d)
        for v, w in zip((L, R), words, strict=True):
            assert (counts(g, v, n, True) != w) == flip
        tracks = [
            sum((delta(counts(g, v, i), ref) for i in range(n, n + 3)), ())
            for v, ref in zip((L, R), base, strict=True)
        ]
        assert tracks == [x * 3, y * 3]
        if a != b:
            assert singles.setdefault(key, (x, y)) == (x, y)
            correlations(*(tracks if a else tracks[::-1]), d)
        changed["two", key] += 1
    assert results == {
        (v, p): 404 if p else 128 for v in (5, 11) for p in (False, True)
    }
    assert late == {(5, False): 404, (11, False): 202, (11, True): 202}
    assert changed == {
        ("no transfer", 0): 48,
        ("no transfer", 1): 48,
        ("two", (False, False)): 18,
        ("two", (True, False)): 110,
        ("two", (False, True)): 110,
        ("two", (True, True)): 294,
    }
    # Reflection exchanges the single-donor trials and flips both signed words.
    for a, b in zip(singles[True, False], singles[False, True], strict=True):
        assert b == tuple(-a[(2 - i) % 7] for i in range(7))
    print("Shift", d, "signed readings", results, "delayed comparison", late)
    print("Transfer and failures", changed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
