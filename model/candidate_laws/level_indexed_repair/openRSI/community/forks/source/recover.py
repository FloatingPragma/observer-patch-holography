"""Use 141 successive local gaps at 38 to reconstruct and predict every call under 33."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
helper = run_path(str(HERE / "read.py"))
D, X = helper["D"], helper["X"]
K = 300


def split(gaps, p):
    """The other replies vary in every residue class of the short arm."""
    b = []
    for i in range(p):
        values = set(gaps[i::p])
        assert values in ({1, 2}, {2, 3})
        b.append(int(1 in values))
    return [3 - g - b[i % p] for i, g in enumerate(gaps)], b


def repeated(a, n):
    assert len(a) >= n and all(e == a[i % n] for i, e in enumerate(a))
    return a[:n]


def compile_arm(u, parent, returns):
    """Each call predicts a list of signed issues (worker, numbered door)."""
    p = D[u].index(parent)
    children = [D[u][(p + 1 + i) % 3] for i in range(2)]
    # Turn 0 follows the last successful call strictly before call 0.
    indices = [i for i, b in enumerate(returns) if b]
    start = indices[-1] - len(returns)
    gaps = [j - i for i, j in pairwise([start] + indices)]
    if u == 129:
        assert children == [64, 134]
        a, b = split(gaps, 3)
        answers = [repeated(a, 8), b]
    elif u in (96, 0, 64):
        answers = [[0] if v == X else [3 - g for g in gaps] for v in children]
    else:
        assert u in (7, 134, 1) and set(gaps) == {3}
        answers = [[0], [0]]
    assert all(x in (0, 1) for word in answers for x in word)
    programs = [
        None if v == X else compile_arm(v, u, word)
        for v, word in zip(children, answers, strict=True)
    ]
    calls = turns(u, p, answers, programs, len(indices))
    assert len(calls) == len(returns)
    align = -1 - start
    calls = calls[align:] + calls[:align]
    assert returns == [int(path[-1] == (u, p)) for path in calls]
    return calls


def turns(u, p, answers, programs, n):
    calls = []
    for i in range(n):
        path = []
        for j, (bits, prog) in enumerate(zip(answers, programs, strict=True)):
            path.append((u, (p + 1 + j) % 3))
            if prog is not None:
                path.extend(prog[i % len(prog)])
            if not bits[i % len(bits)]:
                calls.append(path)
                path = []
        calls.append(path + [(u, p)])
    return calls


def predict(gaps):
    assert len(gaps) == 141
    x, y = split(gaps, 8)
    assert (sum(x), sum(y)) == (55, 3)
    px = compile_arm(96, 33, x)
    py = compile_arm(0, 33, y)
    calls = turns(33, D[33].index(38), [y, x], [py, px], lcm(len(x), len(y)))
    assert len(calls) == 2521
    return calls, {0: F(sum(y), len(y)), 96: F(sum(x), len(x))}


def verify(words, peers, purchases):
    w = words[38]
    c = [j // 2 for j, k in enumerate(w) if k == 3 + peers[38].index(33)]
    gaps = [(b - a) // 3 for a, b in pairwise(c)]
    calls, r = predict(gaps[K : K + 141])
    # A first short sample from the other arm at 38.
    assert w[2 * c[K] + 2 : 2 * c[K] + 20].count(3 + peers[38].index(37)) == 1
    r[37] = F(1, 3)
    # One local purchased suffix at 38 only.
    suffix = bytes.fromhex(purchases[0][2][0])
    r[35] = F(suffix.count(3 + peers[38].index(35)), suffix.count(D[38].index(35)))
    assert r == {37: F(1, 3), 35: F(144, 329), 96: F(55, 141), 0: F(3, 8)}
    # All remaining code independently scores the prediction with descendant books.
    at = Counter()

    def next_path():
        source, u, path = 38, 33, []
        while u not in (38, X):
            sender, door = words[u][at[u] : at[u] + 2]
            assert sender == 3 + peers[u].index(source)
            at[u] += 2
            path.append((u, door))
            source, u = u, D[u][door]
        return path

    first = w[: 2 * c[K]].count(D[38].index(33))
    for _ in range(first):
        next_path()
    scores = Counter()
    fresh = sum(gaps[K : K + 141])
    stop = sum(gaps[K : K + 10152])
    for i in range(stop):
        path = next_path()
        assert path == calls[i % len(calls)]
        if i >= fresh:
            scores["calls"] += 1
            scores["issues"] += len(path)
            scores["replies"] += path.count((33, 1))
            scores["from1"] += path.count((1, 2))
    assert scores == {"issues": 66136, "calls": 22374, "replies": 10011, "from1": 213}
    print("Received gaps", gaps[K : K + 8], "rates", r, "held out", scores)
    return r


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for words, peers, _, purchases in helper["captures"]():
        verify(words, peers, purchases)
