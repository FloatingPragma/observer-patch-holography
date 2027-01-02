"""How far must the relative rate move if 40 keeps the same receipt dates?"""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
F = P["B"]["F"]
DIGEST = "2be4536a8cd9b288ee3351a9095561adb0c37a3249ec0f25b4e6049087c730da"
PANELS = ((40, 120), (80, 240), (160, 480), (40, 40))
# Receipt ordinals at 40 selected on the reduced replay.
INTERVALS = {
    40: (1, 10, 16, 28),
    80: (1, 22, 28, 49),
    160: (4, 37, 52, 112),
}


def read(trial, rev):
    (donor, x, b, y), start, (words, raw) = trial
    assert b == 10 and start == [121, 122]
    assert (
        words
        == F["H"]["regenerate"](False, rev, 1, [x, y, x if donor == 21 else 0, 0, -1])[
            1
        ]
    )
    F["audit"](words, rev, F["clip"](raw, start))
    w = P["B"]["P"]["decode"](words, rev)
    edges, order = P["graph"](w)
    n = len(w[10])
    lo, hi = {}, dict.fromkeys(order, n + 1)
    for e in order:
        lo[e] = e[1] if e[0] == 10 else max((lo[p] for p in edges[e]), default=0)
    for e in order[::-1]:
        if e[0] == 10:
            hi[e] = e[1]
        for p in edges[e]:
            hi[p] = min(hi[e], hi[p])
    cuts = [(lo[40, i], hi[40, i]) for i, v in enumerate(w[40], 1) if v > 0]
    assert len(cuts) == len(raw[1]) and all(low < high for low, high in cuts)
    # Compare the two distinct collector doors and the untrimmed first marks.
    return (start, words[list(w).index(40)], raw[1]), (n, cuts)


def spans(a, b, x):
    n, A = a
    m, B = b
    i, j, k, r = (v - 1 for v in INTERVALS[x])
    d, e = A[i][1], B[i][0]
    c, f = A[k][0], B[k][1]
    assert 0 < d < A[j][0] <= n and 0 < e < B[j][1] <= m
    assert 0 < c < A[r][1] <= n and 0 < f < B[r][0] <= m
    lower = Q(A[j][0] - d, B[j][1] - e)
    upper = Q(A[r][1] - c, B[r][0] - f)
    assert lower > upper > 0
    # At the limit, match the two early and two late bracketing pairs.
    h = d - lower * e
    g = c - upper * f
    switch = (g - h) / (lower - upper)
    assert B[j][1] <= switch <= f and A[j][0] <= h + lower * switch <= c
    print(
        x,
        "early",
        d,
        A[j][0],
        e,
        B[j][1],
        "late",
        c,
        A[r][1],
        f,
        B[r][0],
        "squared bound",
        lower / upper,
    )
    return lower, upper, h, g


def fit(arms, rule, strict):
    # Intersect all intervals for a receipt, keeping missing endpoints open.
    lower, upper, h, g = rule
    for _, cuts in arms:
        assert all(u <= v and a <= b for (u, a), (v, b) in zip(cuts, cuts[1:]))
    assert len({len(c) for _, c in arms}) == 1
    for i in range(len(arms[0][1])):
        left, right = [], []
        for j, (n, cuts) in enumerate(arms):

            def date(t):
                return t if j % 2 == 0 else min(h + lower * t, g + upper * t)

            low, r = cuts[i]
            if low:
                left.append(date(low))
            if r <= n:
                right.append(date(r))
        if left and right:
            assert max(left) <= min(right)
            if strict:
                assert max(left) < min(right)


def check():
    data = F["R"]["read"](HERE / "drift.json.gz", DIGEST)
    assert [k for k, *_ in data] == [[p, 0, 0, 1, 113, 118] for p in (False, True)]
    pairs = {}
    for key, *rows in data:
        assert [q[0] for q in rows] == [
            [a, x, 10, y] for x, y in PANELS for a in (3, 21)
        ]
        for trial in rows:
            _, x, _, y = trial[0]
            pairs.setdefault((x, y), []).append(read(trial, key[0]))
    for (x, y), samples in pairs.items():
        assert all(s == samples[0][0] for s, _ in samples)
        assert len(samples[0][0][2]) == {120: 29, 240: 57, 480: 114, 40: 12}[y]
        arms = [a for _, a in samples]
        if x == y:
            fit(arms, (Q(4, 3), Q(4, 3), 1, 1), True)
            print("balanced steady control passes")
            continue
        for idx in (0, 2):
            rule = spans(*arms[idx : idx + 2], x)
            fit(arms[idx : idx + 2], rule, False)
            if idx:
                # Same 40 record even across priorities. The stronger pair
                # alone gives a witness for the joint problem.
                fit(arms, rule, False)
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
