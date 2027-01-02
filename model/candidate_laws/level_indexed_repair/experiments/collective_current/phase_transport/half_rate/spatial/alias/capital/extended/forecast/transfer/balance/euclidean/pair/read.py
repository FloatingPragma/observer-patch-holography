"""Two adjacent currents at one reader, reflection tests and later free receipts."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

ONE = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
Q = ONE["L"]["T"]["Q"]
# The two signed loops traverse the common edge in opposite directions.
LOOPS = {
    202: (
        (65180, 65183, 65176, 65155, 65158, 65157),
        (65180, 65171, 65174, 65173, 65178, 65183),
    ),
    5: ((2034, 2039, 2036, 2043, 2046, 2045), (2034, 1941, 1942, 1937, 2032, 2039)),
}
LAST = {5: 17, 202: 31}


def oriented(loop):
    edges = Counter(pairwise(loop + (loop[0],)))
    edges.subtract((y, x) for x, y in pairwise(loop + (loop[0],)))
    return edges


def panel(raw, n, scan):
    _, readers, rings, chart, _ = Q["LAB"]["layout"](n)
    a, b = LOOPS[n]
    u = readers[1][0]
    assert a[0] == b[0] == u and a[1] == b[-1]
    exterior = b[:-1] + a[1:]
    joined = oriented(a)
    joined.update(oriented(b))
    assert len(set(exterior)) == 10 and joined == oriented(exterior)
    cases = {}
    for key, record in raw[f"{n}/{scan}"].items():
        books, _ = Q["validate_release"](chart, rings, key, record)
        # Require U's following issue to separate the last group. Keep every
        # other book available. The past reader stops at U's selected receipt.
        entries = books[u]
        ends = [
            i
            for i in range(1, len(entries))
            if entries[i] % 8 < 3 <= entries[i - 1] % 8
        ]
        books[u] = entries[: ends[34]]
        x, y = (ONE["series"](chart, loop, books) for loop in (a, b))
        cases[key] = list(zip(x, y, strict=True))
        assert len(x) == 35
    assert len(cases) == 64
    return cases


def squares(p):
    a, b = p
    return (a + b) ** 2, (a - b) ** 2


def origins(cases):
    # Rows begin at U's intake 4, 5, 6 or 7. Do not wrap the measured data.
    return [r[i:] for r in cases.values() for i in range(3, 7)]


def gram(rows, i, j, convert):
    return tuple(
        tuple(
            F(sum(convert(r[i])[a] * convert(r[j])[b] for r in rows), len(rows))
            for b in range(2)
        )
        for a in range(2)
    )


def centre(p):
    s, d = squares(p)
    return 8 * s - 7, 8 * d - 49


def lag_bound(rows):
    # For every function of the instantaneous signed pair the lag-one
    # product is the quadratic form of the symmetrized one-step kernel.
    states = sorted(set(r[0] for r in rows))
    w = Counter((r[0], r[1]) for r in rows)
    pop = Counter(r[0] for r in rows)
    assert len(states) == 11 and pop == Counter(r[1] for r in rows)
    k = [[F(4 * (w[x, y] + w[y, x]), pop[x]) for y in states] for x in states]
    assert all(sum(row) == 8 and all(t.denominator == 1 for t in row) for row in k)
    # First eleven power traces fix the characteristic polynomial by Newton's identities.
    power = [[int(i == j) for j in range(11)] for i in range(11)]
    cols = list(zip(*k, strict=True))
    for j in range(1, 12):
        power = [
            [sum(x * y for x, y in zip(row, col, strict=True)) for col in cols]
            for row in power
        ]
        target = 0 if j % 2 else 2 * sum(v ** (j // 2) for v in (64, 32, 8, 4))
        assert sum(power[i][i] for i in range(11)) == target


def survivor(rows):
    # A self-adjoint transfer with C0=C4=C8 can only represent f if
    # f repeats at lag two. Join all squared pairs two marks apart.
    groups = [{squares(r[0])} for r in rows]
    for r in rows:
        pair = {squares(r[0]), squares(r[2])}
        keep = [g for g in groups if g.isdisjoint(pair)]
        groups = keep + [pair.union(*(g for g in groups if not g.isdisjoint(pair)))]
    assert sorted(groups, key=len) == [
        {(0, 0), (1, 1)},
        {(0, 4), (0, 16), (1, 9), (4, 4)},
    ]

    # The sole nonconstant class, up to offset and scale.
    def low(x):
        return int(squares(x)[1] <= 1)

    assert sum(low(r[0]) for r in rows) == 64
    for k in range(4):
        assert sum((4 * low(r[0]) - 1) * (4 * low(r[k]) - 1) for r in rows) == len(
            rows
        ) * (1 + 2 * (-1) ** k)
    return low


def test(cases, n):
    stop = LAST[n]
    rows = origins(cases)
    assert len(rows) == 256
    assert sum(t[1] in "fo" for t in cases) == 32
    assert sum(r[2] != r[6] for r in cases.values()) == 32
    # The raw process is not stationary under a one-mark shift.
    assert [sum(squares(r[j])[0] for r in cases.values()) for j in (3, 4)] == [48, 64]
    assert [sum(squares(r[j])[1] for r in cases.values()) for j in (3, 4)] == [272, 512]
    # Fit at lags 0-3 only, through intake 10. Check the translated moments.
    signed = [gram(rows, 0, k, lambda x: x) for k in range(4)]
    paired = [gram(rows, 0, k, centre) for k in range(4)]
    assert paired == [
        ((55, -15), (-15, 1159)),
        ((9, 19), (-5, -127)),
        ((-21, 61), (61, 619)),
        ((9, -5), (19, -127)),
    ]
    for k in range(4):
        assert tuple(map(sum, zip(*(centre(r[k]) for r in rows)))) == (0, 0)
        assert tuple(map(sum, zip(*(r[k] for r in rows)))) == (0, 0)
        for i in range(4 - k):
            assert gram(rows, i, i + k, lambda x: x) == signed[k]
            assert gram(rows, i, i + k, centre) == paired[k]
    for a in range(2):
        c = [m[a][a] for m in signed]
        assert 4 * c[0] + 6 * c[1] + 4 * c[2] + 2 * c[3] == 0
    # The squared readings fail the two different reflection tests.
    assert paired[0][0][0] * paired[2][0][0] < paired[1][0][0] ** 2
    assert paired[1][1][1] < 0
    reverse = [r[3::-1] for r in rows]
    for k in range(4):
        assert gram(reverse, 0, k, centre) == tuple(zip(*paired[k]))
    # Four real-time spectral contributions, including the antisymmetric sine.
    for weights in ((1, 1, 1, 1), (1, -1, 1, -1), (1, 0, -1, 0)):
        x, y, z = (
            sum(w * m[a][b] for w, m in zip(weights, paired))
            for a, b in ((0, 0), (1, 1), (0, 1))
        )
        imag = paired[1][0][1] - paired[3][0][1] if weights[1] == 0 else 0
        assert min(x, y) >= 0 and x * y >= z * z + imag * imag
    lag_bound(rows)

    # Compare the actual later marks, without cycling or fitting their values.
    miss = Counter(
        next(j + 1 for j in range(7, len(line)) if line[j] != line[j - 4])
        for line in cases.values()
    )
    assert miss == {stop + 1: 32, stop + 2: 32}
    assert all(r[j] == r[j % 4] for r in rows for j in range(stop - 6))
    for j in range(4, stop - 6):
        assert gram(rows, 0, j, centre) == paired[j % 4]
    # Full translated distributions, for every allowed window length.
    for length in range(1, stop - 5):
        expected = Counter(tuple(r[:length]) for r in rows)
        for off in range(stop - 5 - length):
            assert Counter(tuple(r[off : off + length]) for r in rows) == expected
    # The first excluded lag changes even the individual means.
    assert tuple(map(sum, zip(*(squares(r[stop - 6]) for r in rows)))) == (276, 1532)

    # Two consecutive readings retain a nonconstant but time-independent label.
    low = survivor(rows)
    for j in range(3, stop - 1):
        assert all(
            low(r[j]) + low(r[j + 1]) == int(t[1] in "fo") for t, r in cases.items()
        )
    assert (
        sum(
            low(r[stop - 1]) + low(r[stop]) != int(t[1] in "fo")
            for t, r in cases.items()
        )
        == 14
    )
    display = [[tuple(map(int, line)) for line in m] for m in paired]
    print(n, "first misses", miss, "64 times centred products", display)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = Q["load"]()
    for n in (5, 202):
        both = [panel(archive, n, i) for i in range(2)]
        assert both[0] == both[1]
        test(both[0], n)
