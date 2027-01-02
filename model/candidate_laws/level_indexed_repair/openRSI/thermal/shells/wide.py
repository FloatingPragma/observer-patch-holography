"""Two unfunded observers and a release comparison across grants. See WIDE.md."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "tangent.py"))
C = T["C"]
W, D = C["W"], C["D"]
DIGEST = "08b772ded68cca16acc7edaef053054be8a5b01d50d4520e4c173079dc0bbf3d"
FORECAST = {
    0: (72, 552),
    260: (192, 432),
    520: (312, 312),
    780: (432, 192),
    1040: (552, 72),
}


def local(laps, rev):
    # Read just the two local signed records. No grants, clocks or endpoint books.
    predictions = []
    fractions = []
    for u, v in ((3, 8), (10, 23)):
        j = list(D).index(u)
        code = 3 + W["SLOTS"][rev, u].index(v)
        book = b"".join(bytes.fromhex(words[j]) for words, _ in laps)
        predictions.append(book.count(code))
        issues = sum(book.count(k) for k in range(3))
        fractions.append(F(2 * issues - len(book), issues))
    return tuple(predictions), tuple(fractions)


def replay(laps, rev, y, start):
    assert len(laps) == 104 and start == [121, 122]
    opening = (start, [[0, 0]] * 8, C["HAND"], 1, [i % 2 for i in D])
    for t, (words, raw) in enumerate(laps):
        run = W["Replay"](opening, rev, 8, y, 23, 1040 - y).finish()
        assert run.report()[0] == words and tuple(run.hand.values()) == C["HAND"]
        assert run.local() == W["F"]["clip"](raw, opening[0])
        if t:
            assert raw == run.raw
        assert tuple(map(len, raw)) == FORECAST[y]
        assert local([(words, raw)], rev) == (FORECAST[y], (0, 0))
        counts = [a + len(b) for a, b in zip(opening[0], raw, strict=True)]
        opening = (
            counts,
            run.known.values(),
            run.hand.values(),
            run.lane,
            run.sides.values(),
        )


def records():
    new = T["READ"](HERE / "wide.json.gz", DIGEST)
    old = T["READ"](HERE / "tangent.json.gz", T["DIGEST"])
    assert len(new) == len(old) == 2 and {row[0][0] for row in new} == {False, True}
    for (key, *rows), (other, *prev) in zip(new, old, strict=True):
        rev = key[0]
        assert key == other == [rev, 0, 0, 0, 113, 118]
        prior = {}
        for x, (grant, _, *laps) in zip(T["GRANTS"], prev, strict=True):
            predicted, _ = local(laps, rev)
            assert all(single(laps, rev, u) == (predicted, False) for u in (3, 10))
            assert len(laps) == 104 and grant == [3, x, 10, 1040 - x]
            assert predicted == (9984 + 12 * x, 22464 - 12 * x)
            assert predicted == tuple(
                sum(len(raw[i]) for _, raw in laps) for i in (0, 1)
            )
            prior[x] = predicted
        for y, (grant, start, *laps) in zip(FORECAST, rows, strict=True):
            predicted, f = local(laps, rev)
            assert all(single(laps, rev, u) == (predicted, True) for u in (3, 10))
            assert f == (0, 0) and grant == [8, y, 23, 1040 - y]
            assert predicted == tuple(104 * k for k in FORECAST[y])
            if 0 < y < 1040:
                assert predicted == tuple(2 * k for k in prior[2 * y - 520])
            replay(laps, rev, y, start)
        print("Reversed priority", rev, "five blocks and three matches")


def single(laps, rev, u):
    v, other = (8, 10) if u == 3 else (23, 3)
    j = list(D).index(u)
    book = b"".join(bytes.fromhex(w[j]) for w, _ in laps)
    left, shared = (book.count(3 + W["SLOTS"][rev, u].index(i)) for i in (v, other))
    paid = len(book) - left - shared
    assert paid % 3 == 0
    grant = paid - left - shared
    z = 3 * shared - paid // 3
    witness = 314 * left - 24 * z - 63 * grant
    assert witness >= 0
    # Valid when only 3 and 10, or only 8 and 23, receive grants.
    right = z if witness else F(9, 4) * left - F(3, 8) * grant
    assert right.denominator == 1
    return ((left, int(right)) if u == 3 else (int(right), left)), bool(witness)


def grants():
    # Invert the full-turn balances for either endpoint. Direct substitution
    # checks the weights of each independent issue in the two identities.
    coeff = dict(zip(D, (23, 69, 27, 12, 9, 12, 27, 3), strict=True))
    mirror = {19: 40, 40: 19, 8: 23, 23: 8, 21: 38, 38: 21, 3: 10, 10: 3}
    for u in D:
        assert 3 * coeff[u] - sum(coeff.get(v, 0) for v in D[u]) == 130 * (u == 8)
        assert sorted(mirror.get(v, 0) for v in D[u]) == sorted(D[mirror[u]])
        z = coeff[mirror[u]] + 130 * (u == 10)
        w = 314 * coeff[u] - 24 * z - 130 * 63 * (u == 3)
        assert w == 130 * {19: 55, 8: 165, 21: 63, 38: 24, 23: 9, 40: 3}.get(u, 0)
        if u in (3, 10):
            assert 8 * coeff[mirror[u]] == 18 * coeff[u] - 3 * 130 * (u == 3)
    for x in range(1041):
        a, b = C["predict"](x)[0][19], C["predict"](x)[0][40]
        assert F(4, 9) <= F(a, b) <= F(9, 4)
        assert min(F(a, b), F(b, a)) * F(23, 3) >= F(92, 27) > 3


def cross(a, b, c, d):
    return (c - a) * (d - b) / ((d - a) * (c - b))


def compare():
    ratios = [F(a, b) for a, b in FORECAST.values()]
    assert ratios == [F(3, 23), F(4, 9), F(1), F(9, 4), F(23, 3)]
    lo, hi = ratios[1], ratios[3]
    assert [(r - lo) / (hi - lo) for r in ratios] == [F(-4, 23), 0, F(4, 13), 1, 4]
    assert F(1, ratios[0]) == F(23, 3)
    # Control with r_H=1, r_K=2, lambda=0. The squared redshift is 2q-1.
    q = [r / ratios[0] for r in ratios if r != 1]
    j = [(x - 1) / (2 * x - 1) for x in q]
    assert cross(*q) == cross(*j) == F(9, 8)
    assert all(
        (1 - y) / (1 - 2 * y) == x and 0 <= y < F(1, 2)
        for x, y in zip(q, j, strict=True)
    )
    # Radar readings A=(q-1)/sqrt(2q-1) by outward rational intervals.
    scale = 10**10
    brackets = []
    for x in q:
        low = isqrt(int(scale**2 * (x - 1) ** 2 / (2 * x - 1)))
        brackets.append((F(low, scale), F(low + 1, scale)))

    def diff(i, k):
        a, b = brackets[i]
        c, d = brackets[k]
        assert a > d
        return a - d, b - c

    for i in (0, 1):
        bound = diff(2, 0)[i] * diff(3, 1)[i] / (diff(3, 0)[1 - i] * diff(2, 1)[1 - i])
        assert F(12623, 10000) < bound < F(12624, 10000)
    print(
        "Cross ratio 9/8 for the fractional release, radar control in (1.2623,1.2624)"
    )


def check():
    grants()
    compare()
    records()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
