"""Five measured work contrasts and triple contacts forecast the sixth at 33."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "masks.py"))
BITS = M["BITS"]
BUYERS = M["BUYERS"]
FIVE = ((0, 1), (0, 2), (0, 3), (1, 2), (2, 3))
SIXTH = (1, 3)
assert BUYERS == (33, 96, 38, 0, 64)


def evidence():
    raw = decompress((HERE / "masks.gz").read_bytes())
    assert sha256(raw).hexdigest() == M["DIGEST"]
    both = []
    for (books, peers, first, _), orders in zip(
        M["SRC"]["captures"](), json.loads(raw), strict=True
    ):
        cases = M["trials"](books, peers, first, orders)
        reduced = M["actual"](books, peers)
        surveys = {}
        for k in range(8):
            inputs, outputs = [], []
            for vec, got, turns in cases:
                row = dict(zip(BUYERS, vec, strict=True))
                for bit, leaf, parent in zip(
                    BITS, M["LEAVES"], M["PARENTS"], strict=True
                ):
                    if k & bit:
                        row[parent] += got[leaf, parent]
                inputs.append(list(row.values()))
                outputs.append(turns)
            u = column(inputs, [out[0] for out in outputs])
            assert tuple(v / u[0] for v in u[1:4]) == M["rates"](k)
            counts = M["panel"](reduced, k)
            mass = sum(counts.values())
            table = {a: F(n, mass) for a, n in counts.items()}
            surveys[k] = inputs, outputs, table
        both.append(surveys)
    assert len(both) == 2 and both[0] == both[1]
    return both[0]


def column(inputs, rhs):
    rows = [row + [v] for row, v in zip(inputs, rhs, strict=True)]
    return [x for (x,) in M["WORK"]["solve"](rows, 5)]


def contrast(survey, pair):
    inputs, outputs, _ = survey
    i, j = pair
    col = column(inputs, [out[i] - out[j] for out in outputs])
    return col[i] - col[j]


def weights(r):
    t = tuple(
        (a - x) / (a - b)
        for x, a, b in zip(r, M["rates"](0), M["rates"](7), strict=True)
    )
    assert all(0 < y < 1 for y in t)
    return {
        k: prod(y if k & bit else 1 - y for y, bit in zip(t, BITS, strict=True))
        * (3 - sum(M["rates"](k)))
        / (3 - sum(r))
        for k in range(8)
    }


def root(v):
    assert v > 0
    s = F(isqrt(v.numerator), isqrt(v.denominator))
    assert s * s == v
    return s


def forecast(surveys, wt):
    assert min(wt.values()) > 0 and sum(wt.values()) == 1
    table = {a: sum(w * surveys[k][2][a] for k, w in wt.items()) for a in surveys[0][2]}
    assert len(table) == 12 and sum(table.values()) == 1
    for (j, m), n in table.items():
        assert n > 0 and not j & m
        assert all(table.get((i, m), 0) == (0 if i & m else n) for i in BITS)
    # Coefficients of ln 3, ln 2, ln 1 in H(J|Y). The last is the triple frequency.
    masses = tuple(
        sum(n for (_, m), n in table.items() if m.bit_count() == i) for i in range(3)
    )
    v = masses[-1]
    b, a, c, d, e = [
        sum(w * contrast(surveys[k], pair) for k, w in wt.items()) for pair in FIVE
    ]
    t = b + a + c
    x, y = (b + a - d) / 2, (a + c - e) / 2
    assert min(b, a, c, a * b - x * x, a * c - y * y, v) > 0
    delta = root((a * b - x * x) * (a * c - y * y) - a * v)
    options = {}
    for z in ((x * y + delta) / a, (x * y - delta) / a):
        assert a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x == v
        assert b * c > z * z
        q = a * b + a * c + b * c - x * x - y * y - z * z
        options[b + c - 2 * z] = (q, z)
    assert len(options) == 2 and min(options) > 0
    return (masses, t), options


def circle(u):
    x = M["odds"](M["REF"])
    m = sum(x) / 3
    y = tuple(
        m
        + ((1 - 3 * u * u) * (v - m) - 2 * u * (x[(i + 1) % 3] - x[i - 1]))
        / (1 + 3 * u * u)
        for i, v in enumerate(x)
    )
    assert sum(x) == sum(y) and sum(v * v for v in x) == sum(v * v for v in y)
    return tuple(v / (1 + v) for v in y)


def check():
    surveys = evidence()
    singles = [{k: F(1)} for k in range(8)]
    predicted = {}
    # No contact-pair minor or missing work value enters the root test.
    for k in (0, 1, 4, 5):
        h = k + 2
        mid = {k: F(1, 2), h: F(1, 2)}
        p, r, s = [forecast(surveys, w)[1] for w in (singles[k], singles[h], mid)]
        assert min(s) == (min(p) + min(r)) / 2
        assert max(s) > (max(p) + max(r)) / 2
        fits = [(a, b) for a, b in product(p, r) if (a + b) / 2 in s]
        assert fits == [(min(p), min(r))]
        predicted[k], predicted[h] = fits[0]
        print(
            "Masks",
            k,
            h,
            "unique squared work contrasts",
            *fits[0],
            "midpoint gap on rival",
            max(s) - (max(p) + max(r)) / 2,
        )
    assert len(predicted) == 8

    # A second, independent implication assuming equal ellipsoid area.
    x, b, c = M["odds"](M["REF"])
    S = 1 + x + c
    P = (1 + x) * (1 + c)
    A = P + b * S
    D = P + (1 + S) * (1 + b)
    N = P * (P - b) + b * b * (P - (S + 1) * (S - b))
    derivative = 4 * N / (D * (A + b) ** 3)
    assert derivative == F(1220624921, 88057602380) and 2 * (x - c) > 0
    # Uniform lower bound for the numerator on the box of measured rates.
    for k in range(8):
        left, j, h = M["odds"](M["rates"](k))
        assert 1 + left + h < F(9, 4) and (1 + left) * (1 + h) >= F(27, 11)
        assert F(3, 5) < j < F(5, 6) and h < left
    floor = F(27, 11)
    bracket = floor - F(13, 4) * (F(9, 4) - F(3, 5))
    assert bracket < 0 and floor * (floor - F(5, 6)) + F(5, 6) ** 2 * bracket > 0
    panels = [weights(circle(u)) for u in (F(0), F(1, 200))]
    (info, p), (other, r) = [forecast(surveys, wt) for wt in panels]
    assert info == other
    (m0, m1, v), t = info
    assert (m0, m1, v, t) == (F(141, 385), F(2579, 5390), F(837, 5390), F(9643, 5390))
    assert v * t < F(1, 3) and v * v < F(1, 27)
    assert all(0 < q < 1 for q, z in (*p.values(), *r.values()))
    gaps = {(a, b): abs(p[a][0] - r[b][0]) for a, b in product(p, r)}
    fits = [k for k, gap in gaps.items() if gap == 0]
    assert fits == [(min(p), min(r))]
    gap = min(d for d in gaps.values() if d)
    assert gap > F(9, 10**6)
    assert min(r) < min(p) and max(r) > max(p)
    assert r == {
        F(81220266, 107808085): (F(509, 539), F(18432269, 86246468)),
        F(9586194119032661, 7069356264757710): (
            F(52043054437969480321339, 52978584780611723472624),
            -F(123862271847851, 1413871252951542),
        ),
    }
    assert p == {
        F(2031, 2695): (F(509, 539), F(47, 220)),
        F(49494, 36505): (F(5343146, 5439245), -F(2867, 32780)),
    }
    print(
        "Conditional entropy masses",
        m0,
        m1,
        v,
        "trace",
        t,
        "minimum nonzero Q gap",
        gap,
    )
    for wt, opts in zip(panels, (p, r), strict=True):
        for d, (q, z) in opts.items():
            print("Squared contrast", d, "Q", q, "cross", z)
        assert sum(w * predicted[k] for k, w in wt.items()) == min(opts)

    # Retrospective readback from the same signed offers.
    measured = {k: contrast(surveys[k], SIXTH) for k in range(8)}
    assert measured == predicted
    for k, survey in surveys.items():
        B, C, E, a, b = (contrast(survey, pair) for pair in FIVE)
        p, q = (B + C - a) / 2, (C + E - b) / 2
        z = (B + E - measured[k]) / 2
        assert z == 1 - B - p == 1 - E - q and p + C + q == 1
    print("Both receipt priorities. All eight held contrasts agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
