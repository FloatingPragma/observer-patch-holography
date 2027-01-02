"""Minimum unobserved free revolutions at 4720. See MISSED_TURNS.md."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "relative_gain.py"))
C = R["C"]
# Rows for e0, e1,...,e5, 2e6,3e6, e7,e8,e9 and 4e10+e11
# after removing terms involving earlier e's. Gaps numbered from one.
SAMPLE = [
    (4501, 1),
    (4509, 3),
    (2474, 1),
    (4085, 4),
    (3894, 4),
    (148, 2),
    (4728, 3),
    (3142, 5),
    (4949, 3),
    (5401, 6),
    (5403, 6),
    (5162, 3),
]

# Thousandths of gain. None denotes an unbounded right endpoint.
# Multipliers on E,I,J,H,e0,e9,-P,Y,e1 (last two with their signs).
CERT = [
    (0, 1118, (12, 0, 2, 0, 42, 1109, 29, 81, 0)),
    (1118, 1121, (22, 0, 19, 0, 97, 1807, 48, 132, 0)),
    (1121, None, (4, 25, 9, 0, 65, 201, 7, 18, 0)),
    (0, 1121, (5, 0, 0, 0, 4, 414, 0, -90, -149)),
    (1121, None, (0, 10, 0, 0, 16, 14, 0, 0, -35)),
    (0, 1121, (1, 0, 0, 0, 0, 58, 1, -6, 6)),
    (1121, None, (1, 1, 0, 3, 0, 0, 1, 0, 26)),
]


def crossings(paths, db):
    def edges(h, j):
        p = paths[h]
        stops = [i for i, u in enumerate(p) if u == C["B"]]
        word = [db[t] for t in p[stops[j - 1] : stops[j] + 1]]
        assert word[0] == word[-1] == 0
        out = [0] * 100
        inc = [0] * 100
        for u, v in zip(word, word[1:]):
            assert abs(v - u) == 1
            (out if v > u else inc)[min(u, v)] += 1
        assert out == inc and out[0] == 1
        return out

    for pair, i, t in zip(
        SAMPLE,
        (0, 1, 2, 3, 4, 5, 6, 6, 7, 8, 9, 10),
        (1, 1, 1, 1, 1, 1, 2, 3, 1, 1, 1, 4),
        strict=True,
    ):
        row = edges(*pair)
        assert row[i] == t and row[i + 1 :] == ([1] if i == 10 else []) + [0] * (
            99 - i - (i == 10)
        )
    for h, j, total in [
        (3142, 4, 10),
        (3142, 5, 25),
        (5873, 3, 21),
        (5873, 4, 18),
        (5873, 5, 11),
    ]:
        x = edges(h, j)
        assert sum(x[1:7]) == total and not any(x[7:])


def bounds(rows):
    # All gains in each of the three integer cases.
    for group, ys, es in [(CERT[:3], 1, 0), (CERT[3:5], -1, -1), (CERT[5:], -1, 1)]:
        assert group[0][0] == 0 and group[-1][1] is None
        assert all(a[1] == b[0] for a, b in zip(group, group[1:]))
        for lo, hi, c in group:
            assert hi is None or hi > lo
            assert c[7] * ys >= 0 and c[8] * es >= 0 and (es or c[8] == 0)
    for k in range(101):

        def f(j):
            return int(k >= j) + int(k > j)

        p = R["gaps"](rows, 3142, k)[0]
        E, extra, J, H = [
            R["contributions"](rows, t, k)
            for t in (R["E"], R["EXTRA"], (5166, 7, 2, 7, 3), R["H"])
        ]
        assert 52 * sum(E) + 119 * f(0) + 3805 * f(9) <= 67 * p
        for lo, hi, t in CERT:
            for s in (lo, hi):
                n, d = (s, 1000) if s is not None else (1, 0)
                vector = [n * a + d * b for a, b in (E, extra, J, H)]
                vector.extend(d * v for v in [f(0), f(9), -p, 4 * f(10) + f(11), f(1)])
                assert sum(a * b for a, b in zip(t, vector, strict=True)) <= 0
            assert min(t[:7]) >= 0
            for first in (1, 2):
                y, e = t[-2:]
                assert (
                    t[4] * (first + 3)
                    + 3 * t[5]
                    - t[6] * (first + 153)
                    + y * (12 if y > 0 else 9)
                    + e * (6 if e > 0 else 3)
                    > 0
                )
    assert 119 * 4 + 3805 * 3 > 177 * 67


def fits(rows):
    for n, d, w, p in [
        (111, 100, {0: 262, 10: 122, 11: 54, 12: 32, 16: 185}, 157),
        (1, 1, {0: 14, 10: 7, 16: 3, 21: 11}, 178),
        (1, 1, {0: 2, 21: 3}, 214),
    ]:
        width = min(
            C["window"](
                a, b, {i: n * z for i, z in w.items()}, {i: d * z for i, z in w.items()}
            )
            for a, b in rows.values()
        )
        assert width > 0
        for h, (a, b) in rows.items():
            for station in [a, b] if p == 214 else [b]:
                dates = [
                    Q(sum(q[i] * z for i, z in w.items()), w[0])
                    for q in station.values()
                ]
                assert all((y - x) % 3 == 1 for x, y in zip(dates, dates[1:]))
                if station is b and h in (3142, 5873):
                    assert (dates[3] - dates[2], dates[5] - dates[3]) == (
                        (p, 113) if h == 3142 else (67, 95)
                    )
        print("Gain", Q(n, d), "P on 3142", p, "least width", Q(width, d * w[0]))


def scans(rows):
    assert min(C["window"](a, b, {21: 1}, {21: 1}) for a, b in rows.values()) == 12
    for pair in rows.values():
        for site in pair:
            vals = list(site.values())
            for x, y in zip(vals, vals[1:]):
                assert y[0] - x[0] == 1 and (y[21] - x[21]) % 2 == 0
    # All three exhibited P,Q pairs. Find the first deterministic discrepancy.
    for p, q, step in ((157, 113, 1), (178, 113, 5), (214, 113, 2)):
        diff = 2 * p - q
        assert diff % 3 == 0 and diff >= 105
        for j in range(1, step + 1):
            after = Q(2 * p, 3**j) + q * (1 - Q(1, 3**j))
            assert after.denominator == 1
            assert ((after - q) % 3 == 0) == (j < step)
        print("P", p, "Q", q, "first sector change at setting", step)


def check():
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520
    _, links, _, _ = C["N"]["read"]()
    da, db = [C["distances"](links, u) for u in (C["A"], C["B"])]
    assert max(max(da.values()), max(db.values())) == 100
    rows = {
        h: (C["readings"](p, C["A"], da), C["readings"](p, C["B"], db))
        for h, p in paths.items()
    }
    R["exclude"](rows)
    crossings(paths, db)
    bounds(rows)
    fits(rows)
    scans(rows)
    R["phase"]()

    # Return with equal energy populations and minimum harmonic gaps 1,1,2.
    def return_bound(x):
        return (3 + 4 / (1 + x * x) + 2 / (1 + 4 * x * x)) / 9

    assert return_bound(Q(1)) == Q(3, 5)
    assert return_bound(Q(1, 157)) > Q(9999, 10000)
    # 2 pi * 157/3 > 324 since pi > 3.1
    assert return_bound(Q(324)) - Q(1, 3) < Q(5, 10**6)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
