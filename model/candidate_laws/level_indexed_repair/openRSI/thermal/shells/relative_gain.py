"""Common spatial shape with arbitrary fixed relative gain. See RELATIVE_GAIN.md."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "common_rates.py"))
A, B = C["A"], C["B"]
E = (4716, 3, 4, 3, 5)
G = (5632, 7, 5, 7, 6)
H = (5632, 7, 2, 7, 3)
EXTRA = (5636, 6, 1, 6, 2)


def contributions(rows, key, k):
    h, i, s, j, t = key
    a, b = rows[h]
    x, y = list(a), list(b)
    assert x[i - 1] < y[j - 1] and x[s - 1] > y[t - 1]
    return a[x[s - 1]][k] - a[x[i - 1]][k], b[y[j - 1]][k] - b[y[t - 1]][k]


def gaps(rows, h, k):
    b = list(rows[h][1].values())
    return b[3][k] - b[2][k], b[5][k] - b[3][k]


def exclude(rows):
    for k in range(101):
        terms = [contributions(rows, key, k) for key in (E, G, H, EXTRA)]
        p, q = gaps(rows, 3142, k)
        d = 4 * p - 3 * q
        for n, m in [(0, 1), (28, 25), (1, 0)]:
            # n/m is the gain. The last pair selects just its coefficient.
            e, g, h, i = (n * x + m * y for x, y in terms)
            if n == 0 or m == 25:
                assert 23 * e + 3 * g + 8 * h <= 5 * m * d
                if k <= 13:
                    assert e <= 0
            if n == 28 or not m:
                assert 4 * e + 10 * h <= m * d
                if k <= 13:
                    assert e + h + i <= 0
        p, q = gaps(rows, 5873, k)
        assert 22 * q >= 31 * p
    print("Radii 0 to 100. Two launches force Q/P < 4/3. Three exclude reach 13.")


def witnesses(rows):
    for n, m, w in [(27, 25, {6: 1, 14: 3}), (101, 100, {3: 7, 5: 1, 6: 5, 21: 5})]:
        wa = {k: n * t for k, t in w.items()}
        wb = {k: m * t for k, t in w.items()}
        margin = min((C["window"](a, b, wa, wb), h) for h, (a, b) in rows.items())
        assert margin[0] > 0
        print("Gains", n, m, "tightest finite window and release", margin)
        if n == 101:
            assert margin == (137, 5628)
            for h, expected in [(3142, Q(1063, 1061)), (5873, Q(55, 29))]:
                p, q = (
                    sum(t * gaps(rows, h, k)[j] for k, t in w.items()) for j in (0, 1)
                )
                assert Q(q, p) == expected


def phase():
    assert 30 * Q(4, 3) == 40 < 41 < 42 < 30 * Q(31, 22) < 30 * Q(37, 24)
    assert Q(41, 40) == (1 + Q(1, 81)) / (1 - Q(1, 81))
    assert 30 * Q(31, 22) * Q(40, 41) > 41
    # Ratios of the two drops to the full drop. Their minima are at
    # zero and infinity respectively, by monotonicity in squared angle.
    left = Q(41**2 - 40**2, 42**2 - 40**2)
    right = (1 - left) * Q(40**2, 41**2)
    assert min(left, right) > Q(12, 25)
    print("Either sign separated by more than 12/25 of the measured reference contrast")


def check():
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    _, links, _, _ = C["N"]["read"]()
    da, db = (C["distances"](links, u) for u in (A, B))
    assert max(max(da.values()), max(db.values())) == 100
    rows = {
        h: (C["readings"](p, A, da), C["readings"](p, B, db)) for h, p in paths.items()
    }
    exclude(rows)
    witnesses(rows)
    phase()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
