"""Local ternary comparison and indistinguishable alternatives. See DIGITS.md."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "relative_gain.py"))
C = G["C"]
A, B = C["A"], C["B"]


def digit(t, u, r, p, b):
    """Test on adjacent T and U in either order. Times in thirds of a ray period."""
    assert t % 3 == b and u % 3 == 2 * b % 3
    assert (t - r * u) % p == 0 and 0 < r < p
    exposure = Q(t, p) + (1 - Q(r, p)) * u
    assert exposure.denominator == 1
    # One native sector increment takes b thirds modulo three.
    shift = (int(exposure) - u) * b % 3
    next_r = r + p * (2 * shift % 3)
    assert next_r == t * pow(u, -1, 3 * p) % (3 * p)
    return next_r


def compare(t, u, v, w):
    """On a promised unequal pair stop at the first different digit."""
    assert t * w != u * v
    p, r = 3, 2
    while True:
        x = digit(t, u, r, p, t % 3)
        y = digit(v, w, r, p, v % 3)
        if x != y:
            assert (t * w - u * v) % p == 0 and (t * w - u * v) % (3 * p)
            return p, x, y
        p, r = p * 3, x


def relaxing(t, u):
    # Synthetic channel with population contraction 2^(-t).
    def f(z):
        return Q(1, 5) + Q(3, 5) * Q(1, 2**z)

    p, q, both = f(t), f(u), f(t + u)
    assert (p - both) / (f(0) - q) == Q(1, 2**t)
    assert (q - both) / (f(0) - p) == Q(1, 2**u)


def witnesses(paths, book, links):
    stations = (A, B, 4509, 4505, 4947, 4726, 4300)
    assert max(max(C["distances"](links, i).values()) for i in stations) == 100
    assert max(p[1:].count(i) for p in paths.values() for i in stations) == 7
    for w, start in [(4947, 228), (4726, 277), (4300, 370)]:
        assert sum(book[w][3:]) == start

        first, second, threshold, residue = (
            (3892, 3894, Q(13, 4), 8) if w == 4300 else (3142, 5873, Q(155, 111), 5)
        )

        def example(h, m):
            marks = [i for i, r in enumerate(paths[h]) if i and r == w]
            assert len(marks) == 5
            if w == 4300:
                return 1 + 3 * m * (marks[3] - marks[2]), 2 + 3 * m * (
                    marks[2] - marks[0]
                )
            a, b, c = marks[1], marks[2], marks[4]
            return 1 + 3 * m * (b - a), 2 + 3 * m * (c - b)

        t, u = example(first, 4)
        v, z = example(second, 4)
        print(w, (t, u), (v, z))
        assert t * z > threshold * u * v
        assert compare(t, u, v, z) == (3, residue, 2)
        assert compare(2 * t, 2 * u, v, z) == (3, residue, 2)
        relaxing(t, u)
        relaxing(v, z)
        for j in range(2, 10):
            a, b = example(first, 3**j)
            c, d = example(second, 3**j)
            assert a * d > threshold * b * c
            assert compare(a, b, c, d)[0] >= 3 ** (j + 1)


def span(rows, station, n, reach):
    # All distinct vectors of ball counts between successive receipts.
    gaps = set()
    for pair in rows.values():
        vals = list(pair[station].values())
        for x, y in zip(vals, vals[1:]):
            g = tuple(b - a for a, b in zip(x, y))
            assert g[0] == 1 and g[21] % 2 == 0 and len(g) == 101
            assert g[21:] == (g[21],) * 80
            gaps.add(g[:22])
    assert len(gaps) == n
    mat = [list(map(Q, g)) for g in sorted(gaps)]
    # All columns after radius reach are linear combinations of 0..reach.
    for j in range(reach + 1):
        k = next(k for k in range(j, n) if mat[k][j])
        mat[k], mat[j] = mat[j], mat[k]
        mat[j] = [q / mat[j][j] for q in mat[j]]
        for k in range(n):
            if k != j and (a := mat[k][j]):
                mat[k] = [x - a * y for x, y in zip(mat[k], mat[j])]
    assert not any(any(r) for r in mat[reach + 1 :])
    print((A, B)[station], n, "distinct rows, rank", reach + 1)
    # Signed representative of N0 + (3/2) N21.
    return {k: int(k == 0) + Q(3, 2) * mat[k][21] for k in range(reach + 1)}


def margins(paths, rows, x, y):
    width = min(C["window"](a, b, x, y) for a, b in rows.values())
    checks = []
    for h, (_, b) in rows.items():
        if len(b) < 6:
            continue
        p, q = (sum(t * G["gaps"](rows, h, k)[j] for k, t in y.items()) for j in (0, 1))
        path = paths[h]
        yes = (
            3502 in path
            or 5162 in [path[i - 1] for i, u in enumerate(path) if u == 4937][:2]
        )
        checks.append(4 * p - 3 * q if yes else 27 * q - 37 * p)
    assert len(checks) == 43
    return width, min(checks)


def check():
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520
    _, links, _, book = C["N"]["read"]()
    witnesses(paths, book, links)
    da, db = (C["distances"](links, u) for u in (A, B))
    rows = {
        h: (C["readings"](p, A, da), C["readings"](p, B, db)) for h, p in paths.items()
    }
    va, vb = span(rows, 0, 63, 13), span(rows, 1, 87, 12)
    ua, ub = ({k: 1 for k in range(14)} for _ in range(2))
    ua[10] += 200
    ub[7] += 100
    ub[9] += 100
    assert margins(paths, rows, ua, ub) == (234, 743)
    assert margins(paths, rows, {21: 1}, {21: 1}) == (12, 0)
    base = {0: 1, 21: Q(3, 2)}
    assert margins(paths, rows, base, base) == (17, 17)
    assert margins(paths, rows, va, vb) == (17, 17)
    for v, u in [(va, ua), (vb, ub)]:
        assert all(v.get(k, 0) + 30 * a > 0 for k, a in u.items())
    print(
        "Both stations preserve all sharp sectors after adding 3m times the short fit for m >= 10."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
