"""Exact Gram matrices for sharing a detector at 23. See SHARING.md."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "committed.py"))
MEAN = (Q(16, 17), Q(404, 425), Q(24, 25))


def readings():
    """Recover signed pairs from the native words, with both priorities."""
    w = {}
    for file, digest, extra in (
        ("warning.json.gz", C["W"]["DIGEST"], False),
        ("external.json.gz", C["EXT"]["DIGEST"], True),
    ):
        for key, opening, *rows in C["read"](HERE / file, digest):
            rev = key[0]
            times = C["CUTS"].items() if extra else [(None, "O")]
            for cut, arm in times:
                if extra and cut is None:
                    continue
                for n in (40, 60):
                    r, _, _, pairs, _ = C["trial"](opening, rev, n, n, cut)
                    if extra:
                        assert any(
                            (a, b) == (n, cut) and (signed, raw) == r.report()
                            for a, b, _, signed, raw in rows
                        )
                    else:
                        assert [[21, n, 38, n], *r.report()] in rows
                    assert w.setdefault((rev, arm), pairs) == pairs
    assert len(w) == len(set(w.values())) == 8
    assert len({v[:16] for v in w.values()}) == 6
    for (rev, _), v in w.items():
        assert len(v) == 17 and v[0] == (-38, 38) != v[16]
        assert w[rev, "O"][:16] == w[rev, "L"][:16]
        assert w[rev, "O"][16] != w[rev, "L"][16]
    for (r, a), (s, b) in product(w, repeat=2):
        for n in (16, 17):
            shifts = {d for d in range(1, n) if w[r, a][d:n] == w[s, b][: n - d]}
            possible = r == s and a in "EM" and b in "OL"
            assert shifts == ({8} if possible else set())
    return w


def fourier(n):
    """The overlap at lag d averages the roots with exponents jd mod n."""
    for d in range(1, n):
        g = gcd(d, n)
        assert sorted(j * d % n for j in range(n)) == [
            k for k in range(0, n, g) for _ in range(g)
        ]
        assert n // g > 1
    return sum(Q(2 * j, n) for j in range(n)) / n


def rank(rows):
    """Exact sparse elimination on unnormalized Fourier-basis coefficients."""
    pivots = {}
    for v in rows:
        row = dict(v)
        while row:
            p = min(row)
            if p not in pivots:
                pivots[p] = row
                break
            u = pivots[p]
            row = {
                j: c
                for j in row.keys() | u.keys()
                if (c := u[p] * row.get(j, 0) - row[p] * u.get(j, 0))
            }
    return len(pivots)


def witness(words, k):
    """Each component is (cycle index, starting slot, signed coefficient)."""
    if k == 0:
        sizes = (17,) * 4
        starts = {a: [(i, 0, 1)] for i, a in enumerate("EMOL")}
    elif k == 1:
        sizes = (25, 17, 17)
        starts = {
            "E": [(0, 0, 1), (1, 0, 1)],
            "M": [(0, 0, 1), (1, 0, -1)],
            "O": [(0, 8, 1), (2, 0, 1)],
            "L": [(0, 8, 1), (2, 0, -1)],
        }
    else:
        sizes = (25, 25)
        starts = {
            "E": [(0, 0, 1)],
            "M": [(1, 0, 1)],
            "O": [(0, 8, 1)],
            "L": [(1, 8, 1)],
        }
    means = [fourier(n) for n in sizes]
    norm2 = 2 if k == 1 else 1
    samples = {}
    for rev, arm in words:
        components = starts[arm]
        assert len({i for i, _, _ in components}) == norm2
        assert sum(c * c * means[i] for i, _, c in components) / norm2 == MEAN[k]
        for j in range(17):
            samples[rev, arm, j] = {
                (rev, i, (start + j) % sizes[i]): c for i, start, c in components
            }
    assert rank(samples.values()) == 2 * sum(sizes) == 136 - 18 * k
    for x, y in combinations_with_replacement(samples, 2):
        u, v = samples[x], samples[y]
        dot = Q(sum(c * v.get(p, 0) for p, c in u.items()), norm2)
        (r, a, i), (s, b, j) = x, y
        if dot:
            assert words[r, a][i] == words[s, b][j]
        if a in "OL":
            a, b, i, j = b, a, j, i
        expected = int(x == y)
        if r == s and a in "EM" and b in "OL" and i == j + 8:
            paired = (a, b) in (("E", "O"), ("M", "L"))
            expected = (0, Q(1, 2), int(paired))[k]
        assert dot == expected


def check():
    words = readings()
    assert fourier(16) == Q(15, 16)
    for k in range(3):
        witness(words, k)
        assert (k * Q(24, 25) + (2 - k) * Q(16, 17)) / 2 == MEAN[k]
    for d in range(137):
        possible = [
            max(MEAN[k], MEAN[j])
            for k, j in product(range(3), repeat=2)
            if 136 - 9 * (k + j) <= d
        ]
        expected = next((MEAN[k] for k in range(3) if 136 - 18 * k <= d), None)
        assert min(possible, default=None) == expected
    print("17 stops, eight words. Sharp detector costs at dimensions 100, 118 and 136.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
