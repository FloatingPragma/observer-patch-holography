"""Exact worst squared radius at arbitrary unsigned split frequencies."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def radius(u):
    z, r, t = u
    return z * z + (r * r + t * t) / 3


def endpoint(a, b, z):
    """Farthest signed p in |z-p| <= 8a and |z+p| <= 8b, z >= 0."""
    if a <= b:
        return min(8 * a + z, 8 * b - z)
    return -min(8 * b + z, 8 * a - z)


def witness(f):
    """An attaining (Z, L-R, M-N) for f in split order 1,2,5,6,7."""
    f = tuple(map(F, f))
    if len(f) != 5 or min(f) < 0 or sum(f) != 1:
        raise ValueError("Expected five nonnegative weights summing to one")
    a, b, c, d, e = f
    high = min(2 * e, 4 * (b + c), 4 * (a + d))
    candidates = []
    for z in (F(0), high, 4 * abs(b - c), 4 * abs(a - d)):
        if z <= high:
            p = endpoint(c, b, z)
            q = endpoint(a, d, z)
            candidates.append((z, (p + q) / 2, (p - q) / 2))
    return max(candidates, key=radius)


def bound(f):
    """Sharp maximum squared radius, as a Fraction, given D=0 and B=C."""
    return radius(witness(f))


def source_control(S, table):
    """Keep one supplied sign rule on all releases of the earlier source."""
    src = S["J"]["SRC"]
    meter = src["M"]
    totals = Counter()
    by_source = Counter()
    for panel, digest in src["DIGESTS"].items():
        labs = src["archive"](src["HERE"] / (panel + ".json.gz"), digest)
        assert [lab["sites"][5] for lab in labs] == [663005, 1727667]
        for lab in labs:
            f, y = lab["sites"][-2:]
            doors = lab["chart"][str(f)][0]
            for key, run in lab["runs"].items():
                name = key[2:]
                by_source[f, name] += 1
                r, _, orient, code, _ = meter["read"](
                    bytes.fromhex(run["words"][str(f)]), doors, y
                )
                codes = tuple(code(r + (24 if not h else 20 + 9 * h)) for h in range(8))
                tickets = src["tickets"](codes, orient, [v & 1 for v in codes])
                freq, u, linear = S["prepare"](tickets, table)
                plus = tuple(
                    sum(table[v, x, s] > 0 for v, x in tickets) for s in range(8)
                )
                assert plus[1] == 32 and linear == (
                    plus[3] == 16 and plus[5] == plus[6]
                )
                assert (min(freq) > 0) == (name != "free")
                if min(freq):
                    assert bound(freq) <= 1
                if not linear:
                    assert name in {"zero", "one", "two", "three", "leaf"}
                    totals["fail_linear"] += 1
                    continue
                a, _, c, _, e = freq
                assert u == (-2 * e, 2 - 2 * e, 4 * (c - a))
                assert radius(u) == 1 + ((4 * e - 1) ** 2 + 16 * (c - a) ** 2) / 3
                if name == "free":
                    assert meter["grants"](f, y, r, name) == {104: (f, 9)}
                    assert codes == (1, 5, 6, 2, 1, 5, 6, 2)
                    assert plus == (16, 32, 0, 16, 16, 16, 16, 16)
                    assert radius(u) == bound(freq) == F(4, 3)
                    totals["fail_radius"] += 1
                else:
                    assert name in {"home", "four", "slow0", "slow1", "slow2", "slow3"}
                    if name == "home":
                        assert meter["grants"](f, y, r, name) == {
                            r + 67: (f, 1),
                            104: (f, 8),
                        }
                    assert codes == (1, 5, 6, 2, 1, 5, 7, 7)
                    assert plus == (8, 32, 8, 16, 20, 12, 12, 20)
                    assert radius(u) == bound(freq) == 1
                    totals["pass"] += 1
    assert all(
        by_source[f, name] == 16 for f in (663005, 1727667) for name in ("home", "free")
    )
    assert totals == {"pass": 96, "fail_linear": 160, "fail_radius": 32}
    return dict(totals)


def check():
    S = run_path(str(HERE.parent / "check.py"))
    rows, splits = S["A"], S["SPLITS"]
    table, _ = S["measurements"]()

    @lru_cache(None)
    def intersection(indices, rhs):
        u = S["solve"]([rows[i] + (b,) for i, b in zip(indices, rhs, strict=True)])
        if u is None:
            return None
        return tuple(abs(S["dot"](row, u)) for row in rows), S["radius_squared"](u)

    def vertices(f):
        limits = tuple(8 * x for x in f)
        for indices in combinations(range(5), 3):
            for signs in product((1, -1), repeat=3):
                rhs = tuple(s * limits[i] for i, s in zip(indices, signs, strict=True))
                hit = intersection(indices, rhs)
                if hit is not None and all(
                    a <= b for a, b in zip(hit[0], limits, strict=True)
                ):
                    yield hit[1]

    def verify(f):
        u = witness(f)
        b = bound(f)
        assert isinstance(b, F) and b == max(vertices(f))
        # Realize the extremizer using actual detector settings on fresh copies.
        masses = {}
        for v, row, freq in zip(splits, rows, f, strict=True):
            w = S["dot"](row, u) / 8
            for x in range(8):
                masses[v, x] = (freq + S["sign"](x) * w) / 8
        assert min(masses.values()) >= 0 and sum(masses.values()) == 1
        n = lcm(*(mass.denominator for mass in masses.values()))
        tickets = [t for t, mass in masses.items() for _ in range(int(n * mass))]
        assert S["prepare"](tickets, table) == (f, u, True)
        return b

    full = Counter()
    safe = total = 0
    for draws in combinations_with_replacement(splits, 8):
        f = tuple(F(draws.count(v), 8) for v in splits)
        b = verify(f)
        safe += b <= 1
        total += 1
        if min(f):
            full[b] += 1
    assert (safe, total) == (448, 495)
    assert full == {F(5, 6): 10, F(1): 9, F(7, 12): 8, F(2, 3): 4, F(5, 12): 4}
    # Reallocating the signs after two counts have been combined is stronger
    # than mixing the original signed preparations.
    first = tuple(F(n, 8) for n in (3, 1, 1, 2, 1))
    second = tuple(F(n, 8) for n in (2, 1, 1, 3, 1))
    pooled = tuple((x + y) / 2 for x, y in zip(first, second, strict=True))
    assert bound(first) == bound(second) == 1
    assert verify(pooled) == F(29, 24) and witness(pooled) == (0, F(7, 4), F(-3, 4))
    return safe, total, sum(full.values()), bound(pooled), source_control(S, table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Safe, total, full support, pooled maximum, source", check())
