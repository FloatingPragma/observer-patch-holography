"""A calibration-free Bell score and its exact matching product threshold."""

from fractions import Fraction as Q
from functools import lru_cache
from gzip import decompress
from itertools import product
from json import loads
from math import prod
from pathlib import Path
from runpy import run_path

S = run_path(
    str(Path(__file__).resolve().parent.parent / "feedback" / "second_test.py")
)
SIGNS, ALL, J, BITS = (S[key] for key in ("SIGNS", "ALL", "J", "BITS"))
queries, award = S["queries"], S["award"]
FAMILIES = range(8)
TABLES = tuple(product((-1, 0, 1), repeat=6))
CAPACITY = tuple(2 ** table.count(0) for table in TABLES)
XS = (Q(259), Q(1037, 4))
YS = (Q(505, 4), Q(253, 2))


@lru_cache(None)
def legal(paid, other):
    """Nonzero entries identify the only consistent sign at an index."""
    return [
        z
        for z in ALL
        if all(
            j is None or z[i] == (paid if j == J[i] else other)[i]
            for i, j in enumerate(queries(z))
        )
    ]


def local():
    # After absorbing Alice's reference signs the two conditional parities
    # still oppose one another. The unpaid bit-zero references are free.
    best = {e: [[0] * 8 for _ in FAMILIES] for e in SIGNS}
    for mask, rows in S["table_classes"]():
        a = sum(1 << i for i, v in enumerate(mask) if v)
        totals = {
            (e, ref): [0] * 8 for e, ref in product(SIGNS, product(SIGNS, repeat=3))
        }
        for flips in product(SIGNS, repeat=6):
            lines = [
                tuple(raw[i] * flips[2 * i + bits[i]] for i in range(3))
                for bits, raw in zip(BITS, rows, strict=True)
            ]
            paid = tuple(v // 4 if abs(v) == 4 else 0 for v in map(sum, zip(*lines)))
            scores = {z: sum(award(z, *line) for line in lines) for z in ALL}
            maxima = {u: max(scores[z] for z in legal(paid, u)) for u in ALL}
            for ref, bits in product(product(SIGNS, repeat=3), repeat=2):
                e = prod(flips) * prod(ref) * prod(bits)
                t = tuple((r + s) // 2 for r, s in zip(ref, bits))
                row = totals[e, ref]
                for b in FAMILIES:
                    other = tuple(0 if b >> i & 1 else x for i, x in enumerate(t))
                    row[b] += maxima[other]
        if a == 0:
            # All Alice replies +1. With the same parity twice the value
            # would instead be 640/512, enough to erase the entire violation.
            for e in SIGNS:
                assert totals[e, (1, 1, 1)][0] == 2 * (632 + 8 * e)
        for (e, _), row in totals.items():
            for b, value in enumerate(row):
                assert value % 2 == 0
                best[e][a][b] = max(best[e][a][b], value // 2)
    # Each row sums four Alice settings over 256 flips, in units 1/1024.
    for e in SIGNS:
        t = best[e]
        assert t[0][0] == 632 + 8 * e
        assert max(t[i][0] for i in range(1, 8)) == 667
        assert max(t[0][i] for i in range(1, 8)) == 560
        assert max(t[i][j] for i, j in product(range(1, 8), repeat=2)) == 590
    peak = max(best[1][a][b] + best[-1][b][a] for a, b in product(FAMILIES, repeat=2))
    assert peak == 1264
    print("One paid family can reach 667/512. Paired bound =", Q(peak, 1024))
    return Q(peak, 1024)


def target(p):
    return 3 * p - 2 * p * p + 2 * p**3


def threshold():
    totals = [Q(0)] * 4
    for z in ALL:
        assert max(award(z, *v) for v in product(SIGNS, repeat=3)) <= 8
        answers = [(z[i],) if j == J[i] else SIGNS for i, j in enumerate(queries(z))]
        totals[3 - z.count(0)] += Q(
            sum(award(z, *v) for v in product(*answers)), prod(map(len, answers))
        )
    assert totals == [0, 6, 16, 24]
    for p in map(Q, range(4)):
        assert sum(
            v * (p / 2) ** s * (1 - p) ** (3 - s) for s, v in enumerate(totals)
        ) == target(p)
    lo, hi = Q(4937344941, 10**10), Q(4937344942, 10**10)
    assert target(lo) < local() < target(hi)
    for p in (lo, hi):
        assert XS[0] < 2048 * p * (1 - p) ** 2 < XS[1]
        assert YS[0] < 1024 * p * p * (1 - p) < YS[1]
    print("0.4937344941 < P < 0.4937344942")


def compatible(z):
    return [
        k
        for k, t in enumerate(TABLES)
        if all(j is None or t[2 * i + j] == z[i] for i, j in enumerate(queries(z)))
    ]


def unobserved(z):
    # On each slot test the constant or one mismatched/failed index.
    for choices in product(
        *[
            [None] + [2 * i + k for k in (0, 1) if k != j]
            for i, j in enumerate(queries(z))
        ]
    ):
        if any(x is not None for x in choices):
            yield [x for x in choices if x is not None]


def check(x, y, row):
    d, *mass = row
    assert d > 0 and all(type(v) is int and v >= 0 for v in row)
    w = (5056 - 6 * x - 16 * y) / 24
    rhs = (4096 - 6 * x - 12 * y - 8 * w, x, y, w)
    assert min(rhs) > 0
    residual = [d * c for c in CAPACITY]
    k = 0
    for z in sorted(ALL, key=lambda z: not any(z)):
        ids = compatible(z)
        if any(z):
            values = mass[k : k + len(ids)]
            k += len(ids)
            for index, value in zip(ids, values, strict=True):
                residual[index] -= value
        else:
            assert k == len(mass) == 2646 and min(residual) >= 0
            values = residual
        assert sum(values) == d * rhs[3 - z.count(0)]
        for slots in unobserved(z):
            assert (
                sum(
                    v * prod(TABLES[i][j] for j in slots)
                    for v, i in zip(values, ids, strict=True)
                )
                == 0
            )


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    threshold()
    data = loads(
        decompress(Path(__file__).with_name("paired_score.json.gz").read_bytes())
    )
    for (x, y), row in zip(product(XS, YS), data, strict=True):
        check(x, y, row)
    print("Verified all four transports, including all failures.")


if __name__ == "__main__":
    main()
