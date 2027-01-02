"""Check universal three-copy transports. Standard library only."""

from gzip import decompress
from itertools import product
from json import loads
from math import prod
from pathlib import Path


COPIES = range(3)
BITS = (0, 1)
SIGNS = (1, 2)
RECORDS = list(product(range(3), repeat=3))
TABLES = list(product(range(4), repeat=3))
ZERO = (0, 0, 0)

# Record digits are failure, positive, negative. Demand bits are positive, negative.
# A pair names the first coordinate's demand for each value of the second
# sign and the second coordinate's demand for each value of the first sign.
PAIRS = [p for p in product(BITS, repeat=4) if p[0] == p[1] or p[2] == p[3]]


def pair_values(p):
    return [(p[v], p[2 + u]) for u, v in product(BITS, repeat=2)]


def place(h, t, u, v):
    digits = [u, v]
    digits.insert(h, t)
    return tuple(digits)


def pair(h, p):
    return {
        place(h, 0, u, v): place(h, 0, x, y)
        for (u, v), (x, y) in zip(product(SIGNS, repeat=2), pair_values(p))
    }


def triple(c, p, q):
    return {
        (w, u, v): (c, x, y)
        for w, branch in enumerate((p, q), start=1)
        for (u, v), (x, y) in zip(product(SIGNS, repeat=2), pair_values(branch))
    }


def actions(lists):
    """Act on a family of partial demand maps by relabelling copies and signs."""
    index = {tuple(sorted(row.items())): i for i, row in enumerate(lists)}
    assert len(index) == len(lists)
    for perm in [(0, 1, 2), (0, 2, 1)]:
        for flips in product(BITS, repeat=3):

            def transform(row):
                for z, m in row.items():
                    signs = tuple(3 - z[i] if z[i] and flips[i] else z[i] for i in perm)
                    yield signs, tuple(m[i] for i in perm)

            yield [index[tuple(sorted(transform(row)))] for row in lists]


def can_insert(m, h):
    a, b = [i for i in COPIES if i != h]
    allowed = [pair_values(p) for p in PAIRS]
    for t, r in product(SIGNS, BITS):

        def reduced(u, v):
            z = place(h, t, u, v)
            row = m[z] if m[z][h] == r else m[place(h, 0, u, v)]
            return row[a], row[b]

        if reduced(1, 0) != reduced(2, 0) or reduced(0, 1) != reduced(0, 2):
            return False
        if [reduced(u, v) for u, v in product(SIGNS, repeat=2)] not in allowed:
            return False
    return True


def can_delete(m, h):
    return all(not z[h] or m[z] == m[z[:h] + (3 - z[h],) + z[h + 1 :]] for z in m)


def cases():
    """Return the representatives needing transport certificates."""
    singles = {z: ZERO for z in RECORDS if z.count(0) >= 2}
    pairs = [
        {**a, **b, **c}
        for a, b, c in product(*[[pair(h, p) for p in PAIRS] for h in COPIES])
    ]
    triples = [triple(c, p, q) for c, p, q in product(BITS, PAIRS, PAIRS)]
    assert len(pairs) * len(triples) == 497664
    pa, ta = list(actions(pairs)), list(actions(triples))
    assert len(pa) == len(ta) == 16
    for i, rows in enumerate(pairs):
        if min(f[i] for f in pa) != i:
            continue
        fixed = [g for g in range(16) if pa[g][i] == i]
        for j, row in enumerate(triples):
            if min(ta[g][j] for g in fixed) != j:
                continue
            m = {**rows, **row, **singles}
            if any(can_delete(m, h) for h in COPIES):
                continue
            if any(can_insert(m, h) for h in COPIES):
                continue
            yield i, j, m


# Table digit = sign bit of U plus twice the sign bit of R.
def eligible_indices(z, demand):
    return [
        i
        for i, t in enumerate(TABLES)
        if all(not y or t[h] == y - 1 + 2 * demand[h] for h, y in enumerate(z))
    ]


ELIGIBLE = {
    (z, m): eligible_indices(z, m) for z, m in product(RECORDS, product(BITS, repeat=3))
}


def failed_products(z):
    # The product of one of 1, U, UR on each failed slot.
    for a in product(*[(0,) if y else (0, 1, 2) for y in z]):
        if any(a):
            yield [
                prod((-1) ** ((d % 2) + (d // 2) * (b - 1)) for d, b in zip(t, a) if b)
                for t in TABLES
            ]


WALSH = {z: list(failed_products(z)) for z in RECORDS}


def check(row, m, n, d, residual_case):
    den, *weights = row
    assert len(weights) == 152 and all(type(x) is int and x >= 0 for x in row)
    assert den > 0
    residual = [d**3 * den] * 64
    for z in reversed(RECORDS):
        # Process all nonempty records first. The file stores them in ascending
        # order, so read from the end.
        ids = ELIGIBLE[z, m[z]]
        if z == ZERO:
            x = residual
            assert not weights and min(x) >= 0
        else:
            x = weights[-len(ids) :]
            del weights[-len(ids) :]
            for i, value in zip(ids, x):
                residual[i] -= value
        f = z.count(0)
        rhs = (2 * n) ** (3 - f) * (4 * (d - n)) ** f
        if residual_case:
            rhs = 2 * rhs - d**3 * 2**f
        assert sum(x) == den * rhs
        for chars in WALSH[z]:
            assert sum(value * chars[i] for i, value in zip(ids, x)) == 0


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    family = list(cases())
    assert len(family) == 4142
    for n, d, mixed in [(22, 49, False), (9, 19, True)]:
        assert 0 < 2 * n <= d and (not mixed or 2 * (2 * n) ** 3 >= d**3)
        name = "mixture" if mixed else "compressed"
        path = Path(__file__).with_name(f"{name}_{n}_{d}.json.gz")
        data = loads(decompress(path.read_bytes()))
        assert len(data) == len(family)
        for (i, j, m), (a, b, *row) in zip(family, data):
            assert (i, j) == (a, b)
            check(row, m, n, d, mixed)
        print(f"Verified {len(data)} transports at {n}/{d}, residual = {mixed}.")


if __name__ == "__main__":
    main()
