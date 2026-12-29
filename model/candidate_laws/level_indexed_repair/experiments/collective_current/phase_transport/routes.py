"""Finite route certificates for any number of changes on a repeating background."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


calc = run_path(str(Path(__file__).resolve().with_name("coincidence.py")))
add = calc["add"]
step = calc["theory"]["step"]


def deliver(row, parity):
    """Count ordinary receipts in the other lane independently of the marker code."""
    m = len(row)
    result = [0] * m
    for b, (h, n) in enumerate(row):
        for j in range(n):
            dy = step[(h + j) % 3][1] * (1 - 2 * parity)
            result[(b + dy) % m] += 1
    return tuple(result)


def family(m):
    """One or two payments, followed by the complementary payment on the next visit."""
    for even in product(tuple(product(range(3), (1, 2))), repeat=m):
        n = deliver(even, 0)
        if not set(n) <= {1, 2}:
            continue
        required = tuple(3 - k for _, k in even)
        for doors in product(range(3), repeat=m):
            odd = tuple(zip(doors, n, strict=True))
            if deliver(odd, 1) == required:
                yield even, odd


def side(row, sign, t, j):
    h, k = row
    if t % 4 < 2:
        h += k
    return (h + sign * j - int(sign < 0)) % 3


def walk(table, sign, t, x, second=False):
    row = table[t % 2][x[1] % len(table[0])]
    return add(x, step[side(row, sign, t, int(second))], 1 - 2 * (t % 2))


def cycles(table, sign, diverted=frozenset()):
    """Return all cyclic phase/stripe pairs and their displacements over 48 transfers."""
    m = len(table[0])
    periodic, rates = set(), set()
    for b in range(m):
        x = (-b, b)
        seen = {}
        for t in range(4 * m + 1):
            key = t % 4, x[1] % m
            if key in seen:
                t0, start = seen[key]
                periodic.update(k for k, (i, _) in seen.items() if i >= t0)
                length = t - t0
                assert length in (4, 8, 12, 16)
                delta = add(x, start, -1)
                rates.add((48 // length * delta[0], 48 // length * delta[1]))
                break
            seen[key] = t, x
            x = walk(table, sign, t, x, key in diverted)
        else:
            raise AssertionError("finite map failed to close")
    return periodic, rates


def certify():
    tally = Counter()
    for width in (2, 4):
        for table in family(width):
            for sign in (-1, 1):
                core, first = cycles(table, sign)
                _, other = cycles(table, sign, core)
                common = first & other
                assert common <= {(0, 0)}
                if width == 2:
                    assert len(first) == 1 and not common
                tally[width, bool(common)] += 1
    return tally


if __name__ == "__main__":
    print(certify())
