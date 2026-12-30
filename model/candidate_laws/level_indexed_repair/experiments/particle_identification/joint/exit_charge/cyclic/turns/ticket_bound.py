"""Exhaust all eight-state reversible worker and pilot updates, up to relabelling."""

from itertools import permutations
from pathlib import Path
from runpy import run_path

IDENTITY = bytes(range(8))


def cycles(size=8, limit=8):
    """One permutation of each cycle type by appending a largest cycle."""
    if not size:
        yield b""
    for r in range(1, min(size, limit)+1):
        for p in cycles(size-r, r):
            yield p + bytes(range(size-r+1, size)) + bytes([size-r])


def then(x, y):
    return x.translate(y + bytes(248))


def cube(x):
    return then(then(x, x), x)


def action(tickets, tables):
    x = IDENTITY
    for t in tickets:
        x = x.translate(tables[t])
    return x


def obstruction(blocks, index, negative):
    # With one pilot representative fixed, sweep all 8! worker permutations.
    u, v = (blocks["seven", index, letter] for letter in "UV")
    survivors = 0
    workers = [bytes(w) + bytes(248) for w in permutations(IDENTITY)]
    for pilot in cycles():
        p = pilot + bytes(248)
        for s in workers:
            y = action(v, (s, p))
            c = cube(y)
            if negative:
                if c[0] == 0 or then(c, c) != IDENTITY:
                    continue
            elif c != IDENTITY:
                continue
            x = action(u, (s, p))
            if cube(x) != c:
                continue
            h, k = then(x, y), then(y, x)
            z = then(h, h)
            if then(z, z) != IDENTITY or any(i == j for i, j in enumerate(z)):
                continue
            if negative and c != z:
                continue
            survivors += 1
            assert then(h, k) != then(then(k, h), z)
    return survivors


def main():
    blocks = run_path(str(Path(__file__).with_name("ticket_read.py")))["main"]()
    assert len(set(cycles())) == 22
    # In the original convention u^3 = v^3 = I. Reversing the sign on
    # exactly one of A and B changes both cubes to the central involution.
    assert obstruction(blocks, 0, False) == 117
    assert obstruction(blocks, 1, True) == 0
    print("Neither common lift works with the original seven marks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
