"""An exact local obstruction to steady corner contrast on Hinge Ratio."""

from itertools import product
from flint import fmpq as Q
from .kernel import scatter


def star(n):
    """Rotate the unique reversed contact to zero in each home."""
    signs = tuple(1 if n >> j & 1 else -1 for j in range(3))
    return signs, (0, 1 + (n >> 3 & 1), 1 + (n >> 4 & 1))


def square(x):
    return sum(a * a for a in x)


def incoming(n):
    signs, peer = star(n)
    q = (3, 3, 2)
    return [
        [signs[j] * q[(j + peer[j] + 1 - i) % 3] for i in range(3)] for j in range(3)
    ]


def second(n):
    """49/4 times the departure from launch square on each external send."""
    p = incoming(n)
    g = [sum(row[i] for row in p) + k for i, k in enumerate((-1, 1, 0))]
    return tuple(
        square(g) - 7 * sum(a * b for a, b in zip(g, row, strict=True)) for row in p
    )


def direct(n):
    """Independently route the first external and internal words into the kernel."""
    q = (3, 3, 2)
    signs, peer = star(n)
    x = [[None] * 3 + [-q[(i + 1) % 3], q[(i - 1) % 3], -q[i], q[i]] for i in range(3)]
    for j, k in enumerate(peer):
        for slot in range(3):
            # Two matched endpoints and the third, in opposite order.
            x[(j + slot) % 3][j] = signs[j] * q[(k + (1, 0, 2)[slot]) % 3]
    replies = scatter(x, 7 * square(q))
    return tuple(
        Q(49, 4) * (square(y) - square(q)) for y in list(zip(*replies, strict=True))[:3]
    )


def enumerate_stars():
    types = range(32)
    info = [star(i) for i in types]
    powers = [second(i) for i in types]
    choices = []
    for i, (signs, peer) in enumerate(info):
        if powers[i] != direct(i):
            raise ValueError("Inconsistent lane power")
        allowed = [
            [j for j, (b, p) in enumerate(info) if b[k] == -signs[l] and p[k] == l]
            for l, k in enumerate(peer)
        ]
        choices.append(
            [
                hs
                for hs in product(*allowed)
                if sum(powers[h][k] for h, k in zip(hs, peer, strict=True))
                == sum(powers[i])
            ]
        )
    return choices


def peel(options):
    return [
        [
            hs
            for hs in rows
            if all(
                any(candidate[k] == i for candidate in options[j])
                for j, k in zip(hs, star(i)[1], strict=True)
            )
        ]
        for i, rows in enumerate(options)
    ]


def obstruction():
    rows = enumerate_stars()
    sizes = [sum(map(len, rows))]
    for _ in range(2):
        rows = peel(rows)
        sizes.append(sum(map(len, rows)))
    parallel = set()
    rejected = set()
    for i, choices in enumerate(rows):
        if not choices:
            continue
        if star(i)[1] == (0, 2, 1):
            # The next home carries the very same low corner. Six opposite
            # marked sides therefore enclose it, forbidden for tree repairs.
            if any(star(j)[1] != (0, 2, 1) for hs in choices for j in hs):
                raise ValueError("Transport could escape the parallel class")
            parallel.add(i)
            continue
        for lane in range(3):
            h, k, vote = i, lane, 1
            for _ in range(6):
                if len(rows[h]) != 1:
                    raise ValueError("Ambiguous continuation")
                b, peer = star(h)
                vote *= -b[k]
                h, k = rows[h][0][k], (peer[k] + 1) % 3
            if (h, k, vote) != (i, lane, -1):
                raise ValueError("Expected a complete negative ring")
        rejected.add(i)
    return sizes, sorted(parallel), sorted(rejected)
