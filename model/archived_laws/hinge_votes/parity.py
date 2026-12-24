"""An extra sign parity identifies the second square for a uniform unmarked launch."""

from hashlib import sha256
import json
from itertools import product
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.agreement import switched
from . import kernel, rays, balance, relay


def ratio(first, second, odd):
    """Both arguments are sums across the three contacts of one row."""
    a = first * Q(1, 2)
    if a not in (-3, -1, 1, 3):
        raise ValueError("Invalid first row")
    difference = (5 * second - 18) * Q(1, 8)
    for low in range(int(odd), 4, 2):
        high = difference + low
        middle = 3 - low - high
        if high in (0, 1, 2, 3) and middle >= 0:
            incoming = Q(4 * low + 36 * int(middle) + 196 * int(high), 25)
            outgoing = 12 - Q(32, 25) * a * a
            return 1 + (incoming - outgoing) / 20
    raise ValueError("Invalid second sum or parity")


def compare(s, op):
    data, trace, error = kernel.release(s, op, 3, bits=112)
    exact = kernel.independent(s, op, 0, None)
    full = np.stack([next(exact).copy() for _ in range(3)])
    raw = full[:, :, :, :3]
    if np.any(abs(data - raw) > error):
        raise ValueError("Exact execution outside enclosure")
    x, y = balance.contacts(s, 0, raw)
    if np.any(y[0] != 2) or np.any(x != x[:, :1, :]):
        raise ValueError("Unexpected launch or contrast")
    z = x[:2] + y[1:]
    if np.any(z != z[:, :1, :1]) or np.any(z == 0):
        raise ValueError("No direction")
    a, b = x[:2, 0].sum(axis=1)
    odd = int(np.sum(x[1, 0] < 0)) % 2
    measured = ratio(a, b, odd)
    # This independent audit alone sees the retained entries.
    if measured != sum(v * v for v in full[1, 0].flat) / 60:
        raise ValueError("Square missed")
    seen = rays.detector(data, error, relay.BITS)
    p, q = balance.contacts(s, 0, seen)
    recovered = [Q(int((5 * sum(row) + Q(1, 2)).floor()), 5) for row in p[:2, 0]]
    if recovered != [a, b] or np.any(np.sign(p[1]) != np.sign(x[1])):
        raise ValueError("Detector failed to recover sums or parity")
    if np.any(abs(p[:2] + q[1:]) <= 2 * relay.EPS) or np.any(
        np.sign(p[:2] + q[1:]) != np.sign(z)
    ):
        raise ValueError("Direction lost")
    key = (a, b, *[int(np.sign(v)) for v in z[:, 0, 0]])
    return trace, key, odd, measured, tuple(map(int, 5 * x[1, 0]))


def experiment():
    s = Screen(0)
    pilot, start, _ = kernel.release(s, law.opening(s, 14130423), 1, bits=112)
    opening = -np.sign(pilot[0, :, 0, :]).astype(np.int8)
    near = list(map(int, s.across[0]))
    outer = [int(h) for i in near for h in s.across[i] if h != 0]
    nodes = near + outer
    if len(set(nodes)) != 9:
        raise ValueError("Overlapping addresses")
    books = {}
    signs = set()
    witnesses = {}
    digest = sha256()
    for bits in product((0, 1), repeat=9):
        selected = [i for i, f in zip(nodes, bits, strict=True) if f]
        op = switched(s, opening, selected)
        signs.add(
            tuple(op[0])
            + tuple(op[i, k] for i in near for k in range(3) if s.across[i, k] != 0)
        )
        trace, key, odd, value, row = compare(s, op)
        digest.update((trace + "\n").encode())
        bucket = books.setdefault(key, {})
        if bucket.setdefault(odd, value) != value:
            raise ValueError("Parity insufficient")
        if key[0] == 6 and row in ((6, 6, 6), (-2, 14, 6)):
            witnesses.setdefault(
                odd,
                dict(
                    selected=selected,
                    trace=trace,
                    words=list(row),
                    key=list(map(str, key)),
                    ratio=str(value),
                ),
            )
    return dict(
        pilot=start,
        addresses=nodes,
        patterns=len(signs),
        sha256=digest.hexdigest(),
        books=len(books),
        ambiguous=sum(len(set(group.values())) > 1 for group in books.values()),
        cases=[witnesses[i] for i in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
