"""Construct a grounded parity constant across the distant receiver's two arrivals."""

from collections import deque
from functools import reduce
import gzip
import json
from operator import xor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FAR = HERE.parents[1] / "photon/static_response/mass_support/ordinary"
LAB = run_path(str(FAR / "read.py"))


def binary_basis(peers):
    # Both lanes see the same grounded working-home adjacency matrix A.
    # Modulo 2, odd = A even and (I + A^2) even = 0.
    homes = {
        u // 2: [v // 2 for v in neighbours if v in peers]
        for u, neighbours in peers.items()
        if u % 2 == 0
    }
    order = [0]
    index = {0: 0}
    queue = deque([0])
    while queue:
        for v in homes[queue.popleft()]:
            if v not in index:
                index[v] = len(order)
                order.append(v)
                queue.append(v)
    assert len(order) == len(homes) == 20400
    rows = {}
    for i, u in enumerate(order):
        cols = {i}
        for v in homes[u]:
            cols.symmetric_difference_update(index[w] for w in homes[v])
        if not cols:
            continue
        # Store row masks relative to their leading columns.
        j = min(cols)
        mask = sum(1 << (k - j) for k in cols)
        while mask:
            shift = (mask & -mask).bit_length() - 1
            j += shift
            mask >>= shift
            if j not in rows:
                rows[j] = mask
                break
            mask ^= rows[j]
    free = sorted(set(range(len(order))) - rows.keys())
    assert len(rows) == 20176 and len(free) == 224
    coeff = [0] * len(order)
    for j, k in enumerate(free):
        coeff[k] = 1 << j
    for i, mask in sorted(rows.items(), reverse=True):
        mask >>= 1
        while mask:
            bit = mask & -mask
            coeff[i] ^= coeff[i + bit.bit_length()]
            mask ^= bit
    even = {2 * u: coeff[i] for i, u in enumerate(order)}
    odd = {
        2 * u + 1: reduce(xor, (even[2 * v] for v in ns), 0) for u, ns in homes.items()
    }
    basis = even | odd
    assert all(
        basis[u] == reduce(xor, (basis.get(v, 0) for v in ns), 0)
        for u, ns in peers.items()
    )
    return basis


def fit(basis, sites):
    # Row unknowns are free coefficients. Bit zero is the right-hand side.
    rows = {}
    for u in sites:
        mask = (basis[u] << 1) | 1
        while mask > 1:
            pivot = mask.bit_length() - 1
            if pivot not in rows:
                rows[pivot] = mask
                break
            mask ^= rows[pivot]
        if mask == 1:
            return None
    choice = 0
    for i, mask in sorted(rows.items()):
        if ((choice & (mask >> 1)).bit_count() + (mask & 1)) % 2:
            choice |= 1 << (i - 1)
    return choice


def main():
    archive = json.loads(gzip.decompress((FAR / "flights.json.gz").read_bytes()))
    peers = LAB["levels"]()
    path = LAB["trace"](archive["witnesses"]["16734"], peers)
    basis = binary_basis(peers)
    lo, hi = 3544, 4086
    sites = [0, *path[lo : hi + 1]]
    chosen = fit(basis, sites)
    assert chosen is not None
    charged = {u for u, b in basis.items() if (b & chosen).bit_count() % 2}
    assert set(sites) <= charged and len(charged) == 20308
    assert all(
        int(u in charged) == sum(v in charged for v in row) % 2
        for u, row in peers.items()
    )
    assert [i for i, u in enumerate(path) if u == 39936] == [3814, 3816]
    assert len(set(path[lo : hi + 1])) == 238
    assert fit(basis, [0, *path[lo - 1 : hi + 2]]) is None
    print(
        "224 independent parities. One with 20,308 charged registers"
        " agrees at observer 0 and on working positions 3544 through 4086."
        " No such parity agrees on 3543 through 4087."
    )


if __name__ == "__main__":
    assert __debug__
    main()
