"""A coherent flag and a second guide question built from neutral v4 turns."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import screen_return as s

OUT = Path(__file__).with_suffix(".json")
# Each entry names the left end of one adjacent turn in chronological order.
CONJUGATOR = "0120121201202"
ERROR = 1 / 8192


def route(i, j):
    """Turn on i,j and restore all intervening holders, on an open path."""
    i, j = sorted((i, j))
    assert i < j
    pre = [e for e in range(i, j - 1) for _ in range(2)]
    return pre + [j - 1] + pre[::-1]


def inverse(word):
    return [e for e in word[::-1] for _ in range(3)]


def block():
    a = [0, 2]
    b = route(0, 2) + route(1, 3)
    # C = A B A* B*, applied from the right.
    c = inverse(b) + inverse(a) + b + a
    roots = [[0], [1], route(0, 2)]
    k = [e for digit in CONJUGATOR for e in roots[int(digit)]]
    return c, inverse(k) + c + k + c


def placements(n, k):
    return list(combinations(range(n), k))


def run(n, k, word, amplitude=None):
    """All placements, including leakage. A single active contact per write."""
    seats = placements(n, k)
    index = {a: j for j, a in enumerate(seats)}
    flips = {}
    v = np.eye(len(index), dtype=complex) if amplitude is None else amplitude.copy()
    for e in word:
        if e not in flips:
            swap = {e: e + 1, e + 1: e}
            flips[e] = [index[tuple(sorted(swap.get(i, i) for i in a))] for a in seats]
        v = s.A * v + s.B * v[flips[e]]
    return v


def check_block():
    c, half = block()
    edges = placements(4, 2)
    b = np.zeros((4, 6))
    for j, pair in enumerate(edges):
        b[list(pair), j] = 1
    p = np.eye(6) - b.T @ np.linalg.solve(b @ b.T, b)
    turn = run(4, 2, c)
    h = run(4, 2, half)
    m = run(4, 2, half * 2)
    return dict(
        half_trace=float(np.trace(h @ p).real),
        commutator_trace=float(np.trace(turn @ p).real),
        lower_error=max(
            float(
                np.linalg.norm(run(4, k, half * 2) - np.eye(len(placements(4, k))), 2)
            )
            for k in (0, 1)
        ),
        error=float(np.linalg.norm(m - (np.eye(6) - 2 * p), 2)),
        conjugator=CONJUGATOR,
        writes=len(half) * 2,
    )


def had(i, j):
    """Letters at pairs i,i+1 and j,j+1. Applies exp(-i pi/4) H on them."""
    return [j] + route(i, j) + route(i + 1, j + 1) + [j]


def phase(i, j):
    """Two letters in the same order as the local four-holder experiment."""
    slots = [i, i + 1, j, j + 1]
    return [t for a in block()[1] * 2 for t in route(slots[a], slots[a + 1])]


def flag_program():
    h = had(0, 2) + had(4, 6) + had(8, 10)
    return h + [6] * 3 + phase(2, 6) + phase(6, 10) + h


def ready():
    # Local sharp starts at 1. Keep both 0,2 empty then route 1,3 to 0,1.
    v = run(4, 1, [1, 0, 2], np.eye(4, dtype=complex)[:, 1])
    v[[0, 2]] = 0
    v = run(4, 1, [0, 0, 2, 2, 1, 1], v)
    a = np.zeros(12, complex)
    a[:4] = a[4:8] = a[8:] = v
    return np.array(
        [
            np.prod(a[list(p)]) if {i // 4 for i in p} == {0, 1, 2} else 0j
            for p in placements(12, 3)
        ]
    )


def output():
    """The first sharp read is on the flag only. Keep each seat separately."""
    v = run(12, 3, flag_program(), ready())
    good = np.zeros((4, 4, 4), complex)
    other = 0.0
    for p, a in zip(placements(12, 3), v, strict=True):
        i, j, k = p
        if i < 4 <= j < 8 <= k:
            good[j - 4, i, k - 8] = a
        else:
            other += abs(a) ** 2
    return good, float(other)


def pilot(tap, odd):
    # Two seats per guide site. Seat 0,1 carry the parked letter.
    a = 2 + 2 * tap
    word = had(a, a + 2)
    if odd:
        # Split first into 0 and 2, then into 0,1 and 2,3. Negate 2,3.
        word = (
            had(a, a + 4)
            + had(a, a + 2)
            + had(a + 4, a + 6)
            + [a + 4] * 2
            + [a + 6] * 2
        )
    return word


def analyze(n, odd, quadrature):
    """One mark in a duplicated path. Read reference, signal or any other exit."""
    size, tap = s.field.geometry(n + 1)
    num = 2 + 2 * size
    a = 2 + 2 * tap
    b = [0, 1, a, a + 1]
    v = np.eye(num, dtype=complex)[:, b]
    word = pilot(tap, odd)
    v = run(num, 1, word, v)
    # Permute interleaved seats into two contiguous copies by full swaps,
    # sweep both in parallel, then undo the permutation. Index by original seat.
    for _ in range(n):
        for shift in (0, 1):
            y = v[2:].reshape(size, 2, 4)[shift : size - shift].reshape(-1, 2, 2, 4)
            y[:] = s.A * y + s.B * y[:, ::-1]
    v = run(num, 1, inverse(word), v)
    local = ([a] if quadrature else []) + had(0, a)
    v = run(num, 1, local, v)
    return [v[[0, 1]], v[[a, a + 1]], np.delete(v, b, axis=0)]


def trial(n, forget=False):
    left, right = [analyze(n, False, q) for q in (False, True)], analyze(n, True, False)
    good, other = output()
    # Columns are positive product, negative product, or at least one miss.
    joint = np.zeros((2, 3))
    for seat, v in enumerate(good):
        r = seat // 2
        # Optional destructive query of each left seat, retaining every answer.
        histories = [np.eye(4)[:, i, None] * v for i in range(4)] if forget else [v]
        for u in histories:
            for j, x in enumerate(left[r]):
                for k, y in enumerate(right):
                    col = 2 if 2 in (j, k) else j ^ k
                    joint[r, col] += np.linalg.norm(x @ u @ y.T) ** 2
    return dict(
        joint=joint.tolist(),
        other=other,
        failed_preparation=7 / 8,
        signed=(16 * (joint[:, 0] - joint[:, 1])).tolist(),
    )


def report():
    return dict(
        block=check_block(),
        flag_writes=len(flag_program()),
        one_sweep=trial(1),
        erased=trial(1, True),
        zero_delay=trial(0),
        longer_delay=trial(2),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
