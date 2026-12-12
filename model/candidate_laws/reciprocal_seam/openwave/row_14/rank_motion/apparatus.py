"""One measured nine-rank singlet through an extra site, retaining all signed currents."""

from functools import lru_cache
from itertools import combinations_with_replacement
from hashlib import sha256
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS as Q, swap_term
from ..triple_balance.measure import contract
from ..return_threshold.read import enroll
from ..return_threshold.lines import patterns

HERE = Path(__file__).resolve().parent
S = 36**2
D = 18 * S * 8
LENGTH = 9


def check(archive=None):
    m = enroll(archive)
    m["rim"] = m["rim"][-1:] + m["rim"][:-1]
    m["plan_sha256"] = sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    return m


@lru_cache(None)
def contractions(p):
    """Contact costs in eighteenths times S and sums of squared twice-flux."""
    words, idx, f, active, op, _, _ = contract(p)
    labels = np.array(words)[:, :9]
    totals = np.cumsum(np.array(Q)[labels], axis=1)
    assert np.all(totals[:, -1] == 3 * p)
    left = np.column_stack([np.zeros(len(labels), int), totals])
    contact = []
    for j in range(8):
        perm = np.arange(10)
        perm[j], perm[j + 1] = j + 1, j
        z = [idx[tuple(a)] for a in np.array(words)[:, perm]]
        contact.append(9 * (f.T @ (f - f[z])))
    assert np.array_equal(sum(contact), f.T @ op)
    # Each vacancy crosses one entire rank, regardless of its tag.
    # Flux is reported doubled to represent the half-third exactly.
    b = -3 * p
    seeds = []
    for word in patterns(9, p):
        prefix = np.r_[0, np.cumsum([Q[v] for v in word])]
        for k in range(10):
            w = word[:k] + (0,) + word[k:]
            flux = np.array([b + 2 * y for y in np.cumsum([Q[i] for i in w])])
            assert flux[-1] == b + 6 * p
            assert np.array_equal(
                np.diff(flux, prepend=b), 2 * np.array([Q[i] for i in w])
            )
            if sum(flux) == 0:
                seeds.append([list(w), flux.tolist()])
            if k < 9:
                x = swap_term(0, w[k + 1], int(flux[k]) / 2)
                assert (x.left, x.right, x.amplitude) == (w[k + 1], 0, 1)
                assert 2 * x.flux == b + 2 * prefix[k + 1]
    assert seeds
    return np.array(contact), (f * f).T, left, seeds


def prices(p, b2):
    contact, prob, left, _ = contractions(p)
    raw = prob @ ((b2 + 2 * left) ** 2)
    # First and last columns are outside the group.
    assert np.all(raw[:, 0] == S * b2 * b2) and np.all(
        raw[:, -1] == S * (b2 + 6 * p) ** 2
    )
    return contact, raw


def finite(p, a2, b2):
    """a2 and b2 are twice the relative dwell and twice the incoming reading."""
    costs, raw = prices(p, b2)
    out = np.zeros((30, 30), dtype=np.int64)
    for h in range(10):
        # Nine occupied suffix counters, one extra at the vacancy,
        # and the outward compensation leg at the first station.
        diag = a2 * (raw[:, 1:].sum(axis=1) + raw[:, h] + S * 36 * p)
        active = costs.sum(axis=0)
        walls = 1
        if 0 < h < 9:
            active = active - costs[h - 1]
            walls = 2
        block = 8 * active + np.diag(diag + 153 * 8 * S * walls)
        sl = slice(3 * h, 3 * h + 3)
        out[sl, sl] = block
        if h:
            prev = slice(3 * h - 3, 3 * h)
            out[prev, sl] = out[sl, prev] = np.eye(3, dtype=int) * (-D // 2)
    return out


def shapes(width):
    # Internal vacant counts between consecutive ranks.
    return [
        tuple(pool.count(j) for j in range(8))
        for n in range(width + 1)
        for pool in combinations_with_replacement(range(8), n)
    ]


def fibre(p, a2, width):
    """Fixed end pressures. The phase counts motion of the leftmost stock."""
    costs, raw = prices(p, -3 * p)
    positions = shapes(width)
    index = {g: i for i, g in enumerate(positions)}
    dim = 3 * len(index)
    base = np.zeros((dim, dim), dtype=np.int64)
    forward = np.zeros_like(base)
    for i, g in enumerate(positions):
        # Remove the equal empty-link price on every bond.
        excess = raw[:, 1:9] - raw[:, 0, None]
        core = sum(
            (c for j, c in enumerate(costs) if g[j] == 0), np.zeros((3, 3), dtype=int)
        )
        barriers = 2 + 2 * sum(y > 0 for y in g)
        sl = slice(3 * i, 3 * i + 3)
        base[sl, sl] = core * 8 + np.diag(
            a2 * (excess @ (np.array(g) + 1)) + 153 * 8 * S * barriers
        )
        for rank in range(9):
            # Count every rightward hop once. Its inverse is the left hop.
            target = list(g)
            if rank < 8:
                if not g[rank]:
                    continue
                target[rank] -= 1
            if rank > 0:
                target[rank - 1] += 1
            if tuple(target) not in index:
                continue
            j = index[tuple(target)]
            other = slice(3 * j, 3 * j + 3)
            op = forward if rank == 0 else base
            op[other, sl] -= np.eye(3, dtype=int) * (D // 2)
            if rank:
                op[sl, other] -= np.eye(3, dtype=int) * (D // 2)
    return base, forward
