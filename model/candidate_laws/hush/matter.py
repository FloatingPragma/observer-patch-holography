"""The stocks of the Hush law: v5's fair repair on a fully enrolled sphere, run to rest.

Loads 0, 1, 2; seven labels with the charges of the reciprocal seam law (in thirds
of e): vacancy 0, colour singles +1, +1, +1, upper weak 0, lower weak -3, double -3.
A contact compares loads. Equal: nothing. A tie (|d| = 1): a fair coin decides
whether the two stocks stay or change places whole. A strict pair (|d| = 2): the
double and the vacancy become the weak singles (4, 5) or (5, 4), each with
probability 1/2. The seam's left end (its from-cell) writes E' = E + q(new) - q(old),
so the outward readings minus the charge of every cell never change (Gauss).

Every round serves every contact once, in the order of sealed ballots; contacts
that share no cell commute, so a round is a sequence of release sets (matchings).
A sphere is at rest when no contact can change anything: every load is 1.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .sphere import Sphere

LOAD = np.array([0, 1, 1, 1, 1, 1, 2])
Q = np.array([0, 1, 1, 1, 0, -3, -3])  # thirds of e


def release_sets(S: Sphere, rng: np.random.Generator):
    """Sealed ballots per cell; contacts ordered by (larger ballot, smaller ballot),
    each contact joins the earliest set after every earlier contact that shares a cell."""
    ballot = rng.permutation(S.cells)
    a, b = S.seam_cells[:, 0], S.seam_cells[:, 1]
    hi, lo = np.maximum(ballot[a], ballot[b]), np.minimum(ballot[a], ballot[b])
    order = np.lexsort((-lo, -hi))
    last = np.full(S.cells, -1)
    layer = np.empty(S.seams, np.int64)
    for s in order:
        k = max(last[a[s]], last[b[s]]) + 1
        layer[s] = k
        last[a[s]] = last[b[s]] = k
    return [np.flatnonzero(layer == k) for k in range(layer.max() + 1)], ballot


def balanced_preparation(S: Sphere, rng: np.random.Generator, share: float = 1 / 7):
    """Equal numbers of doubles and vacancies (about share each), singles with uniform labels."""
    n = S.cells
    k = int(round(share * n))
    lab = rng.integers(1, 6, size=n)
    pick = rng.permutation(n)
    lab[pick[:k]] = 6
    lab[pick[k : 2 * k]] = 0
    return lab


@dataclass
class Writes:
    """Seam writes: (round, seam, amount in thirds of e)."""

    rnd: list = field(default_factory=list)
    seam: list = field(default_factory=list)
    amount: list = field(default_factory=list)

    def arrays(self):
        return (np.array(self.rnd, np.int64), np.array(self.seam, np.int64),
                np.array(self.amount, float))


def repair_round(S: Sphere, lab: np.ndarray, sets, rng, E: np.ndarray, writes: Writes, rnd: int):
    """Serve every contact once. Returns the number of contacts that changed something."""
    changed = 0
    for idx in sets:
        a, b = S.seam_cells[idx, 0], S.seam_cells[idx, 1]
        la, lb = lab[a], lab[b]
        x, y = LOAD[la], LOAD[lb]
        d = x - y
        tie = np.abs(d) == 1
        strict = np.abs(d) == 2
        coin = rng.integers(0, 2, size=len(idx))
        # tie: left gets floor(s/2)+c; swap when that differs from x
        s = x + y
        swap = tie & ((s // 2 + coin) != x)
        new_a = np.where(swap, lb, la)
        new_b = np.where(swap, la, lb)
        # strict: (4,5) or (5,4)
        new_a = np.where(strict, np.where(coin == 0, 4, 5), new_a)
        new_b = np.where(strict, np.where(coin == 0, 5, 4), new_b)
        dq = Q[new_a] - Q[la]
        lab[a], lab[b] = new_a, new_b
        moved = dq != 0
        E[idx] += dq
        if moved.any():
            writes.rnd += [rnd] * int(moved.sum())
            writes.seam += idx[moved].tolist()
            writes.amount += dq[moved].tolist()
        changed += int((swap | strict).sum())
    return changed


def at_rest(lab):
    return bool((LOAD[lab] == 1).all())


def settle(S: Sphere, seed: int, max_rounds: int = 200000):
    """Run the stocks from a balanced preparation to rest. Returns labels, seam field,
    writes and the number of rounds."""
    rng = np.random.default_rng(seed)
    sets, ballot = release_sets(S, rng)
    lab = balanced_preparation(S, rng)
    lab0 = lab.copy()
    E = np.zeros(S.seams)
    W = Writes()
    gauss0 = S.D @ E - Q[lab]
    r = 0
    while not at_rest(lab) and r < max_rounds:
        repair_round(S, lab, sets, rng, E, W, r)
        r += 1
    assert np.allclose(S.D @ E - Q[lab], gauss0)
    return dict(lab0=lab0, lab=lab, E=E, writes=W, rounds=r, ballot=ballot, sets=sets)


def journal_versions(S: Sphere, observer: int, rounds: int):
    """Version r of a journal holds the first readings of the cells within r contacts:
    computed by copying from neighbours, one contact per round (consensus paper)."""
    held = np.zeros(S.cells, bool)
    held[observer] = True
    first = np.full(S.cells, -1)
    first[observer] = 0
    for r in range(1, rounds + 1):
        new = held.copy()
        new |= held[S.nb].any(1)
        first[new & ~held] = r
        held = new
    return first
