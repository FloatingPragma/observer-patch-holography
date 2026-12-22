"""Integer comparison repair and a common announced delay at each home."""

from functools import cache
from itertools import combinations

import numpy as np

from ..candidate import Gradient
from ..run import layout


@cache
def paths():
    """Oriented boundaries of three faces in a path on the dual graph."""
    _, _, c = layout()
    gram = c.T @ c
    result = []
    for i, middle in enumerate(c.T):
        for j, k in combinations(np.flatnonzero(abs(gram[i]) == 1), 2):
            if gram[j, k]:
                continue
            boundary = middle - gram[i, j] * c[:, j] - gram[i, k] * c[:, k]
            assert boundary @ boundary == 11
            result.append(((int(j), i, int(k)), boundary))
    return result


class Aligned(Gradient):
    parts = 300

    def __init__(self, loads):
        super().__init__(loads, *layout())
        self.posted = np.zeros(20, np.int64)

    def readiness_prices(self, home, store_levels):
        amount = int(self.posted[home])
        return [(n + amount / self.parts, m) for n, m in store_levels], dict(
            posted=amount
        )

    def clear(self, approve, order):
        """One publication with no intervening changes of load or reserve."""
        order = tuple(order)
        if sorted(order) != list(range(self.cycles.shape[1])):
            raise ValueError("Expected a complete face sweep")
        changes = []
        while True:
            while True:
                start = self.work.copy()
                for face in order:
                    approve(face)
                if np.array_equal(start, self.work):
                    break
            for names, b in paths():
                value = int(b @ self.work)
                if abs(value) > 5:
                    self.work -= np.sign(value) * b
                    changes.append([*names, value])
                    break
            else:
                break
        if np.any(self.cycles.T @ self.work):
            raise ValueError("Unresolved circulation")
        # Update from the three neighbours' previous reports. Each edge carries
        # its own orientation. No Laplacian inverse enters this construction.
        delay = np.zeros_like(self.posted)
        for _ in range(len(delay) - 1):
            old = delay.copy()
            for f, (i, j) in zip(self.work, self.mesh.pair, strict=True):
                delay[i] = max(delay[i], old[j] + f)
                delay[j] = max(delay[j], old[i] - f)
            if np.array_equal(old, delay):
                break
        if min(delay) != 0 or np.any(self.divergence.T @ delay != self.work):
            raise ValueError("Inconsistent clocks")
        self.posted[:] = delay
        return changes
