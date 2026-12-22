"""Exchange all three recoil readings in a common frame using the same two meters."""

import math
from pathlib import Path
import sys
import numpy as np
from ...unison_aperture import law as base
from ...unison_rail import law as rail
from ...unison_return_field.replay import release
from ...unison_tally.meters import require
from ..corner import law as corner
from ..law import COLUMNS
from ..corner.release import settings

LAW = "Unison Anvil transverse"
PILOT = ((1, 127192), (2, 129193))


def rest_reversal(A, B, E, F):
    """Independently boost into the frame of the sum, reverse, and boost back."""
    total = A + B
    size = math.sqrt(total @ total)
    if size == 0:
        return -A, -B
    u = total / size
    y = math.atanh(size / (E + F))
    c, s = math.cosh(y), math.sinh(y)

    def one(a, e):
        along = a @ u
        rest = along * c - e * s
        mass_energy = e * c - along * s
        return -a + (along + mass_energy * s - rest * c) * u

    return one(A, E), one(B, F)


def exchange(A, B, f, g, R, x, check):
    """R expresses the second instrument's channels in the first one's basis."""
    b = R @ B
    E = math.sqrt(f + A @ A)
    F = math.sqrt(g + b @ b)
    P = A + b
    T = E + F
    if f == g:
        first, second = b, A.copy()
    else:
        delta = (f - g) / (T * T - P @ P)
        first = b + delta * P
        second = A - delta * P
    if check:
        a0, b0 = rest_reversal(A, b, E, F)
        require(
            max(abs(first - a0).max(), abs(second - b0).max()) < 1.0e-9, "rest reversal"
        )
    h = first[x] - A[x]
    w = math.sqrt(f + first @ first) - E
    require(abs(F - w - math.sqrt(g + second @ second)) < 1.0e-9, "transfer power")
    A[:] = first
    B[:] = R.T @ second
    return h, w


class Field(corner.Field):
    def run(self, flux, background):
        self.obs = np.zeros((len(self.home), 3, COLUMNS[self.mode]))
        for i, j, x, y in self.service:
            h, w = exchange(
                self.body[i],
                self.body[j],
                self.mass2[i],
                self.mass2[j],
                self.edges[x, y],
                x,
                self.check,
            )
            self.obs[i, x, 7:9] = h, w
            self.obs[j, y, 7:9] = h, -w
        current = self.absorbed.copy()
        changed = rail.Field.run(self, flux, background)
        self.emit((self.absorbed == current) & (current > 0))
        return changed


def trial(name, level, seed, arm, service=None, reverse=False):
    return base.trial(name, level, seed, arm, service, reverse, apparatus=Field)


def run(root, ld, book, *, control):
    root.mkdir(exist_ok=True, parents=True)
    for level, seed in book:
        print(level, seed, flush=True)
        release(root / f"cross-{seed}", ld, LAW, settings(level, seed), trial)
        if control:
            release(
                root / f"axial-{seed}",
                ld,
                corner.LAW,
                settings(level, seed),
                corner.trial,
            )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), PILOT, control=False)
