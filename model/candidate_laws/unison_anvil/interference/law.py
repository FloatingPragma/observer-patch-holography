"""Anvil interferometer on the existing two clock comparisons."""

import numpy as np
from pathlib import Path
import sys
from ...unison_tally.meters import require
from ...unison_aperture import law as base
from .. import law as anvil
from ...unison_return_field.replay import release

LAW = "Unison Anvil coherent"
ARMS = ("native", "blind", "circle", "double", "alternate", "grouped")
AXES = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
I = np.eye(2, dtype=complex)


def lift(u, v, check=False):
    A, B = (np.einsum("i,ijk->jk", x, AXES) for x in (u, v))
    T = ((I + B) @ (I + A) + (I - B) @ (I - A)) / 4
    w, _, h = np.linalg.svd(T)
    U = w @ h
    if check:
        cross = np.cross(u, v)
        other = (I - 1j * np.einsum("i,ijk->jk", cross, AXES)) / np.sqrt(2)
        require(np.max(abs(U - other)) < 1e-12, "lift")
        require(np.max(abs(U @ A @ U.conj().T - B)) < 1e-12, "bearing")
        return other
    return U


def rotor(x, y, arm, check=False):
    axes = np.eye(3)
    a, b, c = -axes[x], axes[y], axes[3 - x - y]
    U = lift(a, b, check)
    V = lift(a, c, check)
    p, q = U @ U, V @ V
    if arm in ("native", "blind"):
        return U
    if arm == "circle":
        return p @ p
    if arm == "double":
        return p @ p @ p @ p
    if arm == "alternate":
        return q @ p @ q @ p
    if arm == "grouped":
        return q @ q @ p @ p
    raise ValueError(arm)


def prefers_other(meter):
    s, r = meter[0], meter[2]
    # For the allowed settings the signed difference in units of
    # reference power is 0, ±2, ±2√2 or ±4. Place the threshold in the gap.
    if np.linalg.norm(s) == 0:
        raise ArithmeticError("missing reference")
    return (
        np.linalg.norm(s - r) ** 2 - np.linalg.norm(s + r) ** 2 > np.linalg.norm(s) ** 2
    )


def rotate(meter, A, R, check):
    # The probes both travel on the same pair of beams. Conjugate only
    # the test pair, leaving the other available for interference.
    s, r = meter[2:]
    H = A.conj().T
    if check:
        E = np.sum(abs(A) ** 2, axis=1)
        V = H / E[None, :]
        s[:] = A @ R @ V @ s
        r[:] = V.conj().T @ R @ H @ r
    else:
        s[:] = A @ R @ np.linalg.solve(A, s)
        r[:] = np.linalg.solve(H, R @ (H @ r))


class Field(anvil.Field):
    def __init__(self, info, name, arm, check, ends):
        super().__init__(info, name, "three", check, ends, mode="release")
        self.arm = arm
        self.lifts = {
            (i, j): rotor(i, j, arm, check)
            for i in range(3)
            for j in range(3)
            if i != j
        }

    def crossing(self, i, j, dest, q, a, b):
        powers = super().crossing(i, j, dest, q, a, b)
        if powers is not None:
            x, y = map(self.home[j].index, (i, dest))
            self.pending_turn = self.lifts[x, y] @ self.pending_turn
        return powers

    def move(self, pulse):
        self.pending_turn = I
        k, _ = self.ind[pulse[0], pulse[1]]
        prior = self.turns[k, 3:, 3:].copy()
        override = k in self.attempt or self.control[k, 0] == 3
        flip = not override and self.arm != "blind" and prefers_other(self.active)
        if flip:
            self.turns[k, 3:, 3:] = prior[::-1]
        result = super().move(pulse)
        if flip:
            self.turns[k, 3:, 3:] = prior
        # A change in the initial coordinates commutes with every
        # intervening common turn and gain. Apply the product once.
        if result is not None and self.pending_turn is not I:
            rotate(self.active, result[4], self.pending_turn, self.check)
        return result


def trial(name, level, seed, arm, service=None, reverse=False):
    return base.trial(name, level, seed, arm, service, reverse, apparatus=Field)


PANELS = {
    "pilot": anvil.PANELS["pilot"],
    **{f"test{i}": [booking] for i, booking in enumerate(anvil.PANELS["test"])},
}


def settings(panel):
    arms = ARMS if panel == "pilot" else ARMS[:2]
    return [dict(level=l, seed=s, arm=a) for l, s in PANELS[panel] for a in arms]


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
