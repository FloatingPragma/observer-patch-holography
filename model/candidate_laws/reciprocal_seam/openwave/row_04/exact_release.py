"""Attach WeakRelease.lean's Gram, singlet and aligned-frame premises to v3."""

from itertools import product

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from .free_meter import effects


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify():
    ports = range(len(LOADS))
    columns = {(a, b): charged_write(a, b) for a, b in product(ports, repeat=2)}
    labels = sorted(set().union(*columns.values()))
    stages = sp.SparseMatrix(len(labels), len(columns), {
        (row, col): column[label]
        for col, column in enumerate(columns.values())
        for row, label in enumerate(labels) if label in column
    })
    check(stages.H * stages == sp.eye(len(columns)), "Blank-seam Gram matrix differs")
    for (left, right), column in columns.items():
        contrast = LOADS[left] - LOADS[right]
        check(all(label[1] == contrast for label in column),
              "A written collar disagrees with the input contrast")

    half = sp.Rational(1, 2)
    for a, b in ((VACANT, DOUBLE), (DOUBLE, VACANT)):
        contrast = LOADS[a] - LOADS[b]
        expected = {}
        for coin in (0, 1):
            expected[coin, contrast, WEAK_UP, WEAK_DOWN] = half
            expected[coin, contrast, WEAK_DOWN, WEAK_UP] = -half
        check(columns[a, b] == expected, "Strict write differs from the singlet columns")

    # Rows of each basis change are the negative and positive analyzer bras.
    # A frame acts only on the two weak levels. Every other level has outcome 0.
    frames = (
        sp.Matrix([[1, -1], [1, 1]]) / sp.sqrt(2),
        sp.Matrix([[1, sp.I], [1, -sp.I]]) / sp.sqrt(2),
        sp.Matrix([[0, 1], [1, 0]]),
    )
    embedding = sp.eye(len(LOADS))[:, [WEAK_UP, WEAK_DOWN]]
    outside = sp.eye(len(LOADS)) - embedding * embedding.H
    for axis, frame, registered in zip("XYZ", frames, effects(), strict=True):
        check(sp.Abs(frame.det()) ** 2 == 1, f"Uncalibrated {axis} frame")
        bras = frame * embedding.H
        ideal = (bras[0, :].H * bras[0, :], outside, bras[1, :].H * bras[1, :])
        for exact, effect in zip(ideal, registered, strict=True):
            # The effects contain only 0, 1, ±1/2 and ±i/2, all exactly
            # representable by the executable's complex floating-point arrays.
            check(np.array_equal(np.array(exact, dtype=complex), effect),
                  f"Registered {axis} detector differs from its exact effect")


if __name__ == "__main__":
    verify()
    print("Verified 49 write columns, both strict orientations and all nine local meter effects.")
