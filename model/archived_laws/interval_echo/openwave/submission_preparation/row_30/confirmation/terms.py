"""Frozen instrument settings and the separate exposed development arms."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np

A = Fraction(1, 8)
C = Fraction(65, 2)
MU = Fraction(1, 16)
SCOUT_STEPS = 2**17
SCOUT_STEP = 8
SCOUT_SHOTS = 2**19
RULER_SHOTS = 2**30
HELD_SHOTS = 2**52
FAMILY_LIMIT = 2**26
ALPHA = 0.01
TIMER = 2**26
TAG_HALF_WIDTH = Fraction(1, 100000)
GRID = 401
SIGNED_SOURCE_ERROR = 2**-31
BENCH_ERROR = 2**-36
LOW = (0.15, 0.50)
OUTER = (0.75, 0.95)
SIGNS = np.array([1, -1, -1, 1], dtype=np.int64)
BANKS = (
    "scout",
    "ruler",
    "clock",
    "coupling",
    "handoff",
    "centering",
    "time",
    "even",
    "odd",
)


@dataclass(frozen=True)
class Arm:
    index: int
    scale: int
    dimers: int
    kind: str
    development: bool

    @property
    def key(self):
        return f"{self.kind}_{self.scale}_{self.dimers}"

    @property
    def duty(self):
        return (
            Fraction(1) if self.kind == "reference" else 1 - Fraction(1, 2 * self.scale)
        )

    @property
    def coefficient(self):
        return C * Fraction(3, 4) if self.kind == "changed" else C

    @property
    def link_angle(self):
        return A * self.duty * self.coefficient / C

    def seed(self, bank):
        base = 30831700 if not self.development else 39831700
        return base + 100000 * self.scale + 1000 * self.index + BANKS.index(bank)


def arms(development):
    sizes = (
        ((1, 45), (1, 45), (2, 180)) if development else ((1, 64), (3, 144), (6, 576))
    )
    labels = ("reference", "native", "native", "changed", "changed")
    return tuple(
        Arm(index, scale, n, kind, development)
        for index, ((scale, n), kind) in enumerate(
            zip((*sizes, *sizes[1:]), labels, strict=True)
        )
    )


def sender_columns(n):
    return np.array([2 * (j * n // 9) + q for j in range(1, 9) for q in (0, 1)])
