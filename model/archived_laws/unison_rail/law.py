"""Restrict a turn to transmission or reflection on the charge alone."""

from pathlib import Path
import sys
import numpy as np
from ..unison_aperture.watch import law as watch
from ..unison_aperture import law as base_law
from ..unison_return_field.replay import release

LAW = "Unison Rail"
WIDTH = watch.WIDTH
PANELS = watch.PANELS


def settings(panel):
    return [dict(level=l, seed=s, arm="axial") for l, s in PANELS[panel]]


def route(inputs):
    # The two bright outputs must be different for a unitary away from a tie.
    # On a tie keep the input port.
    swapped = np.abs(inputs[:, 1, 0]) > np.abs(inputs[:, 0, 0])
    out = np.broadcast_to(np.eye(2), inputs.shape).copy()
    out[swapped] = np.eye(2)[::-1]
    return out


class Field(watch.Field):
    def capture(self, codes, turns):
        super().capture(codes, turns)
        self.turns = turns.copy()
        inputs = turns[:, 3:, 3:]
        self.turns[:, 3:, 3:] = route(inputs)
        if self.check:
            # Maximize the sum of transmitted intensities for both inputs.
            gain = np.abs(inputs) ** 2
            diff = (gain[:, 0, 0] + gain[:, 1, 1]) - (gain[:, 0, 1] + gain[:, 1, 0])
            choice = self.turns[:, 3, 3].real
            if np.any((2 * choice - 1) * diff < -1e-10):
                raise ArithmeticError("output preference")


def trial(name, level, seed, arm, service=None, reverse=False):
    if arm != "axial":
        raise ValueError("the brake must preserve the two directions")
    return base_law.trial(name, level, seed, arm, service, reverse, apparatus=Field)


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
