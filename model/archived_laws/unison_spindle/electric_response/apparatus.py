"""Separate construction. Feed back one sign and intervene once on the field."""
from dataclasses import dataclass

import numpy as np

from ...unison_loom.connection import Y


@dataclass(frozen=True)
class Experiment:
    feedback: bool
    polarity: int

    def __post_init__(self):
        if type(self.feedback) is not bool or self.polarity not in (-1, 0, 1):
            raise ValueError('unknown electric instrument')

    def bias(self, previous):
        """One unit of half-contrast, with the sign of the preceding close."""
        return np.sign(previous) if self.feedback else 0

    def pulse(self, mesh):
        """One oriented circulation per corner, after the first drift."""
        drive = np.zeros(len(mesh.ends), int)
        for _, edges, backwards in mesh.rings:
            np.add.at(drive, edges, np.where(backwards, -1, 1))
        return self.polarity * drive[:, None, None] * Y
