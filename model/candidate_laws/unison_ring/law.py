"""Preserve fair contacts while keeping central circulation finite."""

import numpy as np
from ..unison_loom import law
from ..unison_loom.balance import design, loops
from ..unison_loom.connection import Mesh, H, Y, central, drift
from ..unison_spindle.law import Spindle

PERIOD = 12 * np.pi / H


class Ring(Mesh):
    def __init__(self, info):
        super().__init__(info)
        self.C = loops(info, design(info)[0])
        self.degree = abs(self.C).sum(0)

    def reduce(self, y):
        turns = np.rint((self.C.T @ y) / (2 * PERIOD * self.degree))
        return self.C @ turns

    def step(self, u, e, flux, gradient=None):
        if gradient is None:
            gradient = self.force(u)
        new = e + flux[:, None, None] * Y - H * gradient
        correction = self.reduce(central(new))
        new -= PERIOD * correction[:, None, None] * Y
        return u @ drift(new), new


def settle(level, seed, *, draws=None, service=None):
    return law.simulate(
        level,
        seed,
        exchange=Spindle,
        hand_stream=638,
        collider=service,
        draws=draws,
        mesh_type=Ring,
    )
