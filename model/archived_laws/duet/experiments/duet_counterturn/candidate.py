"""Duet Counterturn. An experimental law on L0. The final law remains open."""

from math import pi
import numpy as np
from ... import candidate as duet

NAME = "duet_counterturn"


class Counterturn(duet.ExponentialRepair):
    """Conjugate one of the two ready amplitudes at each signed load.

    The projector is a classical function of the reported turns. It is
    transported with the sign, independently of the ray and its outcomes.
    """

    def __init__(self, loads, mesh, divergence, cycles):
        super().__init__(loads, mesh, divergence, cycles)
        first = (duet.FRAME.conj().T @ duet.ports.Q[1] @ duet.FRAME)[3:, 3:]
        self.axes = np.tile(first, (mesh.n, 1, 1))
        self._homes = ()

    def measure(self, spec, probabilities, choices, rng, recorded):
        i, p = super().measure(spec, probabilities, choices, rng, recorded)
        if choices[0] == "ready" and i == 0:
            home = self._homes[len(spec) - 1]
            charge = self.load[home] - 1
            if charge:
                # The native method applies its scalar ready amplitude just
                # after this hook. The two operations commute on the doublet.
                _, (yes, _) = self.readiness_amplitudes(self.store_levels(home))
                projector = self.axes[home]
                if charge < 0:
                    projector = np.eye(2) - projector
                v = self.hands[home, 3:]
                v += (yes[3].conjugate() / yes[3] - 1) * (projector @ v)
        return i, p

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        homes = self.actors(event)
        self._homes = homes
        try:
            row, reply = super().compare(
                event, rng, recorded_choices, analyser_override
            )
        finally:
            self._homes = ()
        if event.kind == "load" and row["outcome"] in ("odd", "quiet"):
            for j, h in enumerate(homes):
                if row["before"]["load"][j] == 1:
                    continue
                destination = h if self.load[h] != 1 else homes[1 - j]
                sense = (1 - 2 * j) * (2 * event.choice - 1)
                u = duet.pulse(row["port"], sense * pi / 6)[3:, 3:]
                self.axes[destination] = u @ self.axes[h] @ u.conj().T
        return row, reply
