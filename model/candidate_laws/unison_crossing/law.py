"""An alternative to the single transfer gate. The final law remains open."""

from ..unison_induction.law import execute
from ..unison_induction.records import verify_delivery
from ..unison_induction.slot import Induction, phase


class Crossing(Induction):
    law = "unison_crossing"
    moving_hold = True
    charges = {"minus": -1, "plus": 1, "neutral": 0, "idle": -1, "frozen": -1}

    def transfer(self, incoming, outgoing):
        """Two balanced exchanges, with the local pulse and hold in between."""
        final = incoming if self.arm == "frozen" else phase(outgoing, self.q)

        def amplitudes(k, side, local, original, opposite, change):
            # For the reverse crossing both link factors are conjugated.
            a = incoming[k] if side == 1 else incoming[k].conjugate()
            b = final[k] if side == 1 else final[k].conjugate()
            via = original * a * opposite
            return (local - b.conjugate() * via) / 2, 0.5j * (b * local + via)

        return amplitudes


def settle(level, seed, arm="minus", forward=None, fixture=None):
    coil = None if fixture is None else fixture.coil
    return execute(Crossing, level, seed, arm, forward, fixture, coil)


def receive(sample, arm, homes=(0, 6)):
    return verify_delivery(sample, Crossing.law + "_" + arm, homes)
