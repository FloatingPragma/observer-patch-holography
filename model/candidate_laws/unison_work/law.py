"""An electric work comparison. The final law remains open."""

import numpy as np
from ..unison_induction.law import execute
from ..unison_induction.records import verify_delivery
from ..unison_induction.slot import Induction, phase
from ..unison_loom.connection import H


class Work(Induction):
    law = "unison_work"
    charges = {"minus": -1, "plus": 1, "neutral": 0}

    def transfer(self, incoming, outgoing):
        final = phase(outgoing, self.q)

        def amplitudes(k, side, local, original, opposite, change):
            # The electric phase of this link belongs between half transfers.
            # Remove its outgoing factor here because close() applies it
            # to every link. A blocked crossing gets the normal close.
            u = incoming[k] if side == 1 else incoming[k].conjugate()
            v = final[k] if side == 1 else final[k].conjugate()
            ratio = np.exp(0.5j * H * change)
            return (
                local * 0.5 * (1 - v.conjugate() * u * ratio),
                0.5j * local * (v * ratio.conjugate() + u),
            )

        return amplitudes


def settle(level, seed, arm="minus", forward=None, fixture=None):
    return execute(Work, level, seed, arm, forward, fixture, None if fixture is None else fixture.coil)


def receive(sample, arm, homes=(0, 6)):
    return verify_delivery(sample, Work.law + "_" + arm, homes)
