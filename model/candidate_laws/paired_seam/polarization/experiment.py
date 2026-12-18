"""Finite probabilities for reset contrasts, including the clock at the launcher."""

from math import pi, sqrt

from scipy.sparse import eye, kron

from ..cell import weights
from ..wilson.axes import pulses
from ..wilson.source import X, Z
from .readout import read
from .selection import select

REFERENCE_STEP = 0.10
REFERENCE_TURNS = 49
SIGNAL_STEP = 0.045
SIGNAL_TURNS = 16


def contrasts(law, t, label, block, *, origin=0, step=SIGNAL_STEP, turns=SIGNAL_TURNS,
              tilt=(0.4, -0.6, 0.1), clock="colour"):
    """Difference between filling and emptying one launch mode in a uniform sector."""
    k = weights()[clock][0]
    b = law.matter(t, block, [label] * (t.shape[0] // 2))
    if (3 * step * sqrt(k**2 + 1) >= pi / 2 or
            step * float(abs(b).sum(axis=1).max()) >= pi / 2):
        raise ValueError("Release too long for the frequency bounds")
    # The clock is an independent detector. Tensoring it with the difference
    # vector computes both sets of probabilities in one propagation.
    joint = (kron(eye(2), b) + kron(k * Z + X, eye(b.shape[0]))).tocsr()
    return pulses(joint, tilt=tilt, step=step, turns=turns, origin=origin, bisectors=False)


def compare(g, t, law, *, origin=0, error=1e-7):
    result = select(g, t, law)
    # After clearing every counter the transport is identical in both blocks.
    reference = contrasts(law, t, 0, "colour", origin=origin, turns=REFERENCE_TURNS,
                          step=REFERENCE_STEP, tilt=(-0.1, 0.7, 0.3))
    panels = {}
    for block in law.blocks():
        active = contrasts(law, t, result.magnitude, block, origin=origin)
        measurement = read(active, reference, error)
        panels[block] = {"active": active, "measurement": measurement}
    return {"selection": result, "origin": origin, "absolute_error": error,
            "erased": reference, "blocks": panels}
