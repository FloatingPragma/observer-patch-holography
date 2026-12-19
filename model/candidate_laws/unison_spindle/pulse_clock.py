"""An unperformed comparison of opposite central pulses at an even Spindle home."""
import json
from math import cos, log, pi, sin, sqrt

from flint import arb, ctx
import numpy as np

from . import action_clock, shell_flight

STRENGTH = 128
TRIALS = 16384
THRESHOLD = .32
ANGLES = np.array([0., pi, -pi/2, pi/2])


def rotation(c, action, gain=None, amplitude=STRENGTH):
    """Relative phase between first and fourth components for one pulse triple."""
    if gain is None:
        gain = c
    return (5/18)*(2*gain-c)*amplitude**2*action


def forecast(c, action, reference, characteristic, gain=None):
    """Coherences for reference, positive and negative triples."""
    if abs(reference) > 1 or abs(characteristic) > 1:
        raise ValueError("invalid visibility")
    shifted = np.exp(1j*rotation(c, action, gain))
    return reference*np.array([1., shifted*characteristic, shifted*characteristic.conjugate()])


def readout(plus):
    """Extract the invariant from four frequencies on each of the three arms."""
    if plus.shape != (3, 4) or not np.all((0 <= plus) & (plus <= 1)):
        raise ValueError("expected three sets of four plus frequencies")
    z = plus @ np.array([1., -1., 1j, -1j])
    ref, pos, neg = z/np.maximum(abs(z), 1.)
    return float((pos*neg*ref.conjugate()**2).imag)


def decision():
    """Compare the public phase to the active L2 dipole bound without choosing q."""
    data = action_clock.report()
    limit = data["bounds"]["quiet"]["caps"][2]
    angle = data["bands"]["L2_1"]["angle"]
    c = cos(angle)
    geometry = [shell_flight.calibration(key) for key in shell_flight.KEYS]
    if not (all(r["chord"] > .16 for r in geometry) and limit < .05468):
        raise ValueError("outside the recorded calibration")
    with ctx.workprec(192):
        delay = 46*arb(1800).asinh()/7500
        if not delay > arb(1)/20:
            raise ArithmeticError("low rate may fit")
    noise = 8*sqrt(log(24/.01)/TRIALS)
    # Allow up to 0.005 calibration error in the middle coefficient.
    factor = 5*(c+.01)*STRENGTH**2/54
    ceiling = 2*pi*factor*limit/(THRESHOLD-noise)
    fixed = 1/(6*1024)
    signal = (9/16)*sin(2*rotation(c, fixed))
    return dict(angle=angle, c=c, quiet=limit, sample_error=noise, ceiling=ceiling,
                fast=2*pi*factor*limit/7500, reference_floor=signal, delay=float(delay),
                public_turns=ceiling*log(3)/(4*pi*pi), trials=12*TRIALS)


if __name__ == "__main__":
    print(json.dumps(decision(), indent=2, allow_nan=False))
