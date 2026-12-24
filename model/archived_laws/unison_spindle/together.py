"""An extra local experiment for Spindle. No sign from this drive is archived."""
from math import pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ..chime import ports
from . import clock, law


def leakage(low):
    """One quiet home period with a constant port-0 drive of integrated strength pi."""
    z = low/pi
    d = (z-1/5)**2+24/25
    return (24/25)*sin(pi*sqrt(d)/2)**2/d


def full(low, pieces=None, port=0):
    """Compare one simultaneous operation with a product of separate kicks."""
    v = np.r_[ports.N[1], 0., 0.]
    turn, drive = -1j*low*law.G, 1j*pi*ports.H[port]
    if pieces is None:
        op = expm(turn+drive)
    else:
        if pieces < 1:
            raise ValueError("need a positive number of steps")
        op = np.linalg.matrix_power(expm(drive/pieces) @ expm(turn/pieces), pieces)
    return float(1-abs(v @ op @ v)**2)


if __name__ == "__main__":
    for periods in (1, 12):
        for n in (0, 1, 55, 79):
            x = periods*(clock.LOW+2*pi*n)
            print(periods, n, dict(together=leakage(x), check=full(x), separate=full(x, 1)))
