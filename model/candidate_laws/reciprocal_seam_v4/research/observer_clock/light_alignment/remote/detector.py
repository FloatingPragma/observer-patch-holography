"""Distinguish four static voltages with three sign comparisons at one aperture."""

from math import pi, sqrt

import numpy as np

from ..joint_price import bath

WIDTH = 4096
DRAWS = 12
LAST = DRAWS*(WIDTH-1)
# The mean field energy just before the probe is bounded by the total price.
CEILING = .25


def pulse(theta, width=WIDTH, draws=DRAWS):
    """Complex response of the sum of independent, uniformly timed visits."""
    theta = np.asarray(theta)
    # The closed form is used on the certified positive band. Keep zero exactly.
    return (np.exp(.5j*(width-1)*theta)*np.sinc(.5*width*theta/pi)
            /np.sinc(.5*theta/pi))**draws


def settings(book, fields=1):
    """Use the most widely separated candidates at each stage."""
    y = np.asarray(book, float)
    if y.shape != (4, 2) or not np.isfinite(y).all() or np.any(y[:, 1] < y[:, 0]):
        raise ValueError("Four calibrated intervals required")
    centres = y.mean(axis=1)
    order = np.argsort(centres)
    if np.min(y[order[1:], 0]-y[order[:-1], 1]) <= 0:
        raise ValueError("Voltage labels overlap")
    factor = pi/(2*np.min(np.diff(centres[order])))
    if factor/WIDTH > 2*bath.CHI*bath.J:
        raise ValueError("The reference pulse is too short to resolve these readings")
    # Include phase rounding in the same bound as the voltage calibration.
    delta = factor*max(abs(y-centres[:, None]).flat)+1e-8
    if fields not in (1, 2):
        raise ValueError("Use the common field or its two-copy control")
    leakage = factor*sqrt(fields*.5/bath.CHI)*(40/WIDTH)**DRAWS
    field_error = leakage*(sqrt(20*CEILING)+sqrt(20*CEILING+1))
    return dict(order=order.tolist(), volts=centres.tolist(), factor=factor,
                error=3*(delta**2+field_error), terminal_heat=6*leakage**2,
                peak_heat=2*fields/bath.CHI*(factor/WIDTH)**2)


def transfer(config, sharp):
    """Rows are actual placements and columns are the records returned by the reader."""
    y = np.asarray(config["volts"])
    states = np.asarray(sharp, float)
    if states.shape != (4,):
        raise ValueError("Supply the four actual probe means")
    channel = np.zeros((4, 4))

    def compare(indices, prob):
        a, b = indices[0], indices[-1]
        if a == b:
            channel[:, a] += prob
            return
        angle = pi*(states-y[a])/(2*(y[b]-y[a]))
        # Positive sign rules out b. A negative sign rules out a.
        compare(indices[:-1], prob*np.cos(angle)**2)
        compare(indices[1:], prob*np.sin(angle)**2)

    compare(config["order"], np.ones(4))
    return channel
