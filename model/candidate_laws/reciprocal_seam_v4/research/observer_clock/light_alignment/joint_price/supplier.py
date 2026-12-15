"""A separate energy-conserving source with a calibrated continuous work register."""

from math import ceil, floor

import numpy as np

from . import bath, meters

UNIT = bath.CHI
BIN = UNIT/2**26
WIDTH = 16*bath.G


def switch(amplitudes, increments, credit):
    """Unitary on one total energy. Omit the unavailable rows on both sides."""
    a = np.asarray(amplitudes, complex)
    changes = np.asarray(increments, float)
    if (credit < 0 or a.ndim != 1 or a.shape != changes.shape
            or not np.isfinite(a).all() or not np.isfinite(changes).all()
            or np.vdot(a, a).real > 1+1e-12):
        raise ValueError("Invalid source sector")
    keep = np.flatnonzero(changes <= credit)
    v = a[keep]
    left = np.sqrt(max(0., 1-np.vdot(v, v).real))
    out = np.eye(1+len(v), dtype=complex)
    out[0, 0] = left
    out[1:, 0] = v
    out[0, 1:] = -v.conj()
    out[1:, 1:] -= np.outer(v, v.conj())/(1+left)
    return keep, out


def debit(first, last):
    """Possible price intervals given the input step and the output bin range."""
    step, final_low = first
    other, final_high = last
    if step != other or not 0 <= final_low <= final_high:
        raise ValueError("Unmatched input or invalid output")
    return np.array([step*UNIT-(final_high+1)*BIN, step*UNIT+(1-final_low)*BIN])


def scan(low, high, second_floor, weight):
    """First responding credit and all possible remaining bins in that setting."""
    if not (0 < low <= high < second_floor and 0 < weight <= 1):
        raise ValueError("No accessible isolated line")
    k = ceil(high/UNIT)
    if (k-1)*UNIT+BIN >= low or k*UNIT+BIN >= second_floor:
        raise ValueError("A threshold or another line is unresolved")
    # Include bins touching either end, rounding the division outward.
    a = floor(np.nextafter((k*UNIT-high)/BIN, -np.inf))
    b = floor(np.nextafter((k*UNIT+BIN-low)/BIN, np.inf))
    return dict(first_step=k, final_bins=[a, b], success_floor=float(weight),
                price=debit((k, a), (k, b)).tolist())


def initial(data):
    base = bath.CHI*(data.gradient[:, 0] @ data.gradient[:, 0])
    shift = data.alpha[:, 0]
    return scan(base, base, base+1/20, np.exp(-shift @ shift))


def bank(line, incoming=None):
    """Load directly from empty or activate after loading the two held charges."""
    b = line.booking
    base = b.static[0] if incoming is None else 0.
    alpha = -b.shift[:, 0]
    if incoming is not None:
        alpha = alpha+incoming
    floor = meters.coherent_weight(line, alpha)
    return scan(line.energy-line.loss-base, line.energy-base, line.second_floor-base, floor)


def phase_weight(line):
    """Coefficient of the lowest line for two fresh coherent work registers."""
    delta = line.energy-line.booking.static[0]
    if not 0 < delta-line.loss <= delta < WIDTH:
        raise ValueError("Register width does not cover the line")
    return meters.weight(line, True)*(1-delta/WIDTH)**2


def turn_cost(line):
    """Minimum combined excitation if two reversed orderings have a dark sum port."""
    return float(line.second_floor-line.energy)


def release(line):
    """Bounds on joint rates after marking the root on the isolated line."""
    b = line.booking
    if len(b.static) != 2:
        raise ValueError("Select exactly one active contact")
    root = line.state[0] @ line.state[0]
    low, high = max(0., root-line.angle), min(1., root+line.angle)
    if low <= 0:
        raise ValueError("Unresolved root probability")
    conditional = np.sqrt((1-meters.weight(line, True))/low)
    force = b.theta*(b.shift[:, 1]-b.shift[:, 0])
    detuning = b.static[1]-b.static[0]+force @ (b.shift[:, 1]-b.shift[:, 0])
    distance2 = (detuning**2+force @ force)/line.g**2
    return dict(root=[float(low), float(high)], count=float(np.pi/(2*line.g)),
                tip_floor=float(low*max(0., 1-conditional-distance2)),
                back_floor=float(low*max(0., 1-conditional-4*distance2)))
