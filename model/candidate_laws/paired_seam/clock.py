"""Compare a local hand with the oscillation of signed seam readings."""

from math import asin, atan2, cos, hypot, sin, tau

from .reader import Band


def arc(x, y, dx, dy):
    """Cover the rectangle by a disc. Refuse to read an unresolved direction."""
    radius = hypot(dx, dy)
    length = hypot(x, y)
    if length <= radius or abs(length - 1) > radius + 1e-10:
        raise ValueError("Unresolved hand or incompatible unit circle")
    return atan2(y, x) % tau, asin(radius / length)


def local(record, multiplicity, error):
    """On the antisymmetric preparation each end has one carrier on average."""
    amplitude = (1 - 1 / multiplicity) / 4
    return arc(
        (record.x_plus - 0.5) / amplitude,
        (record.y_plus - 0.5) / amplitude,
        error / amplitude,
        error / amplitude,
    )


def material(record, mixing, error):
    """Infer a second angle using only imbalance counts and earlier calibration."""
    prob, _, _, yp, ym = record.split
    low, high = mixing
    if not 0 < low <= high <= 1:
        raise ValueError("Unresolved seam calibration")
    inv = (1 / low + 1 / high) / 2
    delta = (1 / low - 1 / high) / 2
    return arc(
        1 - 2 * prob * inv**2,
        (ym - yp) * inv,
        2 * (error / low**2 + prob * delta * (inv + 1 / low)),
        2 * error / low + abs(ym - yp) * delta,
    )


def compatible(calibrations, reports, turns, error=0.0):
    """Conservative outer cover of clock intervals up to a declared horizon.

    The colour hand is the anchor. All other outcomes are tests at the same
    pair of start and stop events. Rounding padding only covers floating point.
    """
    if set(calibrations) != {"colour", "weak"} or reports.keys() != calibrations.keys():
        raise ValueError("Both comparisons required")
    if type(turns) is not int or turns < 1 or not 0 <= error <= 1:
        raise ValueError("Invalid comparison window")
    theta, width = local(reports["colour"], 6, error)
    checks = [(local(reports["weak"], 4, error), Band(1, 1))]
    for block, data in reports.items():
        fit = calibrations[block]
        checks.append((material(data, fit.mixing, error), fit.rate))
    kept = []
    for k in range(-1, turns + 1):
        centre = theta + tau * k
        left = max(0.0, centre - width)
        right = min(turns * tau, centre + width)
        if left > right:
            continue
        for (observed, tolerance), (low, high) in checks:
            a, b = left * low, right * high
            offset = observed - (a + b) / 2
            distance = abs(atan2(sin(offset), cos(offset)))
            if distance > (b - a) / 2 + tolerance + 1e-10:
                break
        else:
            kept.append(Band(left, right))
    return kept
