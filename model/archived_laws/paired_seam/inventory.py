"""Clock from two complete counts on a closed panel, including zero tags."""

from math import isfinite

from .reader import Band, envelope, radius


def compare(joint, modes, shots=None, alpha=0.01):
    """Use a joint histogram of initial and final total occupations in one block.

    modes counts both kinds of carriers at every home. Pass integer counts and
    shots for a confidence interval, or a probability table for the exact law.
    """
    if type(modes) is not int or modes <= 0 or modes % 2:
        raise ValueError("An even number of modes is required")
    if shots is not None and (type(shots) is not int or shots <= 0):
        raise ValueError("Invalid sample size")
    total = cross = square = 0.0
    for (first, last), weight in joint.items():
        if not (isfinite(weight) and weight >= 0 and
                (shots is None or type(weight) is int)):
            raise ValueError("Invalid bin weight")
        if any(type(n) is not int or not 0 <= n <= modes for n in (first, last)):
            raise ValueError("Count outside the panel")
        x, y = 2 * first / modes - 1, 2 * last / modes - 1
        total += weight
        cross += x * y * weight
        square += x * x * weight
    if abs(total - (shots or 1)) > 1e-10:
        raise ValueError("Incomplete histogram")
    error = 0.0 if shots is None else radius(shots, 2, alpha)
    numer = Band(cross / total - 2 * error, cross / total + 2 * error)
    denom = Band(square / total - error, square / total + error)
    if denom.low <= 0:
        raise ValueError("No resolved initial contrast")
    ratio = envelope(a / b for a in numer for b in denom)
    if ratio.low > 1 + 1e-10 or ratio.high < -1 - 1e-10:
        raise ValueError("Counts inconsistent with a closed panel")
    return Band(max(0, min(1, (1 - ratio.high) / 2)),
                max(0, min(1, (1 - ratio.low) / 2)))
