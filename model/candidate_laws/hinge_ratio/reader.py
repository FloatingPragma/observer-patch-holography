"""Meter a source and an independent contrast before exposing the next reply."""

from flint import fmpq as F
import numpy as np


def difference(y):
    return np.roll(y, -1) - y


def power(x):
    return sum(v * v for v in x.flat)


def forecast(centre, outward, order):
    """Two deliveries only. Vectors are registered in the centre's slot order."""
    if centre.shape != (2, 3, 3) or outward.shape != centre.shape:
        raise ValueError("Need two panel records")
    a, b, c = order
    first, second = centre
    launch = abs(outward[0, :, 0])
    if not np.all(abs(outward[0]) == launch[:, None]) or not np.all(launch == 2):
        raise ValueError("Need an unedited centre")
    if np.any(abs(first) != 2):
        raise ValueError("A near neighbour changed")
    if np.any(difference(second[:, a])) or np.any(difference(second[:, c])):
        raise ValueError("Unexpected contrast")
    probe = difference(second[:, b])
    if not np.any(probe):
        raise ValueError("Missing probe")
    p0 = 5 * power(launch)
    p1 = p0 + power(first) - power(outward[0])
    p2 = p1 + power(second) - power(outward[1])
    if p1 != p0 or p2 <= 0:
        raise ValueError("Bad power account")
    new = F(2) / (3 + 2 * (p2 / p0) ** 2)
    return dict(
        power=p2,
        probe=probe,
        source=second[0, a],
        fixed=F(2, 5) * probe,
        ratio=new * probe,
    )


def score(prediction, reply):
    y = difference(reply)
    test = prediction["probe"]
    i = np.flatnonzero(test)[0]
    factor = y[i] / test[i]
    if np.any(y != factor * test):
        raise ValueError("Transfer is not scalar on this probe")
    return dict(
        power=str(prediction["power"]),
        probe=list(map(str, test)),
        source=str(prediction["source"]),
        reply=list(map(str, y)),
        factor=str(factor),
        ratio=bool(np.all(y == prediction["ratio"])),
        fixed=bool(np.all(y == prediction["fixed"])),
    )
