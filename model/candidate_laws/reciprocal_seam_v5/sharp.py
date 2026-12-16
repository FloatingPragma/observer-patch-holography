"""One sharp terminal cohort. These draws cannot substitute for an unmonitored release."""

from hashlib import sha256
from operator import index
from struct import pack

from .dynamics import LOADS, write


def digest(tag, seed, shot, a, b):
    """An addressed draw, independent of the chosen legal ordering of disjoint links."""
    return sha256(tag + b"\0" + pack("<4Q", seed, shot, a, b)).digest()


def stock(load, seed, shot, key):
    """Sharp home cohort for the held reference. Five equally likely single labels."""
    if load in (0, 2):
        return 3 * load
    if load != 1:
        raise ValueError("Invalid home load")
    trial = 0
    while True:
        v = digest(b"reciprocal-seam-electric-stock", seed, shot, key, trial)[0]
        if v < 255:
            return 1 + v % 5
        trial += 1


def decision(a, b):
    """Bits 4 and 5 at an enrolled gateway. Code 3 is reserved for abstention."""
    return (0, 2, 1)[abs(LOADS[a] - LOADS[b])]


def draw(a, b, field, left, right, seed, shot):
    """Read the sharp outcome on one oriented contact including its private collar."""
    left, right = map(index, (left, right))
    if left == right:
        raise ValueError("Distinct endpoints required")
    terms = write(a, b, field)
    if len(terms) == 1:
        return terms[0]
    lo, hi = sorted((left, right))
    if decision(a, b) == 2:
        c = digest(b"reciprocal-seam-v5-odd", seed, shot, lo, hi)[0] & 1
        return next(t for t in terms if t.collar[0] == c ^ (left > right))
    bits = digest(b"reciprocal-seam-electric", seed, shot, lo, hi)
    target = 5 - ((bits[0] & 1) ^ (left > right))
    return next(t for t in terms if t.left == target and t.collar[0] == bits[1] & 1)
