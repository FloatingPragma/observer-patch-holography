"""The relative clock reader has no access to the carrier, transport or masses."""

from dataclasses import dataclass
from math import comb, fsum, sin

from ....conversion import reciprocal, times
from ....reader import Band


@dataclass(frozen=True)
class Record:
    flip: float
    quadrature: float
    total: float

    def __post_init__(self):
        if not (0 <= self.flip <= 1 and -1 <= self.quadrature <= 1 and 0 <= self.total <= 1):
            raise ValueError("Invalid parity contrasts")


@dataclass(frozen=True)
class Sweep:
    centre: Record
    earlier: tuple[float, ...]
    later: tuple[float, ...]


def stencil(order, phase_limit):
    """Odd shifts, bounded first-derivative tail for a two-spin receiver."""
    if not isinstance(order, int) or not 1 <= order <= 32 or not 0 < phase_limit <= 1:
        raise ValueError("Need a short phase bound and a finite stencil")
    weights = [0.]*order
    for k in range(order):
        a = comb(2*k, k)/(4**k*(2*k+1))
        for j in range(k+1):
            weights[j] += (-1)**j*a*comb(2*k+1, k-j)/2**(2*k+1)
    r = sin(phase_limit)
    first = comb(2*order, order)*r**(2*order+1)/(4**order*(2*order+1))
    return weights, 2*first/(1-r*r)


def advance(sweep, error, *, sender=False, phase_limit=.5):
    """Enclose the signed advance in local exchange units. No shared gate assumed."""
    if (not 0 <= error < 1 or len(sweep.earlier) != len(sweep.later)
            or not all(0 <= p <= 1 for p in (*sweep.earlier, *sweep.later))):
        raise ValueError("Invalid shift records")
    weights, tail = stencil(len(sweep.earlier), phase_limit)
    derivative = fsum(w*(b-a) for w, a, b in zip(
        weights, sweep.earlier, sweep.later, strict=True))
    if sender:
        derivative *= -1
    radius = tail + 2*error*fsum(map(abs, weights)) + 1e-14
    q = sweep.centre.quadrature
    if abs(q) <= error:
        raise ValueError("No resolved quadrature")
    values = [(derivative+d)/(q+e) for d in (-radius, radius) for e in (-error, error)]
    return Band(min(values), max(values))


def local_advance(odd_quadratures, error, phase_limit=.5):
    """Same-home Y contrasts. Odd extension fixes the zero-delay slope."""
    if not (0 <= error < 1 and all(-1 <= v <= 1 for v in odd_quadratures)):
        raise ValueError("Invalid local quadratures")
    weights, tail = stencil(len(odd_quadratures), phase_limit)
    centre = fsum(w*s for w, s in zip(weights, odd_quadratures, strict=True))
    radius = tail + error*fsum(map(abs, weights)) + 1e-14
    return Band(centre-radius, centre+radius)


def ratio(a, b):
    """Use a common orientation. No positive duration follows from a zero crossing."""
    if a.low > 0 and b.low > 0:
        return times(a, reciprocal(b))
    if a.high < 0 and b.high < 0:
        return times(a.scale(-1), reciprocal(b.scale(-1)))
    raise ValueError("No consistent clock orientation")


def overlap(*estimates):
    lo = max(v.low for v in estimates)
    hi = min(v.high for v in estimates)
    if lo > hi:
        raise ValueError("Incompatible clock comparisons")
    return Band(lo, hi)
