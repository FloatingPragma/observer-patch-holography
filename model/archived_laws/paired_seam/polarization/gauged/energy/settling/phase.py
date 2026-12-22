"""Local parity interferometry and a direct initial-slope instrument."""

from dataclasses import dataclass
from math import asin, atan2, ceil, comb, cos, fsum, hypot, isfinite, log, pi, sin, sqrt

from .....reader import Band


POWER = 23
RADIUS = .02
ORDER = 10
SHORT_RADIUS = 1e-20


@dataclass(frozen=True)
class Train:
    cosine: tuple[float, ...]
    sine: tuple[float, ...]


def send(phase, *, power=POWER):
    """Mean payoffs in the diagonal comparison. Phase is per local tick."""
    if not abs(phase) < pi or power not in range(31):
        raise ValueError("Missing first-turn guarantee")
    angles = [phase*(1 << k) for k in range(power+1)]
    return Train(tuple(map(cos, angles)), tuple(map(sin, angles)))


def fit(train, error=RADIUS):
    """Unwrap only when the previous exposure admits a unique continuation."""
    if (len(train.cosine) != len(train.sine) or not train.sine or len(train.sine) > 31
            or not 0 <= error < .1):
        raise ValueError("Invalid train or resolution")
    band = Band(-pi, pi)
    e = sqrt(2)*error+1e-11
    for k, (x, y) in enumerate(zip(train.cosine, train.sine, strict=True)):
        if not (abs(x) <= 1 and abs(y) <= 1 and abs(hypot(x, y)-1) <= e):
            raise ValueError("Insufficient contrast or invalid frequency")
        n = 1 << k
        angle = atan2(y, x)
        turn = round((n*sum(band)/2-angle)/(2*pi))
        centre = angle+turn*2*pi
        radius = asin(e)+1e-14*n
        if centre+radius-2*pi >= n*band.low or centre-radius+2*pi <= n*band.high:
            raise ValueError("Ambiguous phase branch")
        low = max(band.low, (centre-radius)/n)
        high = min(band.high, (centre+radius)/n)
        if low > high:
            raise ValueError("Incompatible phase comparisons")
        band = Band(low, high)
    return band


def predicted(phase, error=RADIUS, *, power=POWER):
    """Cover every accepted estimate for data consistent with the ideal train."""
    if not 0 <= error < .1 or power not in range(31):
        raise ValueError("Invalid contrast tolerance")
    # Each observation can deviate from the truth and from a compatible fit.
    radius = 2*asin(sqrt(2)*error+1e-11)/(1 << power)+5e-14
    if abs(phase)+2*asin(sqrt(2)*error+1e-11) >= pi:
        raise ValueError("Possible initial wrap")
    return Band(phase-radius, phase+radius)


def counts(records, error=RADIUS, risk=.01):
    if not (records > 0 and 0 < error < 1 and 0 < risk < 1):
        raise ValueError("Invalid count design")
    return ceil(2*log(2*records/risk)/error**2)


def weights():
    return tuple((-1)**(j+1)*comb(ORDER, j)/j for j in range(1, ORDER+1))


def allowance(angle, error):
    """Degree-ten forward derivative. The initial quadrature is exactly zero."""
    if not (isfinite(angle) and 0 < angle <= .1 and 0 <= error < 1):
        raise ValueError("Need a short gate and a contrast radius")
    return angle**(ORDER+1)/(ORDER+1)+error*fsum(map(abs, weights()))


def direct(sine, angle, error):
    """Return radians per tick from unfiltered positive-delay readings."""
    if len(sine) != ORDER or not all(abs(y) <= 1 for y in sine):
        raise ValueError("Incomplete initial observations")
    terms = [v*y for v, y in zip(weights(), sine, strict=True)]
    value = fsum(terms)
    radius = allowance(angle, error)+2e-15*fsum(map(abs, terms))
    return Band(value-radius, value+radius)
