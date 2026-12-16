"""One recoil test for every purchased input and stationary one-count chart."""

from fractions import Fraction as F
from math import factorial, isqrt

from ..impulse.comparison import G_MAX


Q = F(1, 8)
BIN = F(1, 10**7)
CAP = 8
STATIC = F(123, 1000)
LOW = F(18694, 100000)
FULL = F(218, 1000)
HALF = F(185, 1000)


def root_upper(a):
    if a < 0:
        raise ValueError("Negative square")
    scale = 10**15
    return F(isqrt(int(a*scale**2))+1, scale)


def transfer(t, s):
    """Enclose sin²(t sqrt(s)) by expanding the double angle through degree 31."""
    z = 4*t*t*s
    p = sum((-1)**(n+1)*z**n/(2*factorial(2*n)) for n in range(1, 16))
    error = z**16/(2*factorial(32))
    return p-error, p+error


def setting(half):
    return (G_MAX/2, (LOW+STATIC)/2, HALF) if half else (G_MAX, LOW, FULL)


def meter(half):
    g, low, high = setting(half)
    p = transfer(2, low)[0]
    upper = transfer(2, high)[1]
    # The squared slope at the high end is sin²(4√s)/s. The slope decreases.
    slope = transfer(4, high)[0]/high
    if slope <= 4 or p <= 4*(high-STATIC):
        raise ValueError("Recheck the inverse slope and missing port control")
    return dict(rate=g, floor=low, credit=high, two_low=p, two_high=upper,
                links_only=4*(high-STATIC), four_shortfall=(upper-p)**2,
                inversion_bias=F(2, 3)*(high-low)**2,
                tag=transfer(3, low)[0])


def bound(half, axes=3, balanced=True, pulse=False):
    """Certificate for the sum over both signs per axis, with failed attempts kept."""
    if axes not in (1, 3):
        raise ValueError("Use one axis or a whole frame")
    g, low, high = setting(half)
    count = 2*axes
    weight = F(1, 2) if balanced else F(1)
    incident = 6*g*weight
    z = root_upper(incident*(high-STATIC))+root_upper(F(count))*BIN/Q
    upper = 3*g*high+count*high*BIN/Q**2+z**2
    tail = (count*(high-low)+upper*Q**2/low)
    returned = count-incident*Q**2/low
    launch = F(1)
    if pulse:
        # Keep the entire negative contribution except for the loss on [low, high].
        launch = transfer(3, low)[0]
        upper += count*high*(high-low)*(1-launch)/Q**2
        stop = F(2, 5)
        returned = min(launch, transfer(3, stop)[0])*(returned-tail/(stop-low))
    else:
        returned -= tail/(CAP-low)
    reference = low/(low+root_upper(low**2+Q**2))-high*BIN/Q**2
    difference = reference*returned-upper
    # Uniformly random setting. In the pulse version the forward miss scores zero.
    gap = launch*difference/count if difference > 0 else None
    gain = Q**2*upper/(returned*low)+BIN
    return dict(upper=upper, recovered=returned, free=reference*returned, gap=gap,
                positive_mass_floor=(Q**2/gain-gain)/2,
                range_bound=F(1, 2)+high*(high-low+BIN)/Q**2)


def table():
    def numbers(row):
        return {k: float(v) if v is not None else None for k, v in row.items()}

    result = []
    for half in (False, True):
        response = []
        for pulse in (False, True):
            for axes, balanced in ((1, True), (3, True), (3, False)):
                row = bound(half, axes, balanced, pulse)
                response.append(dict(pulse=pulse, axes=axes, balanced=balanced, **numbers(row)))
        result.append(dict(**numbers(meter(half)), response=response))
    return result
