"""Two released matter hands identify the exposure without a service count."""

from dataclasses import dataclass
from math import asin, atan2, ceil, cos, hypot, pi, sin, sqrt

from ......reader import Band
from ....timing.reader import ratio
from ...settling.contact import Report
from ...settling.experiment import Setting, contrast
from ...settling.neighbours import product
from ...settling.words import FULL, STRENGTH


MAX_DURATION = 2.5
ERROR = .003


def witnesses(net, patch):
    """Two homes away from the released faces and away from each other."""
    excluded = set(patch.neighbours)
    for row in patch.neighbours.values():
        excluded.update(row)
    homes = sorted(set(range(len(net.neighbours)))-excluded)
    x = homes[0]
    y = next(z for z in homes[1:] if z not in net.neighbours[x])
    return ((x, 8), (y, 0))


def instrument(net, final, repair, x, slot, tick):
    """Calibrate spin and parity at the home hosting one hand."""
    h = repair.coupling
    r = abs(final[x].counter)
    m = STRENGTH[slot]*r
    u, v = map(sqrt, net.on_site[x])
    rest = -2*(r*FULL-m)
    d = tick*contrast(net, final, repair, Setting(x, slot, "base"))
    paired = list(final)
    paired[x] = Report(final[x].counter, final[x].word ^ (2 << slot))
    return {"base": d, "mate": tick*contrast(net, paired, repair, Setting(x, slot, "base")),
            "lower": 2*tick*u*(1-h*(rest-v)), "upper": 2*tick*u*(1-h*(rest+v)),
            "step": tick*contrast(net, final, repair, Setting(x, slot, "loop")),
            "stars": star(net, final, repair, x, slot, tick)}


def star(net, final, repair, x, slot, tick):
    other = list(final)
    for y in net.neighbours[x]:
        other[y] = Report(final[y].counter, final[y].word ^ (3 << slot))
    return tick*contrast(net, other, repair, Setting(x, slot, "base"))


@dataclass(frozen=True)
class Hand:
    speed: Band
    stretch: Band


def root(interval):
    if interval.low < 0:
        raise ValueError("Unresolved squared rotation")
    return Band(sqrt(interval.low), sqrt(interval.high))


def calibrate(means):
    """Speed is radians per accumulated ordinary loop step price."""
    if set(means) != {"base", "mate", "stars", "lower", "upper", "step"}:
        raise ValueError("Incomplete witness calibration")
    d = means["base"]
    c = d-means["mate"]
    z = means["lower"]-means["upper"]
    b = d+c.scale(1.5)-(d-means["stars"]).scale(.5)
    step = product(ratio(b, c), d-means["step"]).scale(3/5)
    spin = product(b-c.scale(.5), root(ratio(z, c)))
    omega = root(product(d, d)+product(spin, spin))
    return Hand(ratio(omega, step), ratio(omega, d))


def block(net, final, repair, x, slot):
    """Half the diagonal difference and the transverse element for the first spin."""
    if slot not in (0, 6, 8):
        raise ValueError("Expected the first spin of a calibrated component")
    r, h = abs(final[x].counter), repair.coupling
    m = STRENGTH[slot]*r
    f = 1+h*(2*r*FULL-m)
    z = m*f+(h/3)*net.weight[x, :, 0].sum()
    transverse = f*sqrt(net.on_site[x, 0])
    return z, transverse


def readings(net, final, repair, x, slot, exposure):
    """Start along Y. Read Y and X on different copies of the release."""
    z, transverse = block(net, final, repair, x, slot)
    length = hypot(z, transverse)
    angle = 2*length*exposure
    return (cos(angle), z/length*sin(angle))


def choices(hand, pair, width):
    """All allowed durations, including every compatible turn on the stated window."""
    if (len(pair) != 2 or any(abs(v) > 1 for v in pair) or not 0 <= width < .1
            or not 0 < hand.speed.low <= hand.speed.high <= 100
            or not 0 < hand.stretch.low <= hand.stretch.high <= 2):
        raise ValueError("Unresolved witness")
    u, v = pair
    scaled = product(Band(v-width, v+width), hand.stretch)
    middle = sum(scaled)/2
    error = hypot(width, (scaled.high-scaled.low)/2)+1e-10
    if abs(hypot(u, middle)-1) > error:
        raise ValueError("No compatible unit contrast")
    phase = atan2(middle, u)
    radius = asin(error)
    options = []
    for j in range(ceil(MAX_DURATION*hand.speed.high/(2*pi))+1):
        angle = phase+2*pi*j
        lo = max(0., (angle-radius)/hand.speed.high)
        hi = min(MAX_DURATION, (angle+radius)/hand.speed.low)
        if lo <= hi:
            options.append(Band(lo, hi))
    return options


def elapsed(first, second):
    possible = []
    for x in first:
        for y in second:
            lo, hi = max(x.low, y.low), min(x.high, y.high)
            if lo <= hi:
                possible.append(Band(lo, hi))
    if len(possible) != 1:
        raise ValueError("Elapsed time absent or ambiguous")
    return possible[0]


def separation(first, second, width):
    """Uniform ambiguity test. More than one full turn must fail on the other hand."""
    def limits(hand):
        scale = hand.stretch
        err = hypot(width, width*scale.high+(scale.high-scale.low)/2)+1e-10
        drift = MAX_DURATION*(hand.speed.high-hand.speed.low)
        return sum(hand.speed)/2, 2*asin(err)+drift

    u, c = limits(first)
    v, d = limits(second)
    if not u > v > 0 or not 0 < c < 1 or not 0 < d < 1:
        raise ValueError("Unresolved speed ordering")
    z = v/u
    last = int((u*MAX_DURATION+c)/(2*pi))
    margin = min(2*pi*abs(j*z-round(j*z))-d-c*z for j in range(1, last+1))
    if margin <= 0:
        raise ValueError("Repeated turns may agree within resolution")
    return {"minimum_margin": margin, "duration_width": c/u, "turn_differences": last}
