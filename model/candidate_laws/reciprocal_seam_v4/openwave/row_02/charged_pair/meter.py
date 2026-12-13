"""Read the split at rest and the response to a kick from separate terminal banks."""

from math import asin, atan2, hypot, inf, nextafter, pi, sqrt

from mpmath.ctx_iv import MPIntervalContext

# Absolute accuracy required of each ideal terminal probability. Includes launch error.
EPS = 1e-9
iv = MPIntervalContext()
iv.dps = 35


def bounds(x):
    """Enclose both endpoints after the receipt is read back as binary64."""
    lo, hi = float(x.a), float(x.b)
    if iv.mpf(lo) > x.a:
        lo = nextafter(lo, -inf)
    if iv.mpf(hi) < x.b:
        hi = nextafter(hi, inf)
    return [lo, hi]


def probability(p):
    if not 0 <= p <= 1:
        raise ValueError("Invalid probability")
    band = iv.mpf(p) + iv.mpf([-EPS, EPS])
    return iv.mpf([max(0, band.a), min(1, band.b)])


def fringe(rows):
    if len(rows) != 2:
        raise ValueError("Two phase settings required")
    values = []
    for plus, minus in rows:
        probability(plus)
        probability(minus)
        if plus+minus > 1+2*EPS:
            raise ValueError("Inconsistent terminal ports")
        values.append(plus-minus)
    x, y = values
    if hypot(x, y) <= 2*sqrt(2)*EPS:
        raise ValueError("Unresolved interference")
    return complex(x, y), asin(2*sqrt(2)*EPS/hypot(x, y))


def phase(rows):
    first, last = rows
    a, da = fringe(first)
    b, db = fringe(last)
    z = b*a.conjugate()
    x = -atan2(z.imag, z.real)
    r = da+db+1e-12
    if abs(x)+r >= pi:
        raise ValueError("Unresolved turn")
    return iv.mpf(x) + iv.mpf([-r, r])


def binding(clock, mesh):
    """Price of the lowest separated reports above the prepared pair, on this arc."""
    gap = -phase(clock[:2])
    if gap.a <= 0:
        raise ValueError("No resolved positive separation cost")
    return bounds(gap - iv.mpf([0, (2*iv.pi/mesh + 1e-10).b]))


def velocity(record):
    a, b = record["right"]
    return 5*(probability(b)-probability(a))


def split(record):
    low, high = record["branches"]
    return phase(high["clock"][:2])-phase(low["clock"][:2])


def fit(records):
    """Fit the symmetric square-root hypothesis using only moving charge counts."""
    def response(panel):
        low, high = panel["branches"]
        return (velocity(high)-velocity(low))/2

    def odd(k):
        speed = (response(records[k])-response(records[-k]))/2
        if speed.a <= 0:
            raise ValueError("No resolved positive differential response")
        return (iv.mpf(k)/1000/speed)**2

    a, b = odd(4), odd(8)
    if a.b >= b.a or 4*a.a <= b.b:
        raise ValueError("No resolved positive mass and speed in this fit")
    mass = iv.sqrt((4*a-b)/3)
    speed2 = (iv.mpf(48)/10**6)/(b-a)
    return dict(inertia=bounds(mass), speed_squared=bounds(speed2),
                predicted_split=bounds(2*mass*speed2))


def extrapolate(records, offset):
    """Use opposite moving clocks and currents to remove the leading quadratic term."""
    answer = []
    step = iv.mpf(offset)/1000
    for left, right in zip(records[-offset]["branches"], records[offset]["branches"],
                           strict=True):
        price = (phase(left["clock"][:2])+phase(right["clock"][:2]))/2
        speed = (velocity(right)-velocity(left))/2
        answer.append(bounds(price-step*speed/2))
    return answer


def report(panels):
    by_k = {r["milliradians"]: r for r in panels}
    if len(by_k) != len(panels):
        raise ValueError("Duplicate launch")
    answer = fit(by_k)
    answer["measured_split"] = bounds(split(by_k[0]))
    answer["from_one_milliradian"] = extrapolate(by_k, 1)
    answer["from_twenty_milliradians"] = extrapolate(by_k, 20)
    answer["at_rest"] = [bounds(phase(r["clock"][:2])) for r in by_k[0]["branches"]]
    readings = []
    for low, high in zip(by_k[-1]["branches"], by_k[1]["branches"], strict=True):
        v = (velocity(high)-velocity(low))/2
        if v.a <= 0 <= v.b:
            raise ValueError("No resolved direction")
        readings.append(bounds(iv.mpf(1)/1000/v))
    answer["signed_inertias_at_one_milliradian"] = readings
    return answer
