"""Infer a positive energy above a stationary port and predict unused marginal counts."""

from math import asin, hypot, log, pi, sin, sqrt

from . import guide

DRAWS = 2**38
BUDGET = 1024
ERROR = sqrt(log(2*BUDGET/.01)/(2*DRAWS))+1e-10


def hits(k):
    if type(k) is not int or not 0 <= k <= DRAWS:
        raise ValueError("Invalid count")
    return [max(0., k/DRAWS-ERROR), min(1., k/DRAWS+ERROR)]


def rate(k):
    return [asin(sqrt(x)) for x in hits(k)]


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def draw(rng, probability):
    if not 0 <= probability <= 1:
        raise ValueError("Invalid rate")
    return int(rng.binomial(DRAWS, probability))


def sample(n, spin, rng):
    def measure(x):
        return draw(rng, x*x)

    def signed(a):
        return [measure((1+s*a)/2) for s in (1, -1)]

    slow = guide.transit(n)
    changed = guide.transit(n, flip=True)
    # Independent reference, near and far neutral difference contacts.
    calibration = [measure(sin(guide.RATE/d)) for d in (1, 4, 2)]
    return dict(n=n, spin=spin, calibration=calibration, first=measure(slow),
                later=[measure(guide.transit(n, i)) for i in (2, 3)],
                phase=signed(slow), reversed=signed(changed),
                shifted=draw(rng, guide.transit(n, biased=True)),
                pushes=[measure(guide.transit(n, pushed=True)) for _ in range(3)])


def price(n, near, far):
    """Mean of the balanced launch in units of angle over the first interval."""
    if far[0] <= 0:
        raise ValueError("Unresolved far coupling")
    r = [near[0]/far[1], near[1]/far[0]]
    if not 0 < r[0] <= r[1] < 1:
        raise ValueError("No decaying profile")
    norm = [sum(x**(2*j) for j in range(n)) for x in r]
    return [2**n*near[i]*r[i]**(n-1)/norm[1-i] for i in range(2)]


def contrast(counts):
    a, b = map(hits, counts)
    return [a[0]-b[1], a[1]-b[0]]


def infer(row):
    n = row["n"]
    if n not in guide.DEPTHS:
        raise ValueError("Unknown observation window")
    wait = 2**n
    gain, near, far = map(rate, row["calibration"])
    if not overlaps(gain, [4*x for x in near]) or not overlaps(gain, [2*x for x in far]):
        raise ValueError("Conflicting contact readings")
    tail = 3/(4**n-1)
    if wait*near[1]*sqrt(tail) >= pi/6:
        raise ValueError("Unresolved phase branch")
    a, b = hits(row["first"])
    if a <= 4*tail or b+4*tail >= .25:
        raise ValueError("Unresolved launch")
    line = [asin(sqrt(a-4*tail)), asin(sqrt(b+4*tail))]
    bill = price(n, near, far)
    allowance = 6*near[1]*wait*tail
    paid = [bill[0]-allowance, bill[1]+allowance]

    def forecast(mult):
        return [sin(mult*x)**2+s*4*tail for x, s in zip(line, (-1, 1), strict=True)]

    sign = [sin(line[0])-2*tail, sin(line[1])+2*tail]
    later = [forecast(t) for t in (2, 3)]
    y = [wait*sin(1/wait)*v/2 for v in gain]
    pushed = []
    error = 4*tail+near[1]/(4*wait**3)
    for i, sense in enumerate((-1, 1)):
        z = hypot(line[i], y[1-i])
        if z >= pi/2:
            raise ValueError("Unresolved pushed phase")
        pushed.append((line[i]*sin(z)/z)**2+sense*error)
    checks = [overlaps(pred, hits(obs)) for pred, obs in zip(later, row["later"], strict=True)]
    checks += [overlaps(sign, contrast(row["phase"]))]
    if len(row["pushes"]) != 3:
        raise ValueError("Incomplete push comparison")
    checks += [overlaps(pushed, hits(k)) for k in row["pushes"]]
    return dict(n=n, spin=row["spin"], price=[x/wait for x in line],
                calibrated=[x/wait for x in paid], agreement=overlaps(line, paid),
                later=later, sign=sign, pushed=pushed, passed=sum(checks),
                could_be_stationary=overlaps(pushed, forecast(1)),
                flipped=contrast(row["reversed"]), biased=hits(row["shifted"]))
