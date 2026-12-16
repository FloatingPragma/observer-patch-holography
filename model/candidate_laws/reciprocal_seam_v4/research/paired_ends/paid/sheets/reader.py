"""Infer the common geometry from colour counts before reading any charge."""

from math import acos, asin, atan2, ceil, floor, hypot, log, pi, sin, sqrt

import numpy as np

from ..detector import TRIALS
from ..read import Unresolved, intersects
from . import DIAL, FIT, HELD, Q, T

# Joint 99% at 65,536 margins, plus out-of-band and meter allowances.
ERROR = 2*sqrt(log(2*65536/.01)/(2*TRIALS))+1e-8
DRIFT = 6e-8


def mean(data, shape):
    a = np.asarray(data)
    if a.shape != (*shape, 2) or a.dtype.kind not in "iu":
        raise ValueError("Malformed sheet comparison")
    n, hits = a[..., 0], a[..., 1]
    if np.any(n != TRIALS) or np.any(hits < 0) or np.any(hits > n):
        raise ValueError("Invalid trial counts")
    return 2*hits/TRIALS-1


def one(lo, hi, legal):
    choices = [i for i in legal if ceil(lo) <= i <= floor(hi)]
    if len(choices) != 1:
        raise Unresolved("No unique integer registration")
    return choices[0]


def ratio(a, b, error=ERROR):
    if b <= error:
        raise Unresolved("No resolved line")
    value = a/b
    width = error*(1+abs(value))/(b-error)
    lower, upper = max(-1., value-width), min(1., value+width)
    if lower > upper:
        raise Unresolved("Incompatible contrast")
    return lower, upper


def join(*spans):
    if not intersects(*spans):
        raise Unresolved("Independent calibrations disagree")
    return max(a for a, _ in spans), min(b for _, b in spans)


def geometry(records):
    axes = mean(records["axes"], (2,))
    normal = mean(records["normal"], (4, 2))
    even, odd = mean(records["cross"], (2,))
    zero, dial, x, y = normal
    if zero[0] <= ERROR or abs(zero[0]-zero[1]) > 2*ERROR:
        raise Unresolved("No zero-frequency return")
    period = one(1/(zero[0]+ERROR), 1/(zero[0]-ERROR), range(116, 137, 2))

    def angle(row):
        lo, hi = ratio(row[1], row[0])
        return acos(hi)/2, acos(lo)/2

    def speed(angles, pitch):
        return tuple(sin(a/T)/(2*sin(pitch/2)) for a in angles)

    if np.any((axes <= ERROR) | (axes >= 1-ERROR)):
        raise Unresolved("No short surface angle")
    surface = [speed((acos(a+ERROR), acos(a-ERROR)), Q) for a in axes]
    axial = speed(angle(dial), DIAL/period)
    low, high = join(*surface, axial)

    def shift(row):
        a, b = angle(row)
        lo = 2*period*asin(sin(a/T)/(2*high))
        hi = 2*period*asin(sin(b/T)/(2*low))
        return one((lo-DIAL)/Q, (hi-DIAL)/Q, range(-64, 65))

    parity = 1 if even > 0 else -1
    if abs(parity*even-zero[0]) > 2*ERROR:
        raise Unresolved("Incompatible parity comparison")
    lo, hi = ratio(parity*odd, dial[0])
    h = one(asin(lo)*period/DIAL, asin(hi)*period/DIAL,
            range(1 if parity < 0 else 2, period, 2))
    return dict(period=period, shift=[shift(x), shift(y)], separation=h,
                speed=(low, high), normal_delay=(h/high, h/low))


def kinetic(frame, word):
    a, b, c = word
    i, j = frame["shift"]
    p = (DIAL*c+Q*(a*i+b*j))/frame["period"]
    base = T*np.sin([Q*a, Q*b, p])
    return p, base


def price(row):
    x, y = row[:2]
    amp = hypot(x, y)
    if x <= ERROR or amp <= sqrt(2)*ERROR:
        raise Unresolved("No signed work line")
    width = asin(sqrt(2)*ERROR/amp)+DRIFT
    phase = atan2(y, x)
    return phase-width, phase+width


def fit(frame, records):
    first, second = [price(r) for r in mean(records, (2, 2))]
    return from_debits(frame, first, second)


def from_debits(frame, first, second):
    a, b = [float(np.linalg.norm(kinetic(frame, w)[1])) for w in FIT]
    low, high = frame["speed"]
    dmin, dmax = second[0]-first[1], second[1]-first[0]
    if dmin <= 0 or b <= a:
        raise Unresolved("No ordered difference")
    e1 = ((low**2*(b*b-a*a)/dmax-dmax)/2,
          (high**2*(b*b-a*a)/dmin-dmin)/2)
    if e1[0] <= high*a:
        raise Unresolved("No resolved positive mass")
    mass = sqrt(e1[0]**2-(high*a)**2), sqrt(e1[1]**2-(low*a)**2)
    fee = first[0]-e1[1], first[1]-e1[0]
    return dict(rest=mass, fee=fee, reference=first,
                fee_allowed=intersects(fee, (-.125, .125)))


def predict(frame, fitted, word):
    p, base = kinetic(frame, word)
    v0, v1 = frame["speed"]
    m0, m1 = fitted["rest"]
    a = np.linalg.norm(kinetic(frame, FIT[0])[1])
    b = np.linalg.norm(base)

    def gain(m, v):
        return hypot(m, v*b)-hypot(m, v*a)

    # Ordered by v/m for either sign of the pitch change.
    change = sorted((gain(m0, v1), gain(m1, v0)))
    ref = fitted["reference"]
    bill = (ref[0]+change[0], ref[1]+change[1])
    low, high = max(0., m0-DRIFT), m1+DRIFT
    spin = [sorted((j/hypot(low/v1, b), j/hypot(high/v0, b))) for j in base]
    return bill, spin, sin(p*frame["separation"])


def observe(side, row):
    spin = []
    for up, down in row[3:].reshape(3, 2):
        spin.append(ratio(side*(up-down), up+down, 2*ERROR))
    return price(row), spin, ratio(row[2], row[0])


def rank_bound(observed):
    # Three reserved spin vectors with independent intervals.
    entries = np.array([observed[j][1] for j in (1, 2, 4)])
    sigma = np.linalg.svd(entries.mean(axis=-1), compute_uv=False)
    return float(sigma[-1]-np.linalg.norm(np.ptp(entries, axis=-1)/2))


def balance(records):
    data = mean(records, (len(FIT)+len(HELD), 6))
    rates, work = (data[:, :3]+1)/2, data[:, 3:]*512
    a, idle, pair = rates.T
    total_error = np.max(abs(work[:, 0]+work[:, 1]-work[:, 2]))
    if (max(abs(a+idle+pair-1)) > 1.5*ERROR or max(abs(idle-(1-a)**2)) > 1.5*ERROR
            or max(abs(pair-a*(1-a))) > ERROR or total_error > 3*512*ERROR):
        raise Unresolved("Inconsistent switch readings")
    return dict(neutral_minimum=float(min(work[:, 1])-512*ERROR),
                maximum_residual=float(total_error))


def infer(records):
    side = records["side"]
    if side not in (-1, 1):
        raise ValueError("Unknown bank")
    frame = geometry(records["survey"])
    fitted = fit(frame, records["fit"])
    forecasts = [predict(frame, fitted, w) for w in HELD]
    measured = [observe(side, row) for row in mean(records["held"], (len(HELD), 9))]
    tests = []
    for guess, reading in zip(forecasts, measured):
        bill, spin, cross = guess
        cost, axes, fringe = reading
        tests.append(dict(work=bool(intersects(bill, cost)),
                          spin=[bool(intersects(p, q)) for p, q in zip(spin, axes)],
                          fringe=bool(fringe[0] <= cross <= fringe[1])))
    return dict(frame=frame, fit=fitted, balance=balance(records["balance"]),
                predictions=forecasts, measured=measured, tests=tests,
                third=rank_bound(measured))
