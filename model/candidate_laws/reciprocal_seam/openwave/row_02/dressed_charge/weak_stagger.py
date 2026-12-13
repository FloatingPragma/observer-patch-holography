"""A signed electric band gap from one- and two-word transfer records."""

from collections import Counter
from fractions import Fraction
from functools import cache
import json
from math import acos, asin, ceil, floor, pi, sin, sqrt

import numpy as np

from ....electric import repair_terms
from . import weak_coast as c

SEED = 79044661258114
MODES = (2, 0, 1)  # Pilot, ordinary check, antiperiodic check. Unit pi/6.
TAGS = ("angular", "lower", "upper")


def acceptance(tag):
    """Three equally weighted routes, with a uniform control return."""
    if tag == "angular":
        return c.preparation(True)*(8/3)/3
    if tag not in TAGS:
        raise ValueError("Check mobile stock")
    label = 5 if tag == "lower" else 4
    return sum(float(v.amplitude)**2 for v in repair_terms(0, 6) if v.left == label)/3


def field(level, tag, position=None):
    """None denotes the opening before delivery. A position uses the tree route."""
    if level not in (-1, 0, 1) or tag not in TAGS:
        raise ValueError("Check supplier stocks")
    if position is not None and position not in range(6):
        raise ValueError("Check returned position")
    issued = 3*int(position is not None and tag != "upper")
    e, stock = {}, {}
    for j, (site, leaf) in enumerate(zip(c.RING, c.SPOKES, strict=True)):
        sign = (-1)**j
        flux = 3-3*level*sign
        e[leaf, site] = flux+(issued if j == 0 else 0)
        e[c.CYCLE[j]] = Fraction(-3-3*level*sign, 2)
        if position is not None and j < position:
            e[c.CYCLE[j]] += issued
        stock[site] = -3-(issued if j == position else 0)
        stock[leaf] = flux if j else -6+issued
    stock[c.FEED] = 9-3*level
    e[c.FEED, c.SPOKES[0]] = stock[c.FEED]
    total = Counter()
    for (a, b), x in e.items():
        total[a] += x
        total[b] -= x
    if total != stock:
        raise ArithmeticError("Unreturned signed contact")
    return e


@cache
def price(level, tag, position=None):
    return sum(x*x for x in field(level, tag, position).values())/36


def translation(twist):
    """The return from five to zero uses the five edges in reverse order."""
    t = np.roll(np.eye(6), 1, axis=0)
    if twist:
        t[0, 5] = -1
    return t


def matching(twist, first):
    t = translation(twist)
    t[:, 1-first::2] = 0
    return t+t.T


def launch(mode):
    v = np.zeros(6, complex)
    v[::2] = np.exp(1j*mode*pi*np.arange(3)/3)/sqrt(3)
    return v


def pulse(v, twist, first, phase):
    return v+np.expm1(-1j*phase)*(v-matching(twist, first)@v)/2


def word(level, tag, twist, gain, h):
    """Every signed placement has its own field phase. No fitted dispersion."""
    e = np.array([float(price(level, tag, j)) for j in range(6)])
    half = np.diag(np.exp(-.5j*h*e))
    u = half
    for first, length in ((0, h/2), (1, h), (0, h/2)):
        u = pulse(u, twist, first, gain*length)
    return half@u


def clip(a, lo=0., hi=1.):
    b = [max(lo, a[0]), min(hi, a[1])]
    if b[0] > b[1]:
        raise ArithmeticError("Reading outside the admitted branch")
    return b


def complement(a):
    return [1-a[1], 1-a[0]]


def squared_sine(a):
    """Outward extrema of sin² over an angle interval."""
    x = [sin(t)**2 for t in a]
    x += [k % 2 for k in range(ceil(2*a[0]/pi), floor(2*a[1]/pi)+1)]
    return [min(x), max(x)]


def transfer_inverse(p, q):
    """Infer cos² of the mass angle from the two measured arrival frequencies."""
    low, high = clip(p)
    ends = [4*x*(1-x) for x in (low, high)]
    if low <= .5 <= high:
        ends.append(1.)
    return clip(c.ratio(clip(q), [min(ends), max(ends)]))


def energy(cos2, clock):
    return c.ratio([acos(sqrt(x)) for x in reversed(clip(cos2))], clock)


def forecast(cos2, clock, gear, real, count):
    """Use only the pilot, dimer, contact and translation banks."""
    a = [(1+x)/2 for x in clip(real, -1., 1.)]
    z = [1-2*x for x in reversed(c.product(gear, a))]
    if z[0] <= 0:
        raise ValueError("Check kinetic first branch")
    b = c.product(z, z)
    x = c.product(cos2, b)
    phase = [acos(sqrt(y)) for y in reversed(clip(x))]
    oscillation = squared_sine([count*t for t in phase])
    prob = c.ratio(c.product(complement(b), oscillation), complement(x))
    return dict(energy=c.ratio(phase, clock), arrival=clip(prob))


def directional(rng, u, rate, cos2, gear, signed):
    """Resolve the sign on separate two-site launches at the ordinary return."""
    m = energy(cos2, [1., 1.])
    if signed[1] < 0:
        m = [-m[1], -m[0]]
    elif signed[0] <= 0:
        m = [-m[1], m[1]]
    gamma = c.angle(gear)
    d = np.diag(np.exp(-.25j*sum(m)*(-1.)**np.arange(6)))
    estimated = d
    for parity, weight in ((0, .5), (1, 1.), (0, .5)):
        estimated = pulse(estimated, False, parity, weight*sum(gamma)/2)
    # Each word has unit total electric duty and two contact duties.
    error = 3*((m[1]-m[0])+2*(gamma[1]-gamma[0]))+1e-10
    rows = []
    for phase in (1j, -1j):
        v = (np.eye(6)[0]+phase*np.eye(6)[2])/sqrt(2)
        p = abs((np.linalg.matrix_power(u, 3)@v)[0])**2
        prediction = abs((np.linalg.matrix_power(d@estimated, 3)@v)[0])**2
        signal = c.binary(rng, p, rate*3/2)
        rows.append(dict(forecast=clip(c.interval(prediction, error)), observed=signal))
    return rows


def survey(rng, level=1, tag="angular", gain=1., h=1.):
    rate = acceptance(tag)
    clock = c.binary(rng, sin(h/2)**2, 1.)
    time = c.angle(clock)
    gear = c.binary(rng, sin(gain*h/2)**2, rate)
    standard = c.ratio(c.angle(gear), time)
    readings = {}
    for mode in MODES:
        twist = mode % 2
        u = word(level, tag, twist, gain, h)
        t = translation(twist)
        v = launch(mode)
        copies = {}
        for step in (0, 1, 2, 5):
            out = np.linalg.matrix_power(u, step)@v
            if abs(np.vdot(out, out).real-1) > 1e-12:
                raise ArithmeticError("Lost transfer probability")
            if step:
                odd = float(sum(abs(out[1::2])**2))
                copies[step] = c.binary(rng, odd, rate)
            if step in (0, 5):
                phase = np.vdot(t@t@out, out)
                copies[f"phase_{step}"] = [c.binary(rng, np.clip(x, -1., 1.), rate, True)
                                            for x in (phase.real, phase.imag)]
        p, q = (copies[j]["interval"] for j in (1, 2))
        if mode == MODES[0]:
            cos2 = transfer_inverse(p, q)
        copies["measured"] = energy(c.ratio(q, [4*x for x in p]), time)
        copies["forecast"] = forecast(cos2, time, gear["interval"],
                                       copies["phase_0"][0]["interval"], 5)
        readings[mode] = copies

    # A separate quadrature at the exact node. Odd and even retain a common
    # switching phase, so the positive half swap reads only their difference.
    v = launch(3)
    even = matching(True, 0)
    u = word(level, tag, True, gain, h)
    final = pulse(u@((v+even@v)/sqrt(2)), True, 0, pi/2)
    dark = c.binary(rng, float(sum(abs(final[1::2])**2)), rate)
    signed = c.ratio([asin(2*x-1)/2 for x in clip(dark["interval"])], time)
    moving = directional(rng, word(level, tag, False, gain, h), rate, cos2, gear, signed)
    return dict(acceptance=rate, clock=clock, gear=gear, gain=standard, modes=readings,
                directional=moving,
                field_prices=[str(price(level, tag, j)) for j in (None, 0, 1)],
                mass=energy(cos2, time), node=dark, signed=signed)


def work(rng, row):
    """Reopen the same summed exchange and electric meter on both outcomes."""
    v = launch(MODES[0])
    u = word(1, "angular", False, 1., 1.)
    banks = []
    for x in (v, u@v):
        odd = sum(np.linalg.norm(x-matching(False, j)@x)**2 for j in (0, 1))/8
        banks.append(c.binary(rng, odd, row["acceptance"]))
    contrast = c.combine((2., banks[1]["interval"]), (-2., banks[0]["interval"]))
    kinetic = c.product(row["gain"], contrast)
    delta = float(price(1, "angular", 1)-price(1, "angular", 0))
    electric = c.combine((delta, row["modes"][MODES[0]][1]["interval"]))
    return dict(banks=banks, kinetic=kinetic, electric=electric,
                total=c.combine((1., kinetic), (1., electric)))


def run():
    rng = np.random.default_rng(SEED)
    data = dict(seed=SEED, attempts=c.STARTS, contacts=c.contacts(),
                standard=survey(rng), half_gain=survey(rng, gain=.5),
                half_dwell=survey(rng, h=.5), flat=survey(rng, 0),
                reversed=survey(rng, -1), single=survey(rng, tag="lower"),
                neutral=survey(rng, tag="upper"))
    data["work"] = work(rng, data["standard"])
    return data


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
