"""An electric impulse and a matched neutral launch on six enrolled contacts."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import pairwise
import json
from math import asin, log, pi, sin, sqrt

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms
from ..light_balance.support import measure as support
from . import weak_orbital as w

SEED, STARTS = 79044661258111, 2**61
RECEIPT = "b9ab1456fadcd6cb4de9f6eff6dd9a6458d82513b3a516452cc083dcaad3b870"
RING = (1553752996, 1553753016, 1553752968, 1553752644, 1553752688, 1553752664)
SPOKES = (1553752999, 1553753019, 1553752971, 1553752647, 1553752691, 1553752667)
FEED = 1553752997
CYCLE = tuple(pairwise(RING+(RING[0],)))
TRIPLE = (4, 2, 10)
STEPS = 16
PILOTS = (pi/4, -pi/4, pi/2, -pi/2)
HOLD = .5
WAITS = (0, 1, 2, 8)


def contacts():
    """Only edges from complete reciprocal faces of the same authenticated block."""
    src = support.l
    data = json.loads(src.checked(support.OUT.read_text(encoding="utf-8").encode(), RECEIPT))
    key = ("release", "run", "manifest_sha256", "index_sha256", "block", "lead")
    if tuple(data[k] for k in key) != (
            src.RELEASE, src.RUN, src.MANIFEST, src.INDEX, src.BLOCK, 79044661257994):
        raise ValueError("Check aperture provenance")
    source = data["source"]
    faces = source["faces"]+[v["face"] for v in source["neighbours"] if not v["abstentions"]]
    enrolled = {frozenset(edge) for f in faces for edge in support.walk(f)}
    used = CYCLE+tuple(zip(SPOKES, RING, strict=True))+((FEED, SPOKES[0]),)
    if not all(frozenset(e) in enrolled for e in used):
        raise ValueError("Missing complete reciprocal comparison")
    return used


def opening(charged=None, n=0):
    """Signed thirds after n transfers. None denotes the two incoming blanks."""
    if (charged is None and n) or (charged is False and n not in range(6)):
        raise ValueError("No winding label for this input")
    field = {(a, b): 3 for a, b in zip(SPOKES, RING, strict=True)}
    field[FEED, SPOKES[0]] = 9
    field[SPOKES[0], RING[0]] += 3*bool(charged)
    turns, j = divmod(n, 6)
    for i, edge in enumerate(CYCLE):
        field[edge] = Fraction(-3, 2)+3*bool(charged)*(turns+(i < j))
    expected = dict.fromkeys(RING, -3) | dict.fromkeys(SPOKES, 3) | {FEED: 9}
    expected[RING[j]] -= 3*bool(charged)
    expected[SPOKES[0]] = -6+3*bool(charged)
    measured = Counter()
    for (a, b), e in field.items():
        measured[a] += e
        measured[b] -= e
    if measured != expected:
        raise ArithmeticError("Unreturned electric charge")
    return field


@cache
def preparation(charged):
    """Both strict coins for each selected order. Both angular filters must pass."""
    tag = (4, 5, 5) if charged else (5, 4, 4)
    other = tuple(9-x for x in tag)
    rate = 1/(12*66)
    change = 0
    for incoming, x, y in zip(((6, 0), (0, 6), (0, 6)), tag, other, strict=True):
        terms = [v for v in repair_terms(*incoming) if (v.left, v.right) == (x, y)]
        if len(terms) != 2 or terms[0].flux != terms[1].flux:
            raise ArithmeticError("Check strict orders")
        rate *= sum(float(v.amplitude)**2 for v in terms)
        change += terms[0].flux
    if (change != -3*charged or sum(CHARGE_THIRDS[x] for x in tag) != -3+change
            or sum(CHARGE_THIRDS[x] for x in other) != -6-change):
        raise ArithmeticError("Check charge and donor stock")
    raw = np.zeros(660)
    raw[w.WORDS.index(TRIPLE)] = 1.
    low = w.select(raw)[2][0]
    return rate*float(low@low)**2*3/8  # Four-path control, uniform return.


def price(n):
    """Excess over the launch electric reading, for the charged column."""
    turns, r = np.divmod(n, 6)
    return (6*turns*(turns-1)+2*turns*r)/4


def packet(q, charged, load=False):
    """Wind opposite to the kick, wait 2|q|, then undo every swap."""
    v = np.array([1., 2., 1.])/sqrt(6)
    sites = np.arange(2, 5)
    if load:
        return v*np.exp(1j*q*sites)
    extra = price(sites-6*int(np.sign(q)))-price(sites) if charged else 0
    return v*np.exp(-2j*abs(q)*extra)


def matching(v, parity, angle):
    """Apply the three disjoint whole-word odd-parity phases of one matching."""
    a = np.arange(parity, len(v), 2)
    b = (a+1) % len(v)
    delta = np.expm1(-1j*angle)*(v[a]-v[b])/2
    v[a] += delta
    v[b] -= delta


def release(launch, charged, wait, gain=1., first=0, counter=False):
    """Finite symmetric pulse word. A charged path cannot reach the array wrap."""
    if wait < 0 or int(wait) != wait or first not in (0, 1):
        raise ValueError("Check pulse word")
    if charged and counter:
        raise ValueError("The charged comparison has its own winding record")
    steps = STEPS*int(wait)
    width = 6*(steps//2+2) if charged or counter else 0
    n = np.arange(-width, 6+width)
    v = np.zeros(len(n), complex)
    v[width+2:width+5] = launch
    field = np.exp(-.5j*price(n)/STEPS) if charged else 1.
    for _ in range(steps):
        v *= field
        matching(v, first, gain/(2*STEPS))
        matching(v, 1-first, gain/STEPS)
        matching(v, first, gain/(2*STEPS))
        v *= field
    if abs(np.vdot(v, v).real-1) > 1e-11:
        raise ArithmeticError("Lost probability")
    return n, v


def signs(v):
    """Mean forward sign after a positive half swap and odd fraction before it."""
    current = odd = 0.
    for parity in (0, 1):
        a = v[parity::2]
        b = np.roll(v, -1)[parity::2]
        current += np.sum(abs(b+1j*a)**2-abs(a+1j*b)**2)/4
        odd += np.sum(abs(a-b)**2)/4
    return float(current), float(odd)


def records(q, charged, wait, gain=1., load=False, counter=False):
    """Both matching orders, chosen by a fresh fair coin on every attempt."""
    launch = packet(q, charged, load)
    routes = [release(launch, charged, wait, gain, i, counter) for i in (0, 1)]
    n = routes[0][0]
    p = sum(abs(v)**2 for _, v in routes)/2
    current, odd = np.mean([signs(v) for _, v in routes], axis=0)
    return n, p, float(current), float(odd)


def interval(mean, radius):
    return [float(mean-radius), float(mean+radius)]


def combine(*terms):
    """Enclose a linear combination of interval-valued observer reports."""
    return [sum(c*x[i if c > 0 else 1-i] for c, x in terms) for i in (0, 1)]


def product(a, b):
    values = [x*y for x in a for y in b]
    return [min(values), max(values)]


def ratio(a, b):
    if b[0] <= 0:
        raise ValueError("Unresolved positive denominator")
    return product(a, [1/b[1], 1/b[0]])


def slope(readings):
    """Only launch separations one and two enter the odd response."""
    a, b, c, d = readings
    return combine((1., a), (-1., b), ((1-sqrt(2))/2, c), ((sqrt(2)-1)/2, d))


def predict(readings):
    """Interpolate the odd part on an independent launch at HOLD."""
    a, b, c, d = readings
    u, v = sin(2*HOLD)/2, (sin(HOLD)-sin(2*HOLD)/sqrt(2))/2
    return combine((u, a), (-u, b), (v, c), (-v, d))


def radius(count):
    return sqrt(log(8192/.01)/(2*count))+1e-10


def binary(rng, probability, acceptance, signed=False):
    n = int(rng.binomial(STARTS, acceptance))
    hits = int(rng.binomial(n, (1+probability)/2 if signed else probability))
    value = 2*hits/n-1 if signed else hits/n
    return dict(failures=STARTS-n, hits=hits,
                interval=interval(value, (2 if signed else 1)*radius(n)))


def angle(bank):
    return [2*asin(sqrt(x)) for x in bank["interval"]]


def survey(rng, charged, gain=1., load=False):
    accept = preparation(charged)
    # Independent dimer and whole-word parity clocks, starting from one end.
    clock = binary(rng, sin(.5)**2, 1.)
    gear = binary(rng, sin(gain/2)**2, accept)
    scale = ratio(angle(gear), angle(clock))
    momenta, work, delays = [], [], {}
    for q in PILOTS:
        v = packet(q, charged, load)
        banks = [binary(rng, np.vdot(v[:-d], v[d:]).imag, accept, True) for d in (1, 2)]
        impulse = combine((2., banks[0]["interval"]), (-1., banks[1]["interval"]))
        momenta.append(dict(banks=banks, interval=impulse))
    for q in (0., pi/2):
        work.append(binary(rng, records(q, charged, 0, gain, load)[3], accept))
    curvature = product(scale, combine((2., work[1]["interval"]), (-2., work[0]["interval"])))
    impulse = slope([m["interval"] for m in momenta])
    for t in WAITS:
        banks = []
        for q in (*PILOTS, -HOLD, HOLD):
            n, p, j, _ = records(q, charged, t, gain, load)
            banks.append(binary(rng, j, accept, True))
        pilots = [b["interval"] for b in banks[:-2]]
        velocity = product(scale, slope(pilots))
        odd = combine((.5, banks[-1]["interval"]), (-.5, banks[-2]["interval"]))
        # A fresh endpoint bank at the held-out kick. No path read during flight.
        kept = int(rng.binomial(STARTS, accept))
        counts = rng.multinomial(kept, p)
        end = dict(failures=STARTS-kept, first=int(n[0]), counts=counts.tolist(),
                   home=interval(counts[n % 6 == 0].sum()/kept, radius(kept)))
        if charged:
            end["displacement"] = interval(counts@(n-3)/kept, (len(n)-1)*radius(kept))
        delays[t] = dict(banks=banks, velocity_slope=velocity, end=end,
                         forecast=predict(pilots), held_odd=odd,
                         held_velocity=product(scale, banks[-1]["interval"]))
        if velocity[0] > 0 and impulse[0] > 0:
            delays[t]["inertia"] = ratio(impulse, velocity)
    return dict(clock=clock, gear=gear, gain=scale, momentum=momenta, impulse_slope=impulse,
                work=work, curvature=curvature, delays=delays)


def flight(rng, row, gain):
    """Direct mean speed from the two-exposure displacement, without a current probe."""
    banks = []
    for q in PILOTS:
        n, p, _, _ = records(q, True, 2, gain)
        kept = int(rng.binomial(STARTS, preparation(True)))
        counts = rng.multinomial(kept, p)
        banks.append(dict(failures=STARTS-kept, first=int(n[0]), counts=counts.tolist(),
                          displacement=interval(counts@(n-3)/kept, (len(n)-1)*radius(kept))))
    travel = slope([b["displacement"] for b in banks])
    speed = ratio(travel, [2*x for x in angle(row["clock"])])
    return dict(banks=banks, speed_slope=speed, inertia=ratio(row["impulse_slope"], speed))


def run():
    rng = np.random.default_rng(SEED)
    bills = [sum(e*e for e in opening(x).values())/36 for x in (None, True, False)]
    data = dict(seed=SEED, starts=STARTS, contacts=contacts(), acceptance=preparation(True),
                field_prices=list(map(str, bills)), charged=survey(rng, True),
                neutral=survey(rng, False), matched=survey(rng, False, load=True),
                half=survey(rng, True, .5))
    n, p, _, _ = records(HOLD, False, 2, load=True, counter=True)
    data["neutral_with_counter"] = binary(rng, p[n % 6 == 0].sum(), preparation(False))
    for key, gear in (("charged", 1.), ("half", .5)):
        data[key]["flight"] = flight(rng, data[key], gear)
    return data


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
