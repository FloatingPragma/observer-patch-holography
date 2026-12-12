"""Two reciprocal current flags on the angular doublet from the zero blank."""

from functools import cache
import json
from math import acos, pi, sqrt

import numpy as np

from . import weak_zero as z

w, p = z.w, z.p
SEED = 79044661258017
STEPS = (0, 1, 2, 4, 6)
WAIT = .25
BATCH, BLOCKS = 2**46, 4096
TRIALS = BATCH*BLOCKS


def check(ok, text):
    if not ok:
        raise ValueError(text)


def stage():
    """Open Z and B to two fresh services without importing any stock."""
    check(z.CONTACTS == ((2, 1553752996, 1), (8, 1553752667, 10), (0, 1553752688, 3)),
          "Booking changed")
    staging = []
    for k, ((_, peer, remote), right, left, initial) in enumerate(
            zip(z.CONTACTS, z.PEERS, z.KEPT, z.START, strict=True)):
        stock = [1, 2, 3]*(2 if k == 0 else 3)
        stock += [0]*(11-len(stock))
        stock.insert(remote, right)
        def charge():
            return sum(z.CHARGE_THIRDS[i] for i in stock)

        check(charge() == -initial, "Peer opening")
        kept = [x for x in z.repair_terms(6-right, right, initial) if x.left == left]
        check(len(kept) == 2 and {t.collar[0] for t in kept} == {0, 1} and
              len({(t.right, t.flux) for t in kept}) == 1, "Service branches")
        item = kept[0]
        stock[remote] = item.right
        check(charge() == -item.flux and item.right in (4, 5), "Peer service")
        # A peer single always makes a quiet comparison.
        for i in (0, 4, 5, 6):
            quiet, = z.repair_terms(i, item.right, item.flux)
            check((quiet.left, quiet.right, quiet.flux) == (i, item.right, item.flux),
                  "Passive guard")
        if k == 2:
            continue
        low = stock.index(0)
        stock[low], stock[remote] = stock[remote], stock[low]
        check(stock[remote] == 0 and charge() == 6 and item.flux == -6, "Vacancy staging")
        staging.append((peer, remote, low))
    # No interference between different inputs after tracing the probed stocks.
    previous = set()
    for i in (0, 4, 5, 6):
        outcomes = z.repair_terms(i, 0, -6)
        slots = {(t.left, t.right, t.collar, t.flux) for t in outcomes}
        check(not slots.intersection(previous), "Probe erases an input")
        previous.update(slots)
        check(sum(t.amplitude**2 for t in outcomes) == 1, "Incomplete probe")
        for t in outcomes:
            check(t.flux in (-6, -3) and z.CHARGE_THIRDS[t.right] == -6-t.flux and
                  z.CHARGE_THIRDS[t.left]-z.CHARGE_THIRDS[i] == 6+t.flux, "Reciprocal write")
        changed = sum(t.amplitude**2 for t in outcomes if t.flux == -3)
        check(2*changed == int(i == 6), "Charged rate")
    return staging


@cache
def certificate():
    """Compress the distance-two count on all eight columns, including interference."""
    adj, chart, _ = w.ob.marker.geometry()
    outer = ((adj@adj > 0) & (adj == 0) & (np.eye(12) == 0)).astype(np.int64)
    turns = chart[::2, [z.CONTACTS[0][0], z.CONTACTS[1][0]]]
    check(sorted(map(tuple, turns)) == list(map(tuple, np.argwhere(outer))) and
          np.all(outer.sum(axis=1) == 5), "Ordered orbit")
    n = np.array([outer[i, j]+outer[j, k]+outer[i, k] for i, j, k in w.WORDS])
    h, c, transform = [a.astype(np.int64) for a in w.chamber()]
    d = h-10*np.eye(66, dtype=np.int64)
    v = transform@c
    check(np.array_equal(c@c, 30*c) and np.array_equal(d@c, c@d)
          and np.array_equal(d@d@c, 10*c) and np.array_equal(v.T@v, 66*30*c),
          "Angular compression")
    # Q = 270 [220 N - 310 P - 23 D P] in the normalized pair representation.
    q = v.T@(n[:, None]*v)-9*(310*c+23*d@c)
    check(not (d@q+q@d).any() and np.array_equal(q@q, 270**2*1210//30*c),
          "Coherent response")
    return n


def distribution(pair):
    """Both signs on a randomly rotated chamber. Order 00,01,10,11."""
    word = w.chamber()[2]@pair
    weights = abs(word)**2
    both = (15+weights@certificate()/weights.sum())/432
    single = 5/24
    return np.array([1-2*single+both, single-both, single-both, both])


def energy(probability):
    return (47520*probability-1690)/23


def sample(rng, success, law):
    """Fixed starts at the blank. Keep every failure and all four outputs."""
    accepted = int(rng.binomial(BATCH, success, size=BLOCKS).sum())
    # The multinomial assigns the rounding remainder to its last cell.
    # Forbid impossible final flags even in banks larger than 2**53.
    support = np.flatnonzero(law)
    hits = np.zeros(len(law), dtype=np.int64)
    hits[support] = rng.multinomial(accepted, np.asarray(law)[support])
    return [TRIALS-accepted, *map(int, hits)]


def interval(counts, cells=(4,)):
    n = sum(counts[1:])
    check(len(counts) == 5 and min(counts) >= 0 and sum(counts) == TRIALS and n > 0,
          "Incomplete contact reading")
    prob = sum(counts[i] for i in cells)/n
    eps = sqrt(p.TAIL/n)+1.e-9
    return prob-eps, prob+eps


def product(x, y):
    values = [a*b for a in x for b in y]
    return min(values), max(values)


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def phase(first, second):
    """Bound cos(theta) from p(0)-p(2t) divided by p(0)-p(t)."""
    check(first[0] > 0 and second[0] > 0, "No resolved contrast")
    lo, hi = second[0]/(2*first[1])-1, second[1]/(2*first[0])-1
    check(-1 < lo < hi and lo < 1, "Unresolved cosine")
    return lo, min(hi, 1)


def decode(counts, tick):
    """Real direct preparation. The last exposure is reserved for prediction."""
    readings = {j: interval(counts[j]) for j in STEPS}
    drop = {j: p.difference(readings[0], readings[j]) for j in (1, 2, 4)}
    t, dt = p.angle(tick)
    short = phase(drop[1], drop[2])
    check(0 < t-dt and 10*(t+dt) < pi and short[0] > 0, "Clock can wrap")
    lo, hi = phase(drop[2], drop[4])
    check(hi < 1, "Long beat unresolved")
    check(overlap((2*short[0]**2-1, 2*short[1]**2-1), (lo, hi)), "Inconsistent beat")
    gap = (acos(hi)/(2*(t+dt)), acos(lo)/(2*(t-dt)))
    amp = product(drop[2], (1/(1-lo), 1/(1-hi)))
    centre = p.difference(readings[0], amp)
    # 1-cos(3u) = (1-cos(u)) (1+2cos(u))^2.
    check(lo > -.5, "Prediction branch")
    sixth = p.difference(readings[0], product(drop[2], ((1+2*lo)**2, (1+2*hi)**2)))
    check(overlap(sixth, readings[6]), "Held-out contact")
    return dict(cosine=(lo, hi), gap=gap, mean=list(map(energy, centre)),
                uncorrected=list(map(energy, readings[0])), sixth=sixth,
                measured_sixth=readings[6])


def bank(name, index):
    rate, _, word = z.launch(name)
    pair = w.select(word)
    vector = pair[1] if index is None else pair[2][index]
    norm = float(np.vdot(vector, vector).real)
    return rate*norm, vector/sqrt(norm)


def sweep(rng, tick, gain):
    ok, pair = bank("direct", None)
    data = {n: sample(rng, ok, distribution(w.dwell(n*WAIT*gain)@pair)) for n in STEPS}
    decoded = decode(data, tick)
    return dict(counts=data, gain=gain, exposure_work=[gain*x for x in decoded["mean"]],
                **decoded)


def run():
    staging = stage()
    rng = np.random.default_rng(SEED)
    zero = z.run()
    # Price the upper line with the same direct services, clock and parked meter.
    ok, high = bank("direct", 1)
    phases = [p.sample(rng, ok, np.vdot(w.dwell(t)@high, high)*np.exp(1j*t*z.field()))
              for t in p.WAITS]
    cost = p.difference(p.price(phases, zero["clocks"]), zero["data"]["parked"]["price"])
    results = {}
    for key, name, index in (("slow", "prepared", 0), ("low", "direct", 0),
                             ("high", "direct", 1)):
        accepted, pair = bank(name, index)
        counts = sample(rng, accepted, distribution(pair))
        joint = interval(counts)
        price = list(map(energy, joint))
        clock = cost if index else zero["corrected"][name]
        check(overlap(price, clock), "Disagreement with the neutral clock")
        results[key] = dict(counts=counts, success=accepted, joint=joint, price=price,
                            clock=clock, first=interval(counts, (3, 4)),
                            second=interval(counts, (2, 4)))
    tick = p.sample(rng, 1., np.exp(1j*WAIT))
    coherent, half = [sweep(rng, tick, gain) for gain in (1., .5)]
    check(overlap(coherent["gap"], p.difference(cost, results["low"]["clock"])),
          "Beat and phase prices")
    check(not overlap(coherent["uncorrected"], coherent["mean"]), "Interference control")
    check(not overlap(half["gap"], coherent["gap"]), "Gain control")
    clock = {k: zero["data"][k]["counts"] for k in ("prepared", "direct", "parked")}
    clock.update(neutral=zero["clocks"], high=phases)
    return dict(seed=SEED, trials=TRIALS, staging=staging, selected=results, phase_counts=clock,
                tick=tick, coherent=coherent, half=half)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
