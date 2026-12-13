"""Separate a local current exposure from a setting count and a recorder phase."""

import cmath
from functools import cache
from hashlib import sha256
import json
from math import asin, cos, log, pi, sin, sqrt

import numpy as np

from ....coupled.electric_audit import operator_state_tables
from ..coherent_reference.split import measure as split
from . import weak_coast as c

SEED, TRIALS = 79044661258127, 2**42
SOURCE = "de22e7e22fa85081b41e7936952d7fffa02ecd9c85d8c921a05fe6d6c66a6e40"
RADIUS = sqrt(log(8192/.01)/(2*TRIALS))+1e-10
STEP, GAP = pi/6, (5-sqrt(5))/2
Z = 1553752644
# Port p has positive and adjoint trial indices 2p+1 and 2p+2.
WORDS = dict(idle=(), compact=(3, 4), expanded=(3,)*12, flip=(3, 5)*6,
             positive=(3, 5), negative=(4, 6), swap=())


def units(name):
    if name == "swap":
        return 12
    return sum(1 if i % 2 else 11 for i in WORDS[name])


@cache
def source():
    if sha256(split.source.OUT.read_text(encoding="utf-8").encode()).hexdigest() != SOURCE:
        raise ValueError("Check opening receipt")
    data, terms, echo, receiver, _ = split.apparatus()
    edges = {frozenset(e) for e in c.contacts()}
    if not all(frozenset(e) in edges for e in ((split.A, split.H), (split.A, split.B),
                                               (split.H, Z))):
        raise ValueError("Check split, storage and return contacts")
    if data["lead"] != 79044661257994 or not terms:
        raise ValueError("Check opening")
    return echo, receiver


@cache
def matrix(word):
    u = np.eye(2, dtype=complex)
    for i in word:
        u = pulses()[i]@u
    if abs(u[0, 1])+abs(u[1, 0]) > 1e-12:
        raise ValueError("Reader leaves a charged output")
    return u


@cache
def pulses():
    return operator_state_tables()[1][:25, 3:, 3:]


@cache
def analysers():
    # The same inventory of positive settings, in opposite orders.
    return (matrix((9,)*6+(3,)*6), matrix((3,)*6+(9,)*6))


def probabilities(name, parked, weak=0., cost=0., recorder=0., current=0., switch=0.,
                  marked=False):
    """Keep both collar coins, both middle charges and every final result.

    weak multiplies occupied material duration. cost charges each occupied
    current instruction. current and switch allow separate apparatus errors
    per unit duration in current and exchange operations.
    """
    echo, receiver = source()
    t = STEP*units(name)
    here = not parked
    drive = matrix(WORDS[name]) if here else np.eye(2)
    extra = weak+(switch if name == "swap" else current)
    # The final analyser is always applied after the return to H.
    lag = recorder+12*(STEP*(weak+current)+cost)
    if here:
        lag += extra*t+cost*len(WORDS[name])
    out = []
    for analyser in analysers():
        weak_turn = analyser@drive
        # The charged middle flag is separate. Its return carries no
        # visibility with the neutral outputs, even on the parked route.
        phase = np.ones(5, complex)
        phase[receiver == 4] = weak_turn[0, 0]
        phase[receiver == 5] = weak_turn[1, 1]
        out.append(split.counts(echo, receiver, phase, lag, mark_blank=marked))
    return np.array(out)


def fringe(scores):
    a, b = analysers()[0][0, 0].real, analysers()[0][0, 0].imag
    return complex((scores[0]+scores[1])/a, (scores[0]-scores[1])/b)


def quadrant(z, error):
    if abs(z) <= error:
        raise ValueError("No resolved phase")
    return cmath.phase(z), asin(error/abs(z))


def bank(rng, name, parked, **settings):
    counts = [rng.multinomial(TRIALS, p.ravel()).reshape(p.shape)
              for p in probabilities(name, parked, **settings)]
    z = fringe([split.score(row/TRIALS) for row in counts])
    angle, err = quadrant(z, 10*RADIUS)
    return dict(counts=[x.tolist() for x in counts], angle=angle, error=err)


def hand(rng, ticks):
    """The port-zero hand on matched copies, during the word only."""
    a = GAP*STEP*ticks
    clicks = [int(rng.binomial(TRIALS, 1/6+x/(4*sqrt(3)))) for x in (cos(a), sin(a))]
    z = 4*sqrt(3)*(complex(*clicks)/TRIALS-complex(1, 1)/6)
    angle, err = quadrant(z, 4*sqrt(6)*RADIUS)
    return dict(clicks=clicks, angle=angle, error=err)


def clocks(rng):
    banks = {key: hand(rng, ticks) for key, ticks in
             [("one", 1), *((k, units(k)) for k in WORDS)]}
    one, ref = banks["one"], banks["idle"]
    small = one["angle"]-ref["angle"]
    if not one["error"]+ref["error"] < small < pi-one["error"]-ref["error"]:
        raise ArithmeticError("Unresolved one-pulse hand")
    for key, b in banks.items():
        ticks = 1 if key == "one" else units(key)
        raw = b["angle"]-ref["angle"]
        value = raw+2*pi*round((ticks*small-raw)/(2*pi))
        err = b["error"]+ref["error"]
        if abs(value-ticks*small)+err+ticks*(one["error"]+ref["error"]) >= pi:
            raise ArithmeticError("Unresolved winding")
        b["duration"] = c.interval(value/GAP, err/GAP)
    return banks


def relative(banks, name):
    """Remove a shared drift and constant route phases."""
    phase = 0.
    error = 0.
    for key, sign in ((name, 1), ("idle", -1)):
        a, b = banks[key]
        phase += sign*(a["angle"]-b["angle"])
        error += a["error"]+b["error"]
    return phase, error


def corrected(banks, name):
    phase, error = relative(banks, name)
    value = cmath.phase(cmath.exp(1j*phase)*matrix(WORDS[name])[0, 0])
    if abs(value)+error >= pi:
        raise ValueError("Unresolved phase winding")
    return c.interval(value, error)


def inverse(readings, times):
    a, b = (readings[k] for k in ("compact", "expanded"))
    t, u = (times[k]["duration"] for k in ("compact", "expanded"))
    determinant = c.combine((12., t), (-2., u))
    rate = c.ratio(c.combine((12., a), (-2., b)), determinant)
    cost = c.ratio(c.combine((1., c.product(t, b)), (-1., c.product(u, a))), determinant)
    predictions = {}
    for key in ("positive", "negative", "flip", "swap"):
        predictions[key] = c.combine((1., c.product(times[key]["duration"], rate)),
                                     (len(WORDS[key]), cost))
    return dict(rate=rate, instruction=cost, predicted=predictions,
                exchange=c.ratio(readings["swap"], times["swap"]["duration"]))


def survey(rng, times, weak=0., cost=0., drift=False, current=0., switch=0.):
    records = {}
    for k in WORDS:
        # The comparison permits a different common collar phase on every word
        # plus a different fixed return phase on the two storage settings.
        common = .29*cos(units(k)/3)+.04*len(WORDS[k]) if drift else 0.
        records[k] = [bank(rng, k, park, weak=weak, cost=cost, current=current, switch=switch,
                           recorder=common+.13*park*drift) for park in (False, True)]
    readings = {k: corrected(records, k) for k in WORDS if k != "idle"}
    raw = {}
    for k in ("compact", "expanded", "flip", "swap"):
        phase, error = relative(records, k)
        raw[k] = [max(-1., cos(phase)-error), min(1., cos(phase)+error)]
    return dict(records=records, phases=readings, raw_cosine=raw, **inverse(readings, times))


def run():
    rng = np.random.default_rng(SEED)
    times = clocks(rng)
    return dict(seed=SEED, trials=TRIALS, clocks=times, native=survey(rng, times),
                drift=survey(rng, times, cost=.01, drift=True),
                first=survey(rng, times, 3/32, .01, True),
                shifted=survey(rng, times, 7/32, .01, True),
                only_current=survey(rng, times, cost=.01, drift=True, current=7/32),
                both_controls=survey(rng, times, cost=.01, drift=True,
                                     current=7/32, switch=7/32))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
