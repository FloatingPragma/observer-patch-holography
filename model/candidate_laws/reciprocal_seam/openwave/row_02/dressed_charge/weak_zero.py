"""Prepare the measured angular excitation from a zero-exchange singlet."""

from functools import cache
from itertools import product
import json
from math import comb, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from . import weak_pair as p

w = p.w
SEED = 79044661258015
# A's three physical ports, in the order of the supplied comparisons.
CONTACTS = ((2, 1553752996, 1), (8, 1553752667, 10), (0, 1553752688, 3))
PEERS = (0, 6, 6)
KEPT = (5, 4, 5)
START = (-6, -6, -6)


def services(length=3):
    """Keep the coin multiplicities and all quiet histories."""
    p.check_opening()
    for x, end, y in CONTACTS:
        if (p.A, x, end, y) not in p.passage.GATES:
            raise ValueError("Check central contact")
    table = []
    for before in product((0, 6), repeat=length):
        mass = comb(12-length, 6-before.count(6))/comb(12, 6)
        slots = [repair_terms(a, b, e) for a, b, e in
                 zip(before, PEERS[:length], START[:length], strict=True)]
        for row in product(*slots):
            v = mass
            for term in row:
                v *= float(term.amplitude)**2
            table.append((tuple(t.left for t in row), tuple(t.flux for t in row), v))
    return table


def slow_projector():
    """On the antisymmetric two-single subspace take exchange price below two."""
    adj = w.ob.marker.geometry()[0]
    odd = (np.eye(12)-np.eye(12)[w.ob.chamber()[2]])/2
    slow = (np.eye(12)+adj/sqrt(5))@odd/2
    difference = np.array([slow[j]-slow[i] for i, j in w.ob.WORDS])/sqrt(24)
    return difference@difference.T


@cache
def intermediate():
    # The first two contacts replace D,V by L,U, without current.
    v = slow_projector()[:, w.ob.WORDS.index((8, 2))]
    prob = float(v@v)
    return v/sqrt(prob), prob


def three_sharp():
    v = np.zeros(660)
    v[w.WORDS.index((8, 0, 2))] = 1.
    return v


def single():
    """One service, conditional on the V and the lower. Uniform spectator sum."""
    v = np.zeros(12)
    v[0] = 1.
    return v


def launch(name, wait=0.):
    """Incident weight, accepted column and column before the final test."""
    if name == "one":
        v = single()
        return .25, v.mean()*np.ones(12), v
    if name == "direct":
        rate = sum(v for row, _, v in services() if row == KEPT)
        v = three_sharp()
    elif name == "prepared":
        r, prob = intermediate()
        # D,V has probability 3/11. Then retain three ordered weak outcomes.
        # The third vacancy amplitude is part of the issued column.
        rate = sum(q for row, _, q in services(2) if row == KEPT[:2])*prob/2
        v = p.issued(0, p.gates(wait)[0]@r)
    else:
        raise ValueError("Unknown preparation")
    return rate, w.select(v)[2][0], v


@cache
def evolution(t, one):
    if one:
        return expm(-.5j*t*(5*np.eye(12)-w.ob.marker.geometry()[0]))
    return w.dwell(t)


def field():
    terms = [repair_terms(6-q, q, e) for q, e in zip(PEERS, START, strict=True)]
    cost = 0.
    for q, left, initial, events in zip(PEERS, KEPT, START, terms, strict=True):
        if CHARGE_THIRDS[q]+(6 if q == 0 else 9) != -initial:
            raise ArithmeticError("Unbalanced support")
        e, = {term.flux for term in events if term.left == left}
        cost += (e**2-initial**2)/36
    return cost


def fringe(t, name, gain=1., middle=False):
    """Compare waiting after formation with waiting before or between services."""
    if middle and name != "prepared":
        raise ValueError("No reference stop")
    rate, early, _ = launch(name)
    late = launch(name, gain*t)[1] if middle else early
    weight = float(np.vdot(early, early).real)
    first = evolution(gain*t, name == "one")@early
    value = np.vdot(first, late)*np.exp(1j*t*field())/weight
    return rate*weight, value


def run():
    rng = np.random.default_rng(SEED)
    clocks = [p.sample(rng, 1., np.exp(1j*t)) for t in p.WAITS]
    data = {}
    settings = dict(parked=("prepared", 0.), prepared=("prepared",), direct=("direct",),
                    one=("one",), last=("prepared", 1., True), half=("prepared", .5))
    for label, args in settings.items():
        cases = [fringe(t, *args) for t in p.WAITS]
        counts = [p.sample(rng, a, b) for a, b in cases]
        data[label] = dict(success=cases[0][0], counts=counts, price=p.price(counts, clocks))
    off = data["parked"]["price"]
    corrected = {k: p.difference(d["price"], off) for k, d in data.items() if k != "parked"}
    stages = p.difference(data["prepared"]["price"], data["last"]["price"])
    # Separate bank from a sharp six-double word. Do not copy which
    # sites were doubles after the zero-exchange flag.
    output = {}
    for k, d in data.items():
        prepared = int(rng.binomial(p.TRIALS, 1/comb(12, 6)))
        output[k] = [prepared, int(rng.binomial(prepared, d["success"]))]
    return dict(seed=SEED, trials=p.TRIALS, clocks=clocks, data=data,
                from_sharp=output,
                corrected=corrected, reference=stages)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
