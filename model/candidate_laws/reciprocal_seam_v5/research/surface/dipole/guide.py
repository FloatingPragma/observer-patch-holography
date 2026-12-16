"""Later leaf arrivals and the cost of loading a charged port of the receiving cell."""

from math import log, sqrt

import numpy as np

from .....reciprocal_seam.electric import swap_term
from .. import leaves

TRIALS = 2**44
RISK = 1e-9
RADIUS = sqrt(log(2/RISK)/(2*TRIALS))+2e-11


def feed(edges, pair, count):
    """Charge all changes of the active matching, including activation and recovery."""
    a, b = pair
    sector, _ = leaves.launch(edges, a, 5)
    slot = sector.owners.index(b)
    layers = sector.layers
    last, = (i for i, layer in enumerate(layers) if any(b in edges[k] for k in layer))
    steps = (count-1)*len(layers)+last+1
    old = paid = positive = 0.
    for j in range(steps):
        group = layers[j % len(layers)]
        bank = sector.work(sector.evolve(j), group)
        change = bank["exchange"]-old
        paid += change
        positive += max(0., change)
        old = sector.work(sector.evolve(j+1), group)["exchange"]
    paid -= old
    last = sector.distribution(steps)
    field = sum(last[w]*np.dot(f, f)/18
                for w, f in zip(sector.words, sector.fluxes, strict=True))
    if abs(field-paid) > 2e-10:
        raise ArithmeticError("Inconsistent guide work")
    probability = sum(p for w, p in last.items() if w[slot] == 5)
    # A separate, supplied empty docking link. All misses remain parked outside.
    moved = swap_term(5, 0, 0)
    if (moved.left, moved.right, moved.flux) != (0, 5, 3):
        raise ArithmeticError("Loader")
    return dict(probability=float(probability), net=float(paid), positive=float(positive),
                loading=float(probability*moved.flux**2/18))


def survey(level):
    edges = leaves.guide(level)
    scans = leaves.scans(edges, 5, 13)
    names = sorted({a for a, _ in scans})
    pair = names[1], names[0]
    costs = feed(edges, pair, 8)
    if abs(costs["probability"]-scans[pair][7]) > 2e-11:
        raise ArithmeticError("Wrong detector stop")
    errors = []
    for (a, b), history in scans.items():
        rng = np.random.default_rng([2026120113, 63, level, a, b])
        p = history[[7, 12]]
        observed = rng.binomial(TRIALS, p)/TRIALS
        if (a, b) == pair:
            measured = float(observed[0])
        errors.extend(abs(observed-p))
    if max(errors) > RADIUS or measured <= RADIUS:
        raise ArithmeticError("Unresolved feed")
    return dict(level=level, address=pair, measured=measured, errors=float(max(errors)),
                rates=len(errors), **costs)


if __name__ == "__main__":
    for size in range(1, 5):
        print(survey(size), flush=True)
