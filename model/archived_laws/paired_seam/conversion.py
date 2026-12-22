"""Local singlet conversion. A clock comparison with number detectors only."""

from dataclasses import dataclass
from math import acos, asin, sin, sqrt

from .cell import weights
from .experiment import outcomes
from .reader import Band, resolve
from .sector import Law, Pair


@dataclass(frozen=True)
class Counts:
    """A uniformly chosen spectator mode is occupied. The two signs are apart."""

    occupied: float
    apart: float


@dataclass(frozen=True)
class Trial:
    first: Counts
    twice: Counts


@dataclass(frozen=True)
class Rates:
    spectator: Band
    elapsed: Band
    hopping: Band
    cost: Band


@dataclass(frozen=True)
class Estimate:
    colour: Rates
    weak: Rates
    imbalance: Band
    electric: Band
    held_colour: Band
    held_weak: Band


def spectator(block):
    return {"weak": "colour", "colour": "weak"}[block]


def empty_reading(block, exposure, *, conversion=1.0, offset=0.0):
    """Local occupation fraction when this entire block starts empty."""
    if conversion < 0:
        raise ValueError("Choose the nonnegative conversion convention")
    energy = weights()[block][0] + offset
    edge = (conversion**2 + energy**2) ** 0.5
    return (conversion * sin(edge * exposure) / edge) ** 2 if edge else 0.0


def instrument(law, block, n, exposure, *, conversion=1.0, offset=0.0, closed=False):
    """Prepare a local pair in one block. The other starts empty at every home."""
    pair = Pair(law, block, n, closed=closed)
    vector = pair.release(pair.ket(0, 0), exposure)
    occupied = empty_reading(spectator(block), exposure, conversion=conversion, offset=offset)
    return occupied, outcomes(pair.endpoints(vector))


def trial(law, block, stop, **settings):
    """Two fresh batches. The second runs the same uninterrupted evolution twice."""
    def sample(exposure):
        occupied, probabilities = instrument(law, block, 2, exposure, **settings)
        return Counts(occupied, sum(probabilities[1:]))

    return Trial(sample(stop), sample(2 * stop))


def root(band):
    return Band(sqrt(band.low), sqrt(band.high))


def times(a, b):
    if min(a.low, b.low) < 0:
        raise ValueError("Positive quantities required")
    return Band(a.low * b.low, a.high * b.high)


def reciprocal(band):
    if band.low <= 0:
        raise ValueError("Unresolved denominator")
    return Band(1 / band.high, 1 / band.low)


def oscillation(first, twice, factor, error):
    """Bound A and x in p = A sin²(x) / factor, 0 < x < pi/2."""
    if not (0 <= error <= 1 and 0 <= first <= 1 and 0 <= twice <= 1):
        raise ValueError("Invalid frequencies")
    p, q = Band(first - error, first + error), Band(twice - error, twice + error)
    cosine2 = times(q, reciprocal(p)).scale(0.25)
    if cosine2.low <= 0 or cosine2.high >= 1:
        raise ValueError("Unresolved period")
    angle = Band(acos(sqrt(cosine2.high)), acos(sqrt(cosine2.low)))
    strength = times(p, reciprocal(Band(1, 1) - cosine2)).scale(factor)
    if strength.high >= 1:
        raise ValueError("Oscillation strength unresolved or outside the model")
    return strength, angle


def read(traces, error=0.0):
    """Use only the four reported frequencies per block and a short first stop."""
    def compare(record):
        p, q = record.first, record.twice
        strength, clock = oscillation(p.occupied, q.occupied, 1, error)
        mixing, motion = oscillation(p.apart, q.apart, 2, error)
        edge = reciprocal(root(strength))
        elapsed = times(root(strength), clock)
        gap = times(motion, reciprocal(elapsed)).scale(2)
        hop = times(gap, root(mixing)).scale(0.25)
        cost = times(gap, root(Band(1, 1) - mixing))
        return Rates(edge, elapsed, hop, cost)

    colour, weak = compare(traces["colour"]), compare(traces["weak"])
    if max(colour.hopping.low, weak.hopping.low) > min(colour.hopping.high, weak.hopping.high) + 1e-10:
        raise ValueError("Incompatible hopping rates")
    u, k = resolve(colour.cost, weak.cost)
    if min(u.low, k.low) < -1e-10:
        raise ValueError("Unresolved or negative centre costs")
    # Each pulse reads the *other* block as a clock.
    return Estimate(
        colour, weak, u, k,
        weak.spectator + u.scale(0.5), colour.spectator + u.scale(0.5),
    )


def predict(estimate, block, n, occupied):
    """Ideal-frequency prediction. The unused block provides the only clock."""
    if not 0 <= occupied <= 1:
        raise ValueError("Invalid clock reading")
    pair_rates = {"weak": estimate.weak, "colour": estimate.colour}[block]
    if any(b.high != b.low for b in (pair_rates.spectator, estimate.imbalance,
                                     estimate.electric, estimate.colour.hopping)):
        raise ValueError("Need ideal probabilities for this point forecast")
    edge = pair_rates.spectator.low
    if edge * sqrt(occupied) >= 1:
        raise ValueError("Outside first rising clock arc")
    elapsed = asin(edge * sqrt(occupied)) / edge
    hop = estimate.colour.hopping.low
    law = Law(hop=hop, imbalance=max(0, estimate.imbalance.low),
              electric=max(0, estimate.electric.low), loop=hop)
    pair = Pair(law, block, n, closed=True)
    return outcomes(pair.endpoints(pair.release(pair.ket(0, 0), elapsed)))
