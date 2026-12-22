"""Calculated apparatus probabilities for Paired Seam. Stops are private to the source."""

from dataclasses import dataclass

import numpy as np

from .cell import beat, corner, weights
from .reader import Comparison, infer, phase, resolve
from .sector import Law, Pair


def hands(block, endpoint_law, owner, exposure):
    """Separate releases measure local interference between two neutral pairs."""
    occupations = endpoint_law[owner].sum() + endpoint_law[:, owner].sum()
    visibility = 1 - occupations / weights()[block][2]
    signal = visibility * np.exp(1j * beat() * exposure) / 4
    return float(0.5 + signal.real), float(0.5 + signal.imag)


def seam(law, block, exposure, owner=0):
    """Five probes on a single contact. Indices 0 and 1 are local path labels."""
    pair = Pair(law, block, 2, closed=False)
    local = (pair.ket(0, 0) - pair.ket(1, 1)) / np.sqrt(2)
    apart = (pair.ket(0, 1) - pair.ket(1, 0)) / np.sqrt(2)
    pulses = [local] + [(local + z * apart) / np.sqrt(2) for z in (1, -1, 1j, -1j)]
    records = [pair.endpoints(pair.release(v, exposure)) for v in pulses]
    split = tuple(float(p[0, 1] + p[1, 0]) for p in records)
    return Comparison(split, *hands(block, records[0], owner, exposure))


@dataclass(frozen=True)
class Panel:
    owners: tuple[int, ...]
    plus: tuple[float, float]
    # The diagonal is a single outcome. Opposite imbalances identify ordered endpoints.
    probabilities: tuple[float, ...]


def outcomes(p):
    """A signed readout resolves the endpoints only when they are apart."""
    return tuple(map(float, (np.trace(p), *p[~np.eye(len(p), dtype=bool)])))


def release(law, block, owners, exposure, *, receiver=0, closed=True, cut=0):
    pair = Pair(law, block, len(owners), closed=closed)
    p = pair.endpoints(pair.release(pair.ket(0, 0, cut), exposure))
    return Panel(owners, hands(block, p, owners.index(receiver), exposure), outcomes(p))


def forecast(calibration, block, owners, clock, *, closed=True):
    """Only the observer's hand, the surveyed graph and published calibration enter."""
    colour = infer(calibration["colour"])
    weak = infer(calibration["weak"])
    u, k = resolve(colour.cost, weak.cost)
    h = colour.hop.low
    if abs(h - weak.hop.low) > 1e-10:
        raise ValueError("The two probes disagree on the common hopping strength")
    # This forecast prespecifies centre charge and the loop-to-hop ratio of one.
    if min(u.low, k.low) < -1e-10:
        raise ValueError("The centre model cannot supply these costs")
    rates = Law(hop=h, imbalance=max(0, u.low), electric=max(0, k.low), loop=h)
    elapsed = phase(*clock).low
    pair = Pair(rates, block, len(owners), closed=closed)
    p = pair.endpoints(pair.release(pair.ket(0, 0), elapsed))
    return np.array(outcomes(p))


def run():
    """Separate preparations on the level-one wiring. Born laws, no sampled data."""
    law = Law()
    calibration = {name: seam(law, name, 0.30) for name in weights()}
    controls = {name: seam(Law(branch="repair"), name, 0.30) for name in weights()}
    results = []
    for slot in (0, 1):
        owners = corner(1, slot)
        for block in weights():
            record = release(law, block, owners, 0.67, receiver=owners[1])
            target = forecast(calibration, block, owners, record.plus)
            null = release(Law(branch="repair"), block, owners, 0.67, receiver=owners[1])
            results.append({
                "block": block,
                "owners": owners,
                "receiver": owners[1],
                "record": record,
                "variation": float(np.linalg.norm(target - record.probabilities, 1) / 2),
                "other_branch_variation": float(np.linalg.norm(target - null.probabilities, 1) / 2),
            })
    return {"centre": calibration, "repair": controls, "faces": results}
