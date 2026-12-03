"""Electric current on enrolled seams and the observers' oriented flux readings."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
from operator import index
from struct import pack

import numpy as np

# The electric turn on vacuum, three colours, two weak ports and the double.
# Each integer is one third of the independently calibrated electric unit.
CHARGE_THIRDS = (0, 1, 1, 1, 0, -3, -3)
VACANT, DOUBLE = 0, 6
SHARP_STOCKS = {0: VACANT, 2: DOUBLE}


@dataclass(frozen=True)
class LinkTerm:
    left: int
    right: int
    flux: int | Fraction
    amplitude: object
    collar: tuple[int, int] | None
    prior_flux: int | Fraction


def flux_after(left, right, next_left, next_right, flux=0):
    """Outward flux at the left endpoint after a charge-conserving comparison."""
    left_change = CHARGE_THIRDS[next_left] - CHARGE_THIRDS[left]
    right_change = CHARGE_THIRDS[next_right] - CHARGE_THIRDS[right]
    if left_change + right_change:
        raise ValueError("A local seam comparison must conserve total electric charge")
    return flux + left_change


@cache
def _strict_write(left, right):
    from model.experiments.joined_seam.replay import charged_write

    return tuple(charged_write(left, right).items())


def repair_terms(left, right, flux=0):
    """Apply the completed native comparison to matter, collar and flux together."""
    left, right = index(left), index(right)
    if any(not 0 <= stock < len(CHARGE_THIRDS) for stock in (left, right)):
        raise ValueError("Unknown electric port label")
    if (left, right) not in ((VACANT, DOUBLE), (DOUBLE, VACANT)):
        return (LinkTerm(left, right, flux, 1, None, flux),)
    return tuple(LinkTerm(x, y, flux_after(left, right, x, y, flux), amplitude, (coin, contrast), flux)
                 for (coin, contrast, x, y), amplitude in _strict_write(left, right))


def swap_term(left, right, flux=0):
    """Apply a booked full exchange of the material labels and their charge current."""
    return LinkTerm(right, left, flux_after(left, right, right, left, flux), 1, None, flux)


def _edge(left, right):
    if left == right:
        raise ValueError("A seam needs two distinct endpoints")
    return (left, right) if left < right else (right, left)


class ElectricField:
    """One sharp electric comparison, including exact oriented face circulation."""

    def __init__(self, edges, initial=None, *, faces=()):
        self._flux = {_edge(left, right): 0 for left, right in edges}
        self._faces = {}
        for face in faces:
            cycle = tuple(face)
            if len(cycle) < 3 or len(set(cycle)) != len(cycle):
                raise ValueError("A face needs a simple oriented cycle")
            oriented = tuple(zip(cycle, cycle[1:] + cycle[:1]))
            if any(_edge(left, right) not in self._flux for left, right in oriented):
                raise ValueError("A face must close along registered seams")
            self._faces[cycle] = oriented
        self._magnetic = dict.fromkeys(self._faces, 0)
        for (left, right), value in (initial or {}).items():
            self._put(left, right, Fraction(value))

    def read(self, left, right):
        value = self._flux[_edge(left, right)]
        return value if left < right else -value

    def _put(self, left, right, value):
        seam = _edge(left, right)
        if seam not in self._flux:
            raise KeyError(seam)
        self._flux[seam] = value if left < right else -value

    def apply_term(self, left, right, term):
        """Record the flux eigenvalue of a term in a sharp joint comparison."""
        if self.read(left, right) != term.prior_flux:
            raise ValueError("The comparison term belongs to a different incoming flux")
        self._put(left, right, term.flux)

    def boundary(self, region):
        """Return each seam of a closed cut once, oriented from inside to outside."""
        region = set(region)
        return tuple((left, right, self.read(left, right))
                     for a, b in sorted(self._flux) if (a in region) != (b in region)
                     for left, right in ((a, b) if a in region else (b, a),))

    def enclosed(self, region):
        return sum(value for _, _, value in self.boundary(region))

    def divergence(self):
        values = Counter()
        for (left, right), flux in self._flux.items():
            values[left] += flux
            values[right] -= flux
        return dict(values)

    def _kick_faces(self, step):
        for face, seams in self._faces.items():
            self._magnetic[face] -= step * sum(self.read(*edge) for edge in seams)

    def _kick_seams(self, step):
        for face, seams in self._faces.items():
            for left, right in seams:
                self._put(left, right, self.read(left, right) + step * self._magnetic[face])

    def step(self, h=Fraction(1, 3), *, inverse=False):
        """Run one reversible source-free curl step on the registered face chart."""
        h = Fraction(h)
        if inverse:
            self._kick_seams(-h)
            self._kick_faces(-h)
        else:
            self._kick_faces(h)
            self._kick_seams(h)


def primary_comparisons(graph, reverse, rows, *, observer=None):
    """Compile the exact sharp-flux comparison on the primary Book's disjoint writes.

    The sharp native guard receipts give the admitted comparisons and their
    input loads. They do not contain an electric measurement outcome. Starting
    each seam at the preparation reference makes every reported value a change.
    """
    from .engine import native_inputs

    ports, loads = native_inputs(graph, reverse, rows)
    decisions = rows[:, 4:7] >> 4
    strict_ends, strict_slots = np.nonzero(decisions == 1)
    if len(set(strict_ends)) != len(strict_ends):
        raise ValueError("An owner took part in more than one strict write")
    strict = dict(zip(strict_ends, strict_slots, strict=True))
    distribution = {}
    for owner, slot in strict.items():
        peer = graph[owner, slot]
        left, right = loads[owner], loads[peer]
        if (left, right) not in ((0, 2), (2, 0)):
            raise ValueError("Native strict writes require a vacancy and a double")
        if left not in distribution:
            terms = repair_terms(SHARP_STOCKS[left], SHARP_STOCKS[right])
            counts = Counter()
            for term in terms:
                counts[term.flux] += abs(term.amplitude) ** 2
            distribution[left] = [{"flux_change": flux, "probability": str(probability)}
                                  for flux, probability in sorted(counts.items())]
    result = {"cut": 1, "reference": "change from prepared seam flux", "unit": "e/3",
              "strict_seams": len(strict) // 2,
              "quiet_seams": sum(map(len, ports)) // 2 - len(strict) // 2}
    if observer is not None:
        result["observer"] = observer
        result["seams"] = [{"slot": slot, "peer": peer, "outward_flux":
                            distribution[loads[observer]] if strict.get(observer) == slot
                            else [{"flux_change": 0, "probability": "1"}]}
                           for slot, peer in ports[observer]]
    return result, ports, loads


def sharp_readings(primary, seed, shot):
    """Read one independently prepared primary cut with reciprocal shot labels."""
    owner = primary["observer"]
    records = []
    for seam in primary["seams"]:
        outcomes = seam["outward_flux"]
        peer = seam["peer"]
        choice = 0
        if len(outcomes) == 2:
            a, b = sorted((owner, peer))
            draw = sha256(b"reciprocal-seam-electric\0" + pack("<4Q", seed, shot, a, b)).digest()[0] & 1
            choice = draw ^ (owner > peer)
        records.append({"slot": seam["slot"], "peer": peer,
                        "outward_flux_change": outcomes[choice]["flux_change"]})
    return {"observer": owner, "shot": shot, "unit": primary["unit"], "seams": records}
