"""A common chance of a blank question, local to one Duet contact."""

from math import exp

import numpy as np

from model.candidate_laws.duet import candidate as duet

NAME = "duet_shared"


def chance(halves):
    """Probability of admitting a home with this many spare halves."""
    if halves < 0:
        raise ValueError("Reserve below the floor")
    return exp(-duet.BETA * halves / 2)


def masks(halves):
    """Possible admission records, in order of increasing common draw."""
    rates = tuple(map(chance, halves))
    start = 0.0
    for end in sorted({*rates, 1.0}):
        if end > start:
            yield tuple(p >= end for p in rates), end - start
        start = end


class SharedRepair(duet.ExponentialRepair):
    """Apply the original instruments at the reserve floor on admitted hands.

    An omitted hand waits with probability one and keeps its ray. A common
    draw is local to this contact. Record the admission bits, never the draw.
    Prices for funding, store measurements and transport are unchanged.
    """

    def __init__(self, loads, mesh, divergence, cycles):
        super().__init__(loads, mesh, divergence, cycles)
        self._mask = None

    def readiness_spec(self):
        return dict(
            readiness_rule="shared_excess",
            beta=duet.BETA,
            minimum2=duet.MINIMUM2,
        )

    def readiness_prices(self, home, store_levels):
        admitted, n = self._mask[home]
        prices = [(a - n, b) for a, b in store_levels] if admitted else None
        return prices, {"admitted": admitted}

    def readiness_amplitudes(self, levels):
        if levels is None:
            return np.zeros(5), (np.zeros(5), np.ones(5))
        return super().readiness_amplitudes(levels)

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        homes = self.actors(event)
        spare = tuple(int(self.reserve2[h]) - duet.MINIMUM2 for h in homes)
        if recorded_choices is None:
            draw = rng.random()
            mask = tuple(draw < chance(n) for n in spare)
        else:
            head = recorded_choices[: len(homes)]
            mask = tuple(x["admitted"] for x in head)
            if mask not in dict(masks(spare)):
                raise ValueError("Incompatible admissions")
            for h, accepted, datum in zip(homes, mask, head, strict=True):
                if (
                    datum["home"] != h
                    or datum["kind"] != "readiness"
                    or type(accepted) is not bool
                    or (not accepted and datum["answer"] != "wait")
                ):
                    raise ValueError("Incompatible readiness record")
        self._mask = dict(zip(homes, zip(mask, spare, strict=True), strict=True))
        try:
            return super().compare(event, rng, recorded_choices, analyser_override)
        finally:
            self._mask = None
