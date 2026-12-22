"""Infer a two-endpoint preparation and predict both path costs from external reports."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial.distance import pdist

from .....conversion import times
from .....reader import Band
from ...timing.reader import overlap, ratio
from .occupation import E, MOVES, Weigh, product, responses


@dataclass(frozen=True)
class Local:
    parity: np.ndarray
    reference: np.ndarray
    moved: np.ndarray


class External:
    """One external witness. Assumes either one missing or one new occupation."""

    def __init__(self, instrument, *, envelope=False):
        self.cal = instrument.standard
        self.error = self.cal.error+self.cal.padding()
        _, matrix = responses(self.cal)
        self.choices = np.vstack((-E, E))
        self.templates = self.choices @ matrix.T
        self.margin = float(pdist(self.templates, metric="chebyshev").min()
                            -(28 if envelope else 20)*self.error)
        if self.margin <= 0:
            raise ValueError("Insufficient transfer sensitivity")
        if envelope:
            wider = replace(self.cal, error=2*self.cal.error)
            instrument = replace(instrument, standard=wider)
        self.scale = Weigh(instrument)
        self.radius = 4*self.error if envelope else 2*self.error

    def read(self, record):
        if (record.parity.shape != (10,) or record.reference.shape != (9,)
                or record.moved.shape != (9,) or not all(np.isfinite(z).all() for z in
                    (record.parity, record.reference, record.moved))):
            raise ValueError("Incomplete external comparison")
        change = self.cal.base[0]-record.parity
        response = abs(MOVES) @ change/2-(record.reference-record.moved)
        fits = np.flatnonzero(abs(self.templates-response).max(axis=1) <= 10*self.error)
        if len(fits) != 1:
            raise ValueError("No unique endpoint")
        population = self.choices[fits[0]]
        j = int(np.flatnonzero(population)[0])
        cost = self.scale(np.maximum(-population, 0), np.maximum(population, 0))
        b = self.scale.coefficients.bare[j]
        prices = []
        for i in range(10):
            if i//2 == j//2:
                continue
            d = self.cal.base[0, i]-self.cal.single[0, i, j]
            relative = ratio(Band(change[i]-self.radius, change[i]+self.radius),
                             Band(d-self.radius, d+self.radius))
            prices.append(product(b, relative.scale(2)-Band(1., 1.)))
        return {"mode": j, "change": int(population[j]), "cost": cost,
                "price": overlap(*prices), "bare": b}


def predict(left, right, first, second):
    a, b = left.read(first), right.read(second)
    if a["change"]+b["change"] or a["mode"]//2 != b["mode"]//2:
        raise ValueError("Cannot match the transfer")
    s = left.scale.total
    c = left.scale.coefficients.coupling
    unit = ratio(left.scale.coefficients.bare[0], right.scale.coefficients.bare[0])
    mass = overlap(a["bare"], times(unit, b["bare"])).scale(.5)
    field = overlap(a["price"], product(unit, b["price"]))
    material = a["cost"]+product(unit, b["cost"])
    tension = product(field, Band(1., 1.)+times(c, s.scale(2)))
    correction = product(field, times(c, mass)).scale(5/3)
    return {"start": a, "end": b, "price": field, "material": material,
            "per_link": tension, "correction": correction,
            "short": material+tension.scale(2)-correction,
            "long": material+tension.scale(4)-correction}


def subtract(report, short, long):
    """Use only the two measured costs and the independently inferred end correction."""
    return short.scale(2)-long+report["correction"]
