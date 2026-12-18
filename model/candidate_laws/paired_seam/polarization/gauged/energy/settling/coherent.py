"""Estimate mean preparation work for any source on ten paired orbitals."""

from dataclasses import dataclass
from math import ceil, log, log2, sqrt

import numpy as np
from scipy.spatial.distance import pdist

from .....conversion import reciprocal, times
from .....reader import Band
from .neighbours import MASKS, Calibration, product
from .phase import counts, fit, predicted


PRECISION = 28
# Each column takes each value eight times, each pair takes each value four times.
BASES = np.array([[(setting & j).bit_count() % 2 for j in range(1, 11)]
                  for setting in range(16)], dtype=bool)


@dataclass(frozen=True)
class Instrument:
    standard: Calibration
    plus: np.ndarray
    minus: np.ndarray

    def __post_init__(self):
        if any(v.shape != (10,) or not np.isfinite(v).all() for v in (self.plus, self.minus)):
            raise ValueError("Incomplete transverse reference")

    @classmethod
    def from_trains(cls, trains):
        """Order is receiver then probe then changed mode, followed by the two references."""
        phases = []
        for train in trains:
            if len(train.sine) != PRECISION+1:
                raise ValueError("Incomplete shift sequence")
            phases.append(sum(fit(train))/2)
        if len(phases) != 380:
            raise ValueError("Incomplete standards")
        a = np.array(phases)
        standard = Calibration(a[:30].reshape(3, 10), a[30:60].reshape(3, 10),
                               a[60:360].reshape(3, 10, 10),
                               predicted(0., power=PRECISION).high)
        return cls(standard, a[360:370], a[370:380])

    def coefficients(self):
        scale = self.standard.scale()
        error = 2*self.standard.error
        p, x, bare, tilt = [], [], scale.bare[0], []
        for j in range(10):
            # A different component removes the exchange correction at this receiver.
            i = 2 if j < 2 else 0
            d = self.standard.base[0, i]-self.standard.single[0, i, j]
            price = reciprocal(Band(d-error, d+error))
            cross = self.minus[j]-self.plus[j]
            m = bare[j].scale(.5)
            ell = product(times(m, price), Band(cross-error, cross+error))
            tilt.append(ell)
            factor = Band(1., 1.)+times(scale.strength, scale.total.scale(2)-m)
            x.append(product(factor, ell))
            p.append(scale.identified(1 << j, self.standard.single[:, :, j]))
        return Coefficients(p, x, bare, tilt, scale.strength)


@dataclass(frozen=True)
class Coefficients:
    diagonal: list[Band]
    transverse: list[Band]
    bare: list[Band]
    tilt: list[Band]
    coupling: Band

    def table(self):
        """Scores for every pair of public setting and decoded outcome."""
        result = []
        for row in BASES:
            lo, hi = np.zeros(len(MASKS)), np.zeros(len(MASKS))

            def add(coefficient, value):
                a, b = coefficient.low*value, coefficient.high*value
                lo[:] += np.minimum(a, b)
                hi[:] += np.maximum(a, b)

            # A measured Z gives an indicator, a measured X gives its sign.
            # Inverse inclusion weights are two for singles and four for pairs.
            first, second = [], []
            for j, rotated in enumerate(row):
                if rotated:
                    first.append(2*(1-2*MASKS[:, j]))
                    second.append(self.tilt[j])
                    add(self.transverse[j], first[j])
                else:
                    first.append(2*MASKS[:, j])
                    second.append(self.bare[j])
                    add(self.diagonal[j], first[j])
                for i in range(j):
                    add(product(self.coupling, product(second[i], second[j])), -first[i]*first[j])
            result.append((lo, hi))
        return np.array(result)


class Panel:
    """Two shifts at the first spin of each component on each receiver."""

    def __init__(self, cal, *, envelope=False):
        separation = cal.separation()
        pad = 40*cal.error+4*cal.padding()
        if separation <= pad:
            raise ValueError("Unresolved standard")
        power = round(-log2(separation))+2
        if power not in range(1, 31):
            raise ValueError("Shift outside the supported range")
        if envelope and any(round(-log2(x))+2 != power
                            for x in (separation-pad, separation+pad)):
            raise ValueError("The shift choice can change within the error budget")
        length = 1 << power
        self.shifts = (length, round(.75*length))
        angles = (cal.base.ravel()-cal.codes()).reshape(-1, 3, 10)
        self.signatures = self.means(angles)
        self.distance = float(pdist(self.signatures).min())
        self.error = (20*cal.error+cal.padding())*np.linalg.norm(self.shifts)*sqrt(15)
        # With actual calibrations we already know the template distance.
        # For a forecast allow both templates to move as well.
        self.margin = self.distance-(4 if envelope else 2)*self.error
        if self.margin <= 0:
            raise ValueError("Overlapping angular signatures")

    def means(self, angles):
        phases = (angles[..., ::2, None]*self.shifts).reshape(-1, 30)
        return np.hstack((np.cos(phases), np.sin(phases)))

    def decode(self, means):
        if means.shape != (60,) or not (abs(means) <= 1).all():
            raise ValueError("Expected sixty signed scores")
        distances = np.sum((self.signatures-means)**2, axis=1)
        return np.flatnonzero(distances == distances.min())

    def repetitions(self, copies, risk):
        return ceil(8*log(1023*copies/risk)/self.margin**2)


def design(table, panel, tolerance=.02, risk=.01):
    """Bound a fresh experiment with one random setting per independent source."""
    if not (0 < risk < 1 and tolerance > 0):
        raise ValueError("Need a precision and a failure budget")
    # Use the midpoint score. Treat the interval width as systematic.
    bias = float((table[:, 1]-table[:, 0]).max()/2)
    if bias >= tolerance:
        raise ValueError("Calibration too coarse for this target")
    margin = tolerance-bias
    span = float(np.ptp(table))
    samples = ceil(.5*log(4/risk)*(span/margin)**2)
    # Share the standard across the whole run. Include the two transverse arms.
    calibrations = (60+300+20)*2*(PRECISION+1)
    shots = panel.repetitions(samples, risk/4)
    return {"unknowns": samples, "risk": risk, "target": tolerance,
            "calibration_bias": bias, "calibration_means": calibrations,
            "shots_per_standard_mean": counts(calibrations, risk=risk/4),
            "unknown_shifts": panel.shifts, "margin": float(panel.margin),
            "shots_per_unknown_mean": shots, "scores_per_copy": 60*shots}


def estimate(table, records, risk=.005):
    """Read random-setting trials. Abstain on any unresolved word."""
    if not 0 < risk < 1:
        raise ValueError("Need a failure budget")
    score = table.mean(axis=1)
    bias = float((table[:, 1]-table[:, 0]).max()/2)
    values = []
    for setting, words in records:
        if setting not in range(len(BASES)) or len(words) != 1 or words[0] not in range(len(MASKS)):
            raise ValueError("Unresolved setting or readout")
        values.append(score[setting, words[0]])
    if not values:
        raise ValueError("No preparations")
    error = bias+np.ptp(score)*sqrt(log(2/risk)/(2*len(values)))
    centre = float(np.mean(values))
    return Band(centre-error, centre+error)


def read(instrument, trials, *, tolerance=.02, risk=.01):
    """Each trial gives a basis index and sixty counts of positive scores."""
    table = instrument.coefficients().table()
    panel = Panel(instrument.standard)
    budget = design(table, panel, tolerance, risk)
    n = budget["shots_per_unknown_mean"]

    def decoded():
        count = 0
        for setting, positive in trials:
            if (positive.shape != (60,) or positive.dtype.kind not in "iu"
                    or np.any((positive < 0) | (positive > n))):
                raise ValueError("Invalid signed counts")
            yield setting, panel.decode(2.*positive/n-1.)
            count += 1
        if count != budget["unknowns"]:
            raise ValueError("Missing or repeated preparations")

    return estimate(table, decoded(), risk=risk/2)
