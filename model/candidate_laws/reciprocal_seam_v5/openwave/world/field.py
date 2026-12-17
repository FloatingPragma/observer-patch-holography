"""Predict unread electric records in the v5 world from terminal pair readings."""

import json
from collections import defaultdict
from itertools import combinations
from math import fsum, hypot, pi, sin

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..baryons.guide import PATH, registration
from ..row_14 import profile
from . import pairs
from .frames import admit
from .ruler import certificate


def measure(cuts, rates):
    """A pair per fresh copy. The third setting retains only two coincidences."""

    def table(i, j):
        result = defaultdict(float)
        for (a, b), p in zip(cuts[:, [i, j]].tolist(), rates, strict=True):
            if p:
                result[a, b] += float(p)
        return dict(sorted(result.items()))

    def coincidence(a, b):
        return float(rates[(cuts[:, 4] == a) & (cuts[:, 5] == b)].sum())

    return table(3, 4), table(3, 5), coincidence(0, 1), coincidence(1, 2)


def shells(means, radius):
    """Charges in e from the two outward fluxes, in thirds, of each ball."""
    if sorted(radius) != [0, 1, 1, 2, 2, 3, 3, 4, 4, 5] or len(means) != 9:
        raise ValueError("Expected the nine and its parked companion")
    totals = []
    for r in range(5):
        inside = [i for i, d in enumerate(radius) if d <= r]
        first, last = min(inside), max(inside)
        if len(inside) != last - first + 1:
            raise ValueError("Ball has more than two boundaries")
        totals.append((means[last] - (means[first - 1] if first else 0)) / 3)
    return np.diff([0.0, *totals])


def forecast(table, threshold):
    """Mean centre in e at the next contact given a stationary unmarked line."""

    def response(left, middle, right):
        reflected = left + right - middle
        carried = middle - left
        if (middle < threshold) != (reflected < threshold):
            g = pi / 4
            w = hypot(g, (middle**2 - reflected**2) / 216)
            carried += (reflected - middle) * (g * sin(w) / w) ** 2
        return carried / 3

    return fsum(rate * response(*key) for key, rate in table.items())


def differences(cuts, before, after):
    """Which simultaneous fields distinguish two unmarked stops?"""

    def distance(columns):
        delta = defaultdict(float)
        for key, p in zip(cuts[:, list(columns)].tolist(), after - before, strict=True):
            delta[tuple(key)] += p
        return fsum(abs(x) for x in delta.values()) / 2

    if max(distance([j]) for j in range(9)) > 1e-11:
        raise ValueError("Single-cut calibration changed")
    return [
        [i, j, round(profile.UNIT * d)]
        for i, j in combinations(range(9), 2)
        if (d := distance([i, j])) > 1e-11
    ]


def trial(g, reference, arm, companion, radius):
    # Same v5 stationary preparation as the charge experiment. No measured
    # site charges, bin histograms or count-three data enter the predictor.
    x, _ = profile.line(g, reference, arm, companion)
    cuts = g.data[-1][:, :9]
    layers = profile.source.LAYERS
    assert 4 in layers[2] and all(4 not in layer for layer in layers[:2])

    def propagate(v, t):
        return expm_multiply(-1j * g.generator(layers[t]), v)

    before = propagate(propagate(x, 0), 1)
    rates = (abs(before.reshape(-1, 5)) ** 2).sum(1)
    lm, lr, mr01, mr12 = measure(cuts, rates)
    reconstructed = pairs.recover(arm, lm, lr, mr01, mr12)
    assert abs(fsum(reconstructed.values()) - 1) < 1e-11
    means = rates @ cuts
    rings = shells(means, radius)
    middle = sorted({m for _, m, _ in pairs.support(arm)})
    thresholds = middle[1:]
    predicted = [forecast(reconstructed, t) for t in thresholds]

    # Independent forward route. At release keep both report alternatives.
    # Compare with the identical launch without a report. No postselection.
    branches = [x]
    for t in thresholds:
        mark = np.repeat(cuts[:, 4] < t, 5)
        branches.extend([x * mark, x * ~mark])
    ensemble = np.column_stack(branches)
    for step in range(3):
        ensemble = propagate(ensemble, step)
    sharp = (abs(ensemble.reshape(-1, 5, len(branches))) ** 2).sum(1)
    normal = sharp[:, 0]
    marked = sharp[:, 1:].reshape(len(sharp), len(thresholds), 2).sum(2)
    assert np.max(abs(marked.sum(0) - 1)) < 1e-11
    # Check precisely the ordinary three-cut promise by a second pair read.
    after = pairs.recover(arm, *measure(cuts, normal))
    assert max(abs(after[k] - reconstructed[k]) for k in after) < 1e-11
    # The detector on the held copies reads the local charge, not a flux difference.
    detector = np.asarray(profile.v5.Q)[g.data[0][:, 4]] / 3
    observed = detector @ marked
    assert np.max(abs(observed - predicted)) < 1e-11

    def serialize(table):
        return [[a, b, round(y, 15)] for (a, b), y in table.items()]

    return {
        "count_two_pair_rates": {
            "E3_E4": serialize(lm),
            "E3_E5": serialize(lr),
            "E4_E5_01_12": [round(y, 15) for y in (mr01, mr12)],
        },
        "unmarked_changes_tv": differences(cuts, rates, normal),
        "mean_cuts_thirds": profile.record(means),
        "shells": profile.record(rings),
        "unmarked": round(profile.UNIT * (detector @ normal)),
        "E4_below": thresholds,
        "predicted": profile.record(predicted),
        "observed": profile.record(observed),
    }


def report():
    versions = admit(PATH)
    links, _, _ = registration()
    centre, radius, _ = certificate(versions, links)
    reference = json.loads(profile.METER.read_bytes())
    profile.register(reference)
    g = profile.source.guide(False)
    return {
        "manifest": profile.stream.PIN,
        "holders": list(PATH),
        "centre": PATH[centre],
        "radii": radius,
        "unit": profile.UNIT,
        "N": trial(g, reference, "N", 4, radius),
        "P": trial(g, reference, "P", 5, radius),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
