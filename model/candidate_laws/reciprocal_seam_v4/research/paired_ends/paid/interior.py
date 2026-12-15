"""Infer a mixture of four boundary signals from three receivers and predict three others."""

import argparse
import json
from math import log, pi, sqrt

import numpy as np

from . import relay, surface

VERTICES = "DHIC"
GROUPS = ("DHI", "CEF")
SEED = 4077605829
# Four calibrations and three unlabelled launches at six receivers.
ERROR = 2*sqrt(log(2*252/.01)/(2*relay.TRIALS))+1e-12


def launch(rng, mixture):
    """G chooses a tip filter privately on each copy. No label reaches a receiver."""
    layers, ports = relay.registration()
    if any(t not in ports or p < 0 for t, p in mixture.items()) or abs(sum(mixture.values())-1) > 1e-14:
        raise ValueError("Invalid launch distribution")
    records = {}
    for receiver in "".join(GROUPS):
        stop, path = relay.first_path(layers, "G", receiver)
        counts = []
        for angle in (0, pi/2, pi):
            turns = relay.ruler.turns(ports, angle)
            probabilities = np.zeros(3)
            for tip, weight in mixture.items():
                turns["G"] = turns[tip]
                probabilities += weight*relay.frequencies(path, turns, "G", receiver, pi/4)
            counts.append(rng.multinomial(relay.TRIALS, probabilities))
        records[receiver] = dict(stop=stop, counts=counts)
    return records


def measure(records, group):
    layers, _ = relay.registration()
    if set(records) != set(group):
        raise ValueError("Incomplete panel")
    for tip in group:
        if records[tip]["stop"] != relay.first_path(layers, "G", tip)[0]:
            raise ValueError("Incorrect clock")
    return np.stack([surface.reading(records[t], ERROR) for t in group])


def calibrate(records, group):
    if set(records) != set(VERTICES):
        raise ValueError("Need the four endpoint responses")
    return np.stack([measure(records[t], group) for t in VERTICES], axis=1)


def decode(endpoints, received):
    """Use only the three local contrasts and four endpoint columns."""
    mid = endpoints.mean(axis=2)
    last = mid[:, -1]
    matrix = mid[:, :3]-last[:, None]
    error = np.ptp(endpoints, axis=2)/2
    radius = np.linalg.norm(error[:, :3]+error[:, -1:])+1e-12
    gap = np.linalg.svd(matrix, compute_uv=False)[-1]-radius
    if gap <= 0:
        raise ValueError("Unresolved affine dimension")
    value = np.linalg.solve(matrix, received.mean(axis=1)-last)
    width = np.linalg.norm(np.ptp(received, axis=1)/2+error[:, -1])
    bound = (width+radius*np.linalg.norm(value))/gap+1e-12
    weights = np.r_[value, 1-value.sum()]
    errors = bound*np.array([1., 1., 1., sqrt(3)])
    if np.min(weights+errors) < 0:
        raise ValueError("Outside calibrated tetrahedron")
    return dict(weights=weights, errors=errors, least_singular=gap)


def forecast(fit, calibration):
    """The calibration of the other readers is available before their mixed trials."""
    y = calibration.mean(axis=2)
    span = np.ptp(calibration, axis=2).max(axis=1)/2
    width = span+np.linalg.norm(y[:, :3]-y[:, 3:4], axis=1)*fit["errors"][0]
    return (y @ fit["weights"])[:, None]+np.array([-1, 1])*width[:, None]


def replay(raw=False):
    rng = np.random.default_rng(SEED)
    ends = {t: launch(rng, {t: 1.}) for t in VERTICES}

    def split(row, group):
        return {t: row[t] for t in group}

    tables = [calibrate({t: split(row, g) for t, row in ends.items()}, g) for g in GROUPS]
    interior = launch(rng, dict(D=.1, H=.2, I=.3, C=.4))
    a = measure(split(interior, GROUPS[0]), GROUPS[0])
    left = decode(tables[0], a)
    prediction = forecast(left, tables[1])
    b = measure(split(interior, GROUPS[1]), GROUPS[1])
    right = decode(tables[1], b)
    hits = (prediction[:, 0] <= b[:, 1]) & (prediction[:, 1] >= b[:, 0])

    alternatives = [launch(rng, {p: .5 for p in pair}) for pair in ("HC", "IE")]
    tied = [measure(x, "".join(GROUPS)) for x in alternatives]
    quarter = []
    for row in alternatives:
        plus, minus, _ = row["H"]["counts"][1]
        quarter.append((int(plus)-int(minus))/relay.TRIALS)
    result = dict(left=left, right=right, prediction=prediction, observed=b, hits=hits,
                  opposite_mixtures=tied, quarter_at_H=quarter)
    if raw:
        result.update(endpoints=ends, interior=interior, alternatives=alternatives)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(replay(parser.parse_args().raw), default=lambda x: x.tolist(), indent=2))
