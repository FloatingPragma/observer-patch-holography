"""Predict the independent exchange line from charge and pass counts, including misses."""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from . import audit, inverse


@dataclass(frozen=True)
class Survey:
    passes: tuple
    square: tuple
    duration: tuple
    error: float


def survey(poles, links, n, passes, charge):
    """No filter, word, orientation, paired time or exchange answer is supplied."""
    p = passes/n
    eps = np.sqrt(np.log(2*inverse.FRACTIONS/.0025)/(2*n))+1e-10
    calibration = np.asarray(poles, float)[:, :, 0]/n
    mean = calibration.mean(axis=(0, 1))
    response = ((calibration[:, 0]-calibration[:, 1])/2).T
    y = np.array(charge[0][0])/n
    c, _, rank, singular = np.linalg.lstsq(response, y-p*mean, rcond=None)
    if rank != 3 or singular[-1] <= np.sqrt(33)*eps:
        raise ValueError("Insufficient independent charge readings")
    radius = np.sqrt(11)*(3+np.sqrt(3))*eps/singular[-1]
    length = np.linalg.norm(c)
    low, high = max(0., p-eps), min(1., p+eps)
    if length-radius > high:
        raise ValueError("No transmitted polarization fits these charge readings")
    square = (max(0., low**2-(length+radius)**2), high**2-max(0., length-radius)**2)
    (duration,) = inverse.elapsed(charge, links, n)
    return Survey((low, high), square, duration, eps)


def predict(row, centre):
    lo, hi = row.square
    a, b = centre.square
    if a <= 0 or row.passes[0] <= 0:
        raise ValueError("Unresolved normalization")
    same = lo/4, hi/4
    reversed_pole = (2*a-hi)/4, (2*b-lo)/4
    rate = np.sqrt(audit.ratio(row.square, centre.square))
    postselected = rate*audit.ratio(centre.passes, row.passes)
    return same, reversed_pole, rate, postselected


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def observations():
    return json.loads(Path(__file__).with_name("filters.json").read_bytes())


def forecast(data, ordinary):
    n = data["copies"]
    assert n == ordinary["copies"]
    cal = next(c for c in ordinary["calibration"] if c["sender"] == 0 and c["mark"] == 5)
    assert cal["links"] == data["links"]
    clocks = {}
    for trial in ordinary["trials"]:
        tape = trial["paired"]
        if tape:
            word, axis, _ = trial["key"]
            clocks[axis, word] = inverse.paired_rate(tape["ticks"], tape["pairs"])
    surveys = {}
    for row in data["rows"]:
        candidate = survey(cal["rates"], cal["links"], n, row["passes"], row["charge"])
        surveys[tuple(row["key"])] = candidate
    assert len(surveys) == 120
    for row in data["rows"]:
        name, axis, word = row["key"]
        measured = surveys[name, axis, word]
        baseline = surveys[name, axis, "0"]
        expected = predict(measured, baseline)
        lines = []
        for answers in row["pairs"]:
            assert len(answers) == 7 and min(answers) >= 0 and sum(answers) == n
            hit = (answers[4]+answers[5])/n
            lines.append((hit-measured.error, hit+measured.error))
        clock = audit.ratio(clocks[axis, word], clocks[axis, "0"])
        yield (name, axis, word), measured, expected, lines, clock


def check(data, ordinary):
    misses = []
    errors = []
    widths = []
    for key, measured, expected, lines, clock in forecast(data, ordinary):
        same, opposite, rate, post = expected
        assert overlaps(same, lines[0]) and overlaps(opposite, lines[1])
        assert overlaps(rate, clock) and not overlaps(same, lines[2])
        assert measured.duration[0] <= 6 <= measured.duration[1]
        if not overlaps(post, clock):
            misses.append(key)
        errors.extend(abs(np.mean(e)-np.mean(v)) for e, v in zip((same, opposite), lines[:2], strict=True))
        widths.append((rate[1]-rate[0], measured.duration[1]-measured.duration[0]))
    return misses, max(errors), np.max(widths, axis=0)


if __name__ == "__main__":
    failed, largest, spread = check(observations(), audit.observations())
    print("Conditional exclusions", len(failed), "largest line error", largest, "widths", spread)
