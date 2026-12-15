"""First resolved contrasts at fixed two-mode coordinates."""

import argparse
import json
from itertools import combinations

import numpy as np

from . import detector as d, read

THRESHOLD = .8e-6


def reflected(admission, first):
    """Design once at f=0 and reuse both preparations unchanged."""
    vals, vecs = np.linalg.eigh(first)
    mean = np.trace(first).real/3
    if not vals[0] < 0 < mean:
        raise ValueError("No crossing on this mixture")
    fraction = -vals[0]/(mean-vals[0])
    s = d.ranges.S
    a = s @ vecs[:, 0]
    v = vecs[:, 0]-a*s
    b = s @ admission @ v
    if abs(b) < 1e-10:
        raise ValueError("Unresolved admission phase")
    other = a.conjugate()*b/b.conjugate()
    return [fraction*np.eye(3)/3+(1-fraction)*d.ranges.pure(v+z*s)
            for z in (a, other)]


def latest(pilots, receiver):
    """Upper bound on a contrast over all launches from nine noisy means."""
    stop = (7, 6)[receiver]
    y = read.contrast(pilots[:, :, receiver, :stop])[:, -1]
    effect = np.diag(y[:3]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(3), 2)):
        baseline = (y[i]+y[j])/2
        real, minus_imag = y[3+2*k:5+2*k]-baseline
        effect[i, j] = real-1j*minus_imag
        effect[j, i] = effect[i, j].conjugate()
    return np.linalg.eigvalsh(effect)[-1]+np.sqrt(51)*2*read.ERROR+1e-10


def first_visible(series):
    for k, y in enumerate(read.contrast(series), 1):
        if abs(y)-2*read.ERROR > THRESHOLD:
            return k
        if abs(y)+2*read.ERROR >= THRESHOLD:
            return None
    return None


def measure(table, calibration):
    """Read only the recorded bits and the pilot scores."""
    flags, records, scores = table["held"]
    results = []
    for r in range(2):
        predict = read.predictor(calibration["pilots"], calibration["weights"], r,
                                 calibration["signs"][:9])
        readings = []
        for i, direct in enumerate(read.sign_readings(table["signs"])):
            series = records[i, :, r, :d.TRAIN]
            row = predict(series)
            p = read.rate(flags[i])
            w = calibration["weights"]
            price = read.price(p, read.ERROR, read.contrast(scores[i]) @ w, 2*sum(w)*read.ERROR)
            readings.append(dict(
                first=first_visible(series), early=read.contrast(series)[:7],
                price=price, prediction=row["price"], admission=p,
                admission_agrees=read.overlaps(row["admission"], [p-read.ERROR, p+read.ERROR]),
                signs_agree=bool(np.all(abs(row["modes"]-direct) <= row["errors"]+read.MODE_ERROR)),
                depth=row["depth"],
            ))
        results.append(dict(home=d.RECEIVERS[r], readings=readings,
                            upper=latest(calibration["pilots"][1], r)))
    return results


def replay():
    (p, histories, _), _ = d.instruments(0)
    inputs = reflected(p, histories[1, 0, 4]-histories[0, 0, 4])
    baseline_rng = np.random.default_rng(d.SEED)
    summary, tables = [], []
    for field in (0, -1):
        calibration = d.panel(field, baseline_rng)
        effects, _ = d.instruments(field)
        rng = np.random.default_rng([d.SEED, abs(field), 2])
        table = dict(field=field, held=d.sample(effects, inputs, rng),
                     signs=d.signs(inputs, rng))
        tables.append(table)
        summary.append(measure(table, calibration))
    return summary, tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
