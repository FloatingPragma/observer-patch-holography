"""Bound an extra uniform restoring response with a separate calibration and local noise controls."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.stats import t

from . import archive, flight, impulse, standards

# Five calibrations and two sets of control bands for each of twenty deliveries.
RISK = (.05-5*standards.RISK)/40


def weights(faces, fit):
    """Enclose all positive, label-symmetric side cancellation weights, up to scale."""
    group = impulse.labels(faces)[0]
    edges = impulse.sides(faces)

    def endpoints(matrix):
        row = np.repeat(np.arange(len(edges)), 2)
        return np.asarray(matrix[row, edges.ravel()]).reshape(edges.shape)

    c = abs(endpoints(fit.sides))
    err = endpoints(fit.error)
    if not np.all(c > err):
        raise ValueError("unresolved orientation")
    i, j = group[edges].T
    # distance[i,j] bounds log(w[j]/w[i]). Intersect every available path.
    distance = np.full((group.max()+1,)*2, np.inf)
    np.fill_diagonal(distance, 0.)
    np.minimum.at(distance, (i, j), np.log((c[:, 0]+err[:, 0])/(c[:, 1]-err[:, 1])))
    np.minimum.at(distance, (j, i), np.log((c[:, 1]+err[:, 1])/(c[:, 0]-err[:, 0])))
    for k in range(len(distance)):
        distance = np.minimum(distance, distance[:, k, None]+distance[None, k, :])
    if np.any(distance.diagonal() < -1e-12) or not np.isfinite(distance).all():
        raise ValueError("inconsistent side cancellation")
    anchor = int(np.argmin((distance+distance.T).max(axis=1)))
    lo = np.exp(-distance[:, anchor])
    hi = np.exp(distance[anchor])
    return group, (hi+lo)/2, np.maximum(0., (hi-lo)/2)


def bands(data, group):
    """Sum over equal contact labels before the orthonormal sine transform."""
    pooled = np.stack([np.bincount(group, weights=row) for row in data])
    return dst(pooled, type=1, axis=0, norm="ortho")


def interval(y, x, centre, radius, index, risk, *, neighbours=None):
    """Enclose b by comparing a single held band to its independent noise controls."""
    size = len(y)+1
    if size < 3 or not 1 <= index < size:
        raise ValueError("insufficient boundaries")
    k = index-1
    rest = np.arange(len(y)) != k
    if neighbours is not None:
        order = np.argsort(abs(np.arange(len(y))-k), kind="stable")
        rest[order[1+neighbours:]] = False
    freq = 2*np.sin(np.arange(1, size)*np.pi/(2*size))
    ratio = np.maximum(1., freq[k]/freq[rest])
    critical = t.isf(risk/2, len(ratio))/np.sqrt(len(ratio))

    def allowance(z):
        target = abs(z[k]) @ radius
        other = abs(z[rest] @ centre)+abs(z[rest]) @ radius
        return float(target+critical*np.linalg.norm(ratio*other))

    den = float(abs(x[k] @ centre))
    margin = den-allowance(x)
    result = dict(band=int(index), strength=den, margin=float(margin), bounds=None)
    if margin <= 0:
        return result
    slope = float((y[k] @ centre)/(x[k] @ centre))
    error = allowance(y-slope*x)/margin
    return dict(result, estimate=slope, bounds=[slope-error, slope+error])


def estimate(bundle, calibration, pin, risk):
    """Use a frequency from a different settlement, with no supplied step or chart."""
    length = len(bundle)
    if not 0 < pin < 2:
        raise ValueError("unresolved pilot angle")
    if length < 3:
        return dict(bounds=None)
    group, centre, radius = calibration
    angle = 2*np.arcsin(pin/2)
    index = int(np.clip(np.rint(angle*length/np.pi), 1, length-1))
    # Opening impulses after the first boundary are observable and must be removed.
    y = bundle[:-1, :, 1]-bundle[1:, :, 1]+bundle[1:, :, 3]
    x = (bundle[:-1, :, 2]+bundle[1:, :, 0])/2
    data = bands(y, group), bands(x, group), centre, radius, index, risk
    broad = interval(*data)
    near = interval(*data, neighbours=12)
    return dict(**near, all_bands=broad["bounds"])


def extra(drift, results):
    """Project a nonnegative addition to a^2, allowing the kick b to differ from a."""
    ranges = [s[key] for s in results for key in ("bounds", "all_bands") if s.get(key)]
    if not ranges:
        return None
    low, high = max(q[0] for q in ranges), min(q[1] for q in ranges)
    if low > high:
        return dict(kick=[], extra=[])
    u, v = drift
    a = np.clip(high/2, u, v)
    upper = a*(high-a)
    lower = max(0., min(u*(low-u), v*(low-v)))
    return dict(kick=[low, high], extra=np.sqrt([lower, upper]).tolist() if upper >= lower else [])


def measure(root, level):
    first, second, *held = [s for l, s in archive.RUNS if l == level]
    faces, launch, _, source = flight.delivery(root, level, first)
    pilot = launch[:, :, 1].copy()
    del launch
    sites, tape, _, other = flight.full_delivery(root, level, second)
    if sites != faces:
        raise ValueError("displaced calibration")
    fit = standards.calibrate(faces, pilot, tape)
    del tape, pilot
    calibration = weights(faces, fit)
    readings = []
    for seed in held:
        sites, bundle, _, report = flight.delivery(root, level, seed)
        if sites != faces:
            raise ValueError("displaced detector")
        pulse = estimate(bundle, calibration, fit.pin, RISK)
        del bundle
        sites, tape, _, _, info = archive.reports(root, level, seed)
        if sites != faces:
            raise ValueError("displaced detector")
        quiet = estimate(tape["rate"], calibration, fit.pin, RISK)
        del tape
        readings.append(dict(pulse=dict(source=report, **pulse), quiet=dict(source=info, **quiet)))
    drift = [fit.pin-fit.radius, fit.pin+fit.radius]
    return dict(level=level, projections=source, calibration=other, drift=drift,
                relative_width=float(np.max(calibration[2]/calibration[1])), readings=readings,
                driven=extra(drift, [s["pulse"] for s in readings]),
                unforced=extra(drift, [s["quiet"] for s in readings]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    levels = []
    for level in range(5):
        row = measure(args.archive, level)
        print(level, row["drift"], [[x["bounds"] for x in s.values()] for s in row["readings"]], flush=True)
        levels.append(row)
    result = dict(law="Unison Arc", pulse=archive.PULSE, quiet=archive.QUIET,
                  calibration_risk=standards.RISK, risk=RISK, levels=levels)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
