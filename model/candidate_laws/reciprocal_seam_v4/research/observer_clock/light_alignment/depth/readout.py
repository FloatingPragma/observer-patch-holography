"""Compare static extensions using signed electric reports on a source link."""

from functools import cache
import json
from math import exp, pi, sqrt

import numpy as np

from ..pair_source import loops, pulse, source
from .....openwave.joint_field import sphere_field as sf

WINDOW = 768
TERMS = 4096
LINKS = (source.LEFT[:2], source.RIGHT[:2])
NAMES = ("flat", "line", "higher_bound")


def experiment(step=sf.H):
    """Two separate releases, on the full chart. Report in units of one write."""
    chart, _, _ = loops.geometry()
    curl, area = pulse.faces(chart)
    pulse.certificate(chart, curl)
    lap = curl.T @ curl
    lap.setdiag(0)
    if lap.max() > 0:
        raise ValueError("No nonnegative face walk")
    indices = [chart.index[tuple(sorted(pair))] for pair in LINKS]
    fields = np.zeros((len(chart.seams), len(indices)))
    fields[indices, range(len(indices))] = 1
    flux = np.zeros((chart.faces, len(indices)))
    u = fields.copy()
    returns = [np.ones(len(indices))]
    for stop in range(1, WINDOW+1):
        flux -= step * (curl.T @ fields)
        fields += step * (curl @ (flux/area[:, None]))
        if stop == 1:
            v = (u+fields)/2
        returns.append(fields[indices, range(len(indices))])
    return chart, np.stack((u, v)), np.stack(returns)


def vacuum(chart, readers, occupation=None):
    """Independent no-write variances from the inherited oscillator preparation."""
    seam = chart.index[tuple(sorted(LINKS[0]))]
    modes, _ = sf.coordinates(chart, seam)
    curl = modes["curl"]
    sample = (readers.transpose(2, 0, 1) @ curl / np.sqrt(modes["area"])) @ modes["axes"]
    power = sf.KAPPA/(2*modes["omega"])
    if occupation is not None:
        power *= 1 + 2*occupation(modes["eigenvalues"])
    return (sample**2) @ power


def _walk(row):
    """Advance the distribution of absolute displacement, discarding overshoot."""
    result = np.zeros_like(row)
    result[1:] = row[:-1]/2
    result[:-1] += row[1:]/2
    result[1] += row[0]/2
    return result


@cache
def filters():
    """Only these six fixed linear combinations of the local return are needed."""
    # Keep every position to avoid absorbing at the observation cutoff.
    row = np.zeros(2*TERMS+3)
    row[0] = 1
    line = np.zeros((2, WINDOW+1))
    first = np.zeros_like(line)
    flat = np.zeros_like(line)
    p = 1.
    for j in range(TERMS+1):
        if j in (0, 1, TERMS):
            flat[int(j == 1)] += (2 if j < TERMS else -2)*row[:WINDOW+1]
        odd = _walk(row)
        part = 2*(row[:WINDOW+1]-odd[:WINDOW+1])
        if j < TERMS:
            line[0] += p*part
        if j:
            line[1] += previous*part
        if j < 2:
            first[j] = part
        row = _walk(odd)
        previous = p
        p *= (2*j+1)/(2*j+2)
    flat[1] -= 2*row[:WINDOW+1]
    # cos(n theta) is the mean of the two adjacent normalized reports.
    weights = np.stack((flat, line, (first+line)/2))
    weights[..., 1:] *= .5
    weights[..., :-1] += weights[..., 1:]
    weights.setflags(write=False)
    return weights


def errors():
    """Operator norm bias bounds in units of 4 chi times the variance."""
    tail = exp(-2*TERMS/800)
    cutoff = 8*TERMS*exp(-WINDOW**2/(2*(2*TERMS+2)))
    return np.array([2*tail, 2*tail/sqrt(pi*TERMS), tail/sqrt(pi*TERMS)]) + cutoff


def forecast(returns):
    """Receiver by comparison by reader, using just two scalar histories."""
    if returns.shape != (WINDOW+1, len(LINKS)) or not np.isfinite(returns).all():
        raise ValueError("Incomplete electric records")
    return np.einsum("abn,nr->rab", filters(), returns)


def run():
    chart, readers, returns = experiment()
    result = forecast(returns)
    held = vacuum(chart, readers)
    return dict(manifest_sha256=source.waves.step.PIN, links=LINKS,
                window=WINDOW, terms=TERMS, comparisons=NAMES,
                bias_bound=errors().tolist(), forecast_scaled=result.tolist(),
                ratios=(result[..., 1]/result[..., 0]).tolist(),
                variance=held.tolist(), ratios_held=(held[:, 1]/held[:, 0]).tolist())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
