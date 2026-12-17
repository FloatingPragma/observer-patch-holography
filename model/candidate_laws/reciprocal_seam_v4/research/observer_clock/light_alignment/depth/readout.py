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
    chart, d, _ = loops.geometry()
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
    return chart, d, np.stack((u, v)), np.stack(returns)


def instrument(chart, readers):
    """Electric creation coefficients from the inherited oscillator preparation."""
    seam = chart.index[tuple(sorted(LINKS[0]))]
    modes, _ = sf.coordinates(chart, seam)
    curl = modes["curl"]
    sample = (readers.transpose(2, 0, 1) @ curl / np.sqrt(modes["area"])) @ modes["axes"]
    phase = 1 - sf.H**2*modes["eigenvalues"]/2 + 1j*sf.H*modes["omega"]
    return sample*np.sqrt(sf.KAPPA/(2*modes["omega"])), phase


def _walk(row):
    """Advance the distribution of absolute displacement, discarding overshoot."""
    result = np.zeros_like(row)
    result[1:] = row[:-1]/2
    result[:-1] += row[1:]/2
    result[1] += row[0]/2
    return result


@cache
def cosine_weights():
    """Coefficients of cos(n theta) for the three comparisons and two readers."""
    # Keep every position to avoid absorbing at the observation cutoff.
    row = np.zeros(2*TERMS+3)
    row[0] = 1
    line = np.zeros((2, WINDOW+1))
    first = np.zeros_like(line)
    endpoints = {}
    p = 1.
    previous = 0.
    for j in range(TERMS+1):
        if j in (0, 1, TERMS):
            endpoints[j] = row[:WINDOW+1]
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
    flat = 2*np.stack([endpoints[0]-endpoints[TERMS], endpoints[1]-row[:WINDOW+1]])
    weights = np.stack((flat, line, (first+line)/2))
    weights.setflags(write=False)
    return weights


@cache
def filters(lag=0):
    """Optionally predict a symmetrized two-stop covariance."""
    if not 0 <= lag < WINDOW:
        raise ValueError("Lag outside the response window")
    coeff = cosine_weights()
    weights = np.zeros_like(coeff)
    for k in range(WINDOW-lag+1):
        weights[..., abs(k-lag)] += coeff[..., k]/2
        weights[..., k+lag] += coeff[..., k]/2
    # cos(n theta) is the mean of the two adjacent normalized reports for n > 0.
    weights[..., 1:] *= .5
    weights[..., :-1] += weights[..., 1:]
    weights.setflags(write=False)
    return weights


def errors(lag=0):
    """Operator norm bias bounds in units of 4 chi times the variance."""
    tail = exp(-2*TERMS/800)
    if not 0 <= lag < WINDOW:
        raise ValueError("Lag outside the response window")
    cutoff = 8*TERMS*exp(-(WINDOW-lag)**2/(2*(2*TERMS+2)))
    return np.array([2*tail, 2*tail/sqrt(pi*TERMS), tail/sqrt(pi*TERMS)]) + cutoff


def forecast(returns):
    """Receiver by comparison by reader, using just two scalar histories."""
    if returns.shape != (WINDOW+1, len(LINKS)) or not np.isfinite(returns).all():
        raise ValueError("Incomplete electric records")
    return np.einsum("abn,nr->rab", filters(), returns)


def run():
    chart, _, readers, returns = experiment()
    result = forecast(returns)
    held = (instrument(chart, readers)[0]**2).sum(axis=-1)
    return dict(manifest_sha256=source.waves.step.PIN, links=LINKS,
                window=WINDOW, terms=TERMS, comparisons=NAMES,
                bias_bound=errors().tolist(), forecast_scaled=result.tolist(),
                ratios=(result[..., 1]/result[..., 0]).tolist(),
                variance=held.tolist(), ratios_held=(held[:, 1]/held[:, 0]).tolist())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
