"""Recover the response and an angular chart from imaginary traces only."""

import json
import numpy as np
from scipy.special import logsumexp
from ...unison.round_screen import geometry
from ...unison_loom import balance
from ...unison_reply import packet
from ..echo import clock
from . import bearing_runs as runs


def fit(second, third):
    """Inputs are opposite-pulse differences of the imaginary triplet trace."""
    y = 3 * np.arcsin(second / 6)
    g = 0.48 * (np.sin(y / 3) + np.sin(y / 2))
    ids = []
    for j in range(len(g)):
        if np.linalg.matrix_rank(g[ids + [j]], tol=1e-8) > len(ids):
            ids.append(j)
    z = 3 * np.arcsin(third[ids] / 6)
    lap = np.linalg.pinv(g[ids], rcond=1e-8) @ (3 * (2 * y[ids] - z))
    if np.max(abs(lap - lap.T)) > 1e-8:
        raise ValueError("nonreciprocal")
    return y, ids, (lap + lap.T) / 2


def directions(lap):
    values, axes = np.linalg.eigh(lap)
    if abs(values[0]) > 1e-8 or values[1] < 1e-8:
        raise ValueError("missing single conserved mode")
    # Orient all reports using the sign of the same zero mode.
    coords = axes[:, abs(values - values[1]) < 1e-8] * np.sign(axes[:, 0:1])
    coords /= np.linalg.norm(coords, axis=1)[:, None]
    return values, coords


def waveform(y, lap, steps):
    old = np.zeros_like(y)
    v = y.copy()
    series = []
    for _ in range(steps):
        sine3, sine2 = np.sin(v / 3), np.sin(v / 2)
        series.append(np.stack((3 * sine3, -2 * sine2), axis=-1))
        old, v = v, 2 * v - old - 0.16 * (sine3 + sine2) @ lap
    return np.stack(series, axis=1)


def library(lap):
    # Both signs of every unit impulse on the recovered response graph.
    # No source labels, exposed edge list, clock signals or geometry.
    y = []
    for i, j in zip(*np.where(np.triu(abs(lap) > 1e-8, 1)), strict=True):
        a = np.zeros(len(lap))
        a[i], a[j] = 1, np.sign(lap[i, j])
        y.extend((a, -a))
    return np.array(y) / 3


def scores(readings, series):
    def likelihood(x, mu):
        a = x.reshape(len(x), -1)
        b = mu.reshape(len(mu), -1)
        return (2 * a @ b.T - (b * b).sum(1)) / 6

    early = likelihood(readings[:, :12], series[:, :12])
    late = likelihood(readings[:, 12:], series[:, 12:])
    cond = logsumexp(early + late, axis=1) - logsumexp(early, axis=1)
    prior = logsumexp(late, axis=1) - np.log(len(series))
    return cond, prior


def report():
    trials = []
    sweep = []
    seals = json.loads(runs.BOOK.read_bytes())["cases"]
    for name, (i, t, h) in runs.load():
        if clock.commitment(i, t, h) != seals[name]["seals"][14]["active_sha256"]:
            raise ValueError("wrong delivery")
        # First 24 nontrivial loop reports. One copy per corner.
        x = t["rate"][1:25][:, :, [1, 3]]
        (sweep if name.startswith("sweep-") else trials).append(x)
    # Calibration receives only trace differences, without source IDs.
    delta = np.array(sweep[1::2]) - np.array(sweep[::2])
    y, ids, lap = fit(delta[:, 0, :, 0], delta[:, 1, :, 0])
    values, coord = directions(lap)
    blind = sorted(set(range(len(y))) - set(ids))
    pred = waveform(y, lap, 24)
    err = abs(pred - delta / 2)
    readings = np.array(trials)
    all_sources = library(lap)
    mu = waveform(all_sources, lap, 24)
    cond, prior = scores(readings, mu)
    alt = np.roll(np.roll(lap, 1, 0), 1, 1)
    shuffled, _ = scores(readings, waveform(library(alt), alt, 24))
    # Only now inspect the supplied chart and incidence.
    chart = geometry.chart(np.array(i["faces"]))
    c = balance.loops(i, balance.design(i)[0])
    gram = coord @ coord.T
    return dict(
        receipt=packet.digest(runs.BOOK),
        calibration=ids,
        unseen=blind,
        matrix=lap.tolist(),
        eigenvalues=values.tolist(),
        dimension=coord.shape[1],
        gram=gram.tolist(),
        lap_error=float(np.max(abs(lap - c.T @ c))),
        chart_error=float(np.max(abs(gram - chart.xyz @ chart.xyz.T))),
        held_third_error=float(np.max(err[blind, 1])),
        later_error=float(np.max(err[:, 2:])),
        doublet_error=float(np.max(err[:, :, :, 1])),
        templates=len(mu),
        n=len(trials),
        later_log_vs=dict(
            zero=float(cond.sum()),
            prior=float((cond - prior).sum()),
            cyclic_permutation=float((cond - shuffled).sum()),
        ),
        results=np.column_stack((cond, prior, shuffled)).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
