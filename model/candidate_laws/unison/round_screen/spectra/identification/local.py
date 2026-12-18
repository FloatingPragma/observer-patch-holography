"""Can a single triangle read a private hand through its own field increments?"""

import argparse
import json
from pathlib import Path

import numpy as np

from .....chime import memory
from . import clock, exposure
from .archive import PULSE, QUIET, RUNS, reports

# Two instruments on two homes in each of twenty settlements.
RISK = .05 / (4 * len(RUNS))


def integrand(speed, change):
    """Signed motion along the observed rates. Limit leverage near a zero rate."""
    norm = np.sum(speed**2, axis=-1)
    along = np.sum(speed * change, axis=-1)
    return np.clip(np.divide(along, norm, out=np.zeros_like(along), where=norm > 0),
                   -1., 1.)


def sweeps(faces, tape, hands):
    start, stop, home = clock.intervals(hands)
    edges, _, slots, _ = memory.chart(dict(faces=faces))
    result = np.empty((len(home), 2))
    rate = tape["rate"][:, :, 1]
    # The interval reader sees only accumulated values. The scorer retains gaps.
    for left in range(0, len(faces), 128):
        right = min(left + 128, len(faces))
        keep = (home >= left) & (home < right)
        if not keep.any():
            continue
        selected = slots[left:right]
        i, j = np.moveaxis(edges[selected], -1, 0)
        speed = rate[:, i] - rate[:, j]
        change = tape["close"][:, selected] - (
            tape["lo"][:, selected] + tape["hi"][:, selected]) / 2
        for axis, observed in enumerate((change, np.roll(change, 1, axis=-1))):
            total = np.cumsum(integrand(speed, observed), axis=0)
            col = home[keep] - left
            result[keep, axis] = total[stop[keep], col] - total[start[keep], col]
    return home, hands[stop, home], dict(field=result[:, 0], shifted=result[:, 1],
                                          counted=stop - start)


def fit_angle(value, home, signs):
    """Same fixed search for every instrument, fitted on the first run only."""
    if not len(value):
        return None
    grid = np.linspace(0, np.pi, 513)
    offset = (home % 2) * np.pi/2
    loss = np.zeros_like(grid)
    for first in range(0, len(value), 1024):
        chunk = slice(first, first+1024)
        phase = value[chunk, None] * grid + offset[chunk, None]
        loss += np.sum((signs[chunk, None] - .99 * np.cos(phase))**2, axis=0)
    return float(grid[np.argmin(loss)])


def compare(values, home, signs, angles, keep):
    estimates = dict(values, reversed=-values["field"])
    scores = {}
    for key, x in estimates.items():
        angle = angles["field" if key == "reversed" else key]
        scores[key] = clock.sign_scores(x[keep], home[keep], signs[keep], angle)
    return dict(observations=int(keep.sum()), scores=scores)


def measure(root, level, seed, angles):
    faces, tape, _, hands, info = reports(root, level, seed)
    rates = exposure.pair(faces, tape, RISK)
    home, signs, values = sweeps(faces, tape, hands)
    if angles is None:
        fit = {k: fit_angle(v, home, signs) for k, v in values.items()}
        return dict(**info, rates=rates, angles=fit, observations=len(home))
    gap = values["counted"]
    tests = dict(all=gap > 0, middle=(gap > 1) & (gap <= clock.SPAN), long=gap > clock.SPAN)
    return dict(**info, rates=rates, **{
        name: compare(values, home, signs, angles, keep) for name, keep in tests.items()})


def run(root):
    levels = []
    for level in sorted({level for level, seed in RUNS}):
        first, *held = [s for l, s in RUNS if l == level]
        training = measure(root, level, first, None)
        tests = [measure(root, level, seed, training["angles"]) for seed in held]
        levels.append(dict(level=level, calibration=training, tests=tests))
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, risk=RISK, levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
