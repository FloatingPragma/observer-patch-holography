"""Audit the endpoint clock with equal numbers of 32 waits and no hand triggers."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from .archive import PULSE, QUIET, RUNS, reports
from .clock import divide, restrict
from .response import fit

WIDTH = 32


def templates(model, opening, close, pin):
    """Eliminate both positions. The next rate needs two consecutive rates."""
    previous = opening
    present = opening - model.slope.T @ close - model.pin * pin
    gram = model.slope.T @ model.slope
    for _ in range(WIDTH):
        yield present.T
        previous, present = present, (2 - model.pin**2) * present - previous - gram @ present


def classify(predicted, endpoints):
    """Each choice sees one endpoint. Its norm is common to all candidates."""
    scale = np.linalg.norm(predicted, axis=-1, keepdims=True)
    directions = np.divide(predicted, scale, out=np.zeros_like(predicted), where=scale > 0)
    return (endpoints @ directions.swapaxes(1, 2)).argmax(axis=-1)


def audit_bank(model, tape, corners, radius):
    bank, keep = restrict(model, corners)
    sites = np.flatnonzero(keep)
    starts = len(tape["rate"]) - WIDTH
    summary = np.zeros((3, WIDTH), dtype=int)
    # Present the terminal vectors out of order. They are classified separately.
    order = (13 * np.arange(WIDTH) + 7) % WIDTH
    for first in range(0, starts, 32):
        t = np.arange(first, min(first + 32, starts))
        opening = tape["rate"][np.ix_(t, corners, [1, 2])]
        close = tape["close"][np.ix_(t, sites)]
        trial = np.stack(list(templates(bank, opening[:, :, 0].T, close.T,
                                        opening[:, :, 1].T)), axis=1)
        end = tape["rate"][(t[:, None] + order + 1)[:, :, None], corners, 1]
        answer = classify(trial, end)
        moved = classify(trial, np.roll(end, 1, axis=-1))
        summary[0, order] += (answer == order).sum(axis=0)
        summary[1, order] += (np.abs(answer - order) <= 1).sum(axis=0)
        summary[2, order] += (moved == order).sum(axis=0)
    return dict(radius=radius, corners=len(corners), exact=summary[0].tolist(),
                within_one=summary[1].tolist(), shifted=summary[2].tolist())


def windows(faces, model, tape):
    starts = max(0, len(tape["rate"]) - WIDTH)
    if not starts:
        return dict(starts=0, banks=[])
    graph = csr_matrix((np.ones(len(model.edges)), model.edges.T),
                       shape=(model.slope.shape[1],) * 2)
    panels = []
    for origin, half in zip((0, -1), divide(faces, model), strict=True):
        distance = shortest_path(graph, directed=False, unweighted=True,
                                 indices=faces[origin]).min(axis=0)
        if not np.isin(faces[origin], half).all():
            raise ValueError("the receiving triangle straddles the cut")
        for radius in (0, 2, 4, None):
            corners = np.sort(half if radius is None else half[distance[half] <= radius])
            panel = audit_bank(model, tape, corners, radius)
            panels.append(dict(home=origin % len(faces), **panel))
    return dict(starts=starts, banks=panels)


def train(root, level, seed):
    faces, tape, flux, _, source = reports(root, level, seed)
    return fit(faces, tape, flux), source


def assess(root, level, seed, model):
    faces, tape, _, _, source = reports(root, level, seed)
    return dict(**source, **windows(faces, model, tape))


def run(root):
    levels = []
    for level in sorted({level for level, seed in RUNS}):
        first, *held = [s for l, s in RUNS if l == level]
        model, source = train(root, level, first)
        results = [assess(root, level, seed, model) for seed in held]
        levels.append(dict(level=level, calibration=source, tests=results))
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), allow_nan=False, separators=(",", ":"))
                           + "\n", encoding="utf-8")
