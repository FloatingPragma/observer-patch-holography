"""Post-score leakage checks using Loom deliveries and a second field implementation."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from .. import clock_trial as trial, trial_booking as booking
from ..field_forecast import signs
from . import interaction, panel, study, survey


def predict(mesh, initial, gain):
    """Spectral link update. Return only the last 32 measurements."""
    u = initial
    electric = np.zeros_like(u)
    rings, closes = [], []
    for i, change in enumerate(gain):
        loop, gradient = mesh.evaluate(u)
        u, electric = mesh.step(u, electric, change, gradient)
        if i >= len(gain)-32:
            rings.append(connection.channels(loop))
            closes.append(connection.central(electric))
    return np.array(rings), np.array(closes)


def contrasts(templates, observed):
    """Decode without the answer, then try the same decoder on a blank record."""
    y = observed-observed.mean(axis=0)
    x = templates-templates.mean(axis=1, keepdims=True)
    interaction_axis = (x[0]-x[1]-x[2]+x[3])/4
    mid = x.mean(axis=0)
    loss = np.sum((y-x)**2, axis=(1, 2))
    match = np.flatnonzero(loss == loss.min())
    return dict(nearest=int(match[0]) if len(match) == 1 else None,
                parity=int(np.sign(np.sum(interaction_axis*(y-mid)))),
                blank=int(np.sign(-np.sum(interaction_axis*mid))),
                correlation=float(np.sum(interaction_axis*y)),
                offsets=np.sum(x*interaction_axis, axis=(1, 2)),
                energy=float(np.sum(interaction_axis**2)))


def grade(reading, index):
    sign = (1, -1, -1, 1)[index]
    residual = sign*(reading['correlation']-reading['offsets'][index])
    return dict(nearest=int(reading['nearest'] == index),
                parity=int(reading['parity'] == sign), blank=int(reading['blank'] == sign),
                original=int(residual+reading['energy'] > 0),
                removed=int(residual > 0))


def check(info, tape, event):
    t, e = event
    grid, mesh = reader.layout(info), connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    # Use the other end's transaction. Remove the marked choice algebraically.
    codes = words[grid.pair[:, 1], :t+32, grid.slot[:, 1]].T.astype(int)
    drive = codes//27-codes//3 % 3
    bit = int(tape['lo'][t, e] > tape['hi'][t, e])
    drive[t, e] -= bit
    drive[t+1, e] += bit
    other = drive.copy()
    other[t, e] += 1
    other[t+1, e] -= 1
    launch, _, sources = interaction.stations(info, e)
    z, even = signs.first(info, tape)
    pos, neg, answer = survey.orientations(z, even, sources)
    inputs = [expm(1j*u[:, None, None]*ports.H[grid.port]) for u in (pos, neg)]
    library = [launch.read(predict(mesh, start, gains))
               for gains in (other, drive) for start in inputs]
    observed = launch.read(tuple(x[t:] for x in survey.measured(tape, t+32)))
    results = {k: contrasts(np.stack([v[k] for v in library]), y)
               for k, y in observed.items()}
    index = 2*(1-bit)+int(answer < 0)
    return {k+'_'+test: value for k, row in results.items()
            for test, value in grade(row, index).items()}


def run(args):
    base, name, pin, cases = args
    manifest = base/'manifest.json'
    if booking.digest(manifest) != pin:
        raise ValueError('changed Loom manifest')
    book = json.loads(manifest.read_bytes())
    summary = Counter()
    for key, event in zip(panel.GROUPS[name], cases, strict=True):
        if isinstance(event, list):
            info, tape, _ = trial.read(base, key, book[key])
            summary.update(check(info, tape, event))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    saved = json.loads(study.RECEIPT.read_bytes())
    events = saved['interaction']['events']
    jobs = []
    for name, keys in panel.GROUPS.items():
        pin = saved['manifests'][name]['loom']
        jobs.append((args.root/name/'loom', name, pin, events[:len(keys)]))
        events = events[len(keys):]
    if events:
        raise ValueError('extra events')
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(run, jobs))
    total = sum(rows, Counter())
    for key in ('loop', 'electric'):
        if total[key+'_original'] != saved['interaction']['tests']['interaction_'+key]['positive']:
            raise ValueError('interaction votes disagree')
    print(json.dumps(dict(total), indent=2))


if __name__ == '__main__':
    main()
