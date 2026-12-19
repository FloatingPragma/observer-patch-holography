"""A direction test for the regular ball using only signed, finite bin integrals."""

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from ...unison_loom import surface
from .. import flat_inbox, horizon
from ..registration import split
from . import reports
from .rotation import KEYS, RECEIPT

GRID = 48
LIMIT = NormalDist().inv_cdf(1-.01/len(KEYS))


def worst_cell(impulses, transfers, resolution=GRID):
    """Minimum of cellwise lower bounds. Choose weights using transfers only."""
    centres = horizon.axes(resolution)
    grid = np.vstack([centres, -centres])
    distance = np.sqrt(2)/resolution
    best = None
    for start in range(0, len(grid), 1024):
        directions = grid[start:start+1024]
        w = np.maximum(0., -directions@transfers.T)
        norm = np.linalg.norm(w, axis=1)
        w /= np.where(norm > 0., norm, 1.)[:, None]
        reading = -w@impulses
        bound = np.sum(directions*reading, axis=1)-distance*np.linalg.norm(reading, axis=1)
        j = np.argmin(bound)
        if best is None or bound[j] < best[0]:
            best = float(bound[j]), directions[j].copy(), w[j].copy()
    return best


def electric(data, direction, weights):
    """Read the same signed contrast on electric levels, including the final close."""
    close = data['close'][:, :3]@direction
    following = data['opening'][1:, :3]@direction
    # -sum w[t] (level[t]-level[t-1]), with a known zero initial level.
    coefficients = np.diff(weights, append=0.)
    reading = coefficients[:-1]@((close[:-1]+following)/2)+coefficients[-1]*close[-1]
    cancel = coefficients[:-1]@((close[:-1]-following)/2)
    variance = 1.5*np.sum(coefficients[:-1]**2)
    return [float(reading), float(variance+3*coefficients[-1]**2),
            float(cancel), float(variance)]


def check_vertices(info, tape):
    """Recheck a positive decision from opposite endpoints and cube vertices."""
    frame = surface.frame(info)
    v = frame['V'][:, :3]*frame['sgn'][:, None]
    k = frame['k'][:3]
    slots, side = reports.endpoints(info)
    i, j = np.where(side == -1)
    words = reports.sphere._codes(info).reshape(len(slots), -1, 3)[i, :, j].astype(int).T
    transfers = (words//27-words//3 % 3)@frame['P'][slots[i, j], :3]
    y = tape['rate']
    impulses = transfers-(2*y[:, :, 1]-3*y[:, :, 3])@v*(k/15)
    sigma = np.linalg.norm(v*(k/3), ord=2)*np.sqrt(3*13/25)

    def faces(points):
        half = np.vstack([np.roll(points, i, axis=1) for i in range(3)])
        return np.vstack([half, -half])

    coords = (2*np.arange(GRID)+1)/GRID-1
    b, c = np.meshgrid(coords, coords)
    base = np.column_stack([np.ones(b.size), b.ravel(), c.ravel()])
    centres = faces(base)
    vectors = []
    for start in range(0, len(centres), 1024):
        w = np.maximum(0., -transfers@centres[start:start+1024].T)
        if np.any(np.linalg.norm(w, axis=0) == 0):
            raise ValueError('unresolved vertex comparison')
        vectors.append((-w.T@impulses)/(sigma*np.linalg.norm(w, axis=0)[:, None]))
    vectors = np.vstack(vectors)
    for dx in (-1, 1):
        for dy in (-1, 1):
            corners = faces(base+np.array([0, dx, dy])/GRID)
            dots = np.sum(corners*vectors, axis=1)
            if np.any(dots <= LIMIT*np.linalg.norm(corners, axis=1)):
                raise ValueError('vertex check failed')


def optical_factor(lower, noise):
    """Lower coefficient on coupling times squared conversion, for the proposed beams."""
    margin = max(0., lower-LIMIT)*noise
    return 16*margin**2/3


def assess(data):
    j = data['j'][:, :3]
    if not len(j):
        return dict(writes=0, lower=0., noise=0., optical=0., electric=[0.]*4)
    measured = j-data['loop'][:, :3]
    # Two off-diagonal entries per row bounded by surface.frame.
    noise = np.max(data['k'][:3])*np.sqrt((max(data['alpha'][:3])+2.e-10)/3)
    lower, u, w = worst_cell(measured, j)
    return dict(writes=len(j), lower=float(lower/noise), noise=float(noise),
                optical=float(optical_factor(lower/noise, noise)), direction=u.tolist(),
                electric=electric(data, u, w))


def summary(rows):
    if list(rows) != KEYS:
        raise ValueError('incomplete panel')
    signal, variance, cancel, control = np.sum([row['electric'] for row in rows.values()], axis=0)
    return dict(spheres=len(rows), limit=LIMIT,
                resolved=[key for key, row in rows.items() if row['lower'] > LIMIT],
                electric_z=float(signal/np.sqrt(variance)) if variance else None,
                cancellation_z=float(cancel/np.sqrt(control)) if control else None)


def controls(root):
    """Keep weights and scale fixed. Omit one summand of the measured impulse."""
    archive = json.loads(Path(__file__).with_suffix('.json').read_bytes())
    counts = dict(transfer_positive=0, transfer_above=0, shared=0, loop_above=0)
    for key, info, tape, _, _ in split.deliveries(root, keys=KEYS, manifests=archive['manifests']):
        row = archive['records'][key]
        if not row['writes']:
            continue
        data = flat_inbox.reports(info, tape)
        j = data['j'][:, :3]
        transfer = worst_cell(j, j)[0]/row['noise']
        loop = worst_cell(-data['loop'][:, :3], j)[0]/row['noise']
        counts['transfer_positive'] += int(transfer > 0)
        counts['transfer_above'] += int(transfer > LIMIT)
        counts['shared'] += int(transfer > LIMIT and row['lower'] > LIMIT)
        counts['loop_above'] += int(loop > LIMIT)
    return counts


def run(root):
    pins = json.loads(RECEIPT.read_bytes())['manifests']
    rows = {}
    for key, info, tape, _, _ in split.deliveries(root, keys=KEYS, manifests=pins):
        rows[key] = assess(flat_inbox.reports(info, tape))
        if rows[key]['lower'] > LIMIT:
            check_vertices(info, tape)
    return dict(manifests=pins, summary=summary(rows), records=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--register', action='store_true')
    options.add_argument('--controls', action='store_true')
    args = parser.parse_args()
    if args.controls:
        print(json.dumps(controls(args.root), indent=2))
        raise SystemExit
    result = run(args.root)
    if args.register:
        with Path(__file__).with_suffix('.json').open('x', encoding='utf8', newline='\n') as out:
            json.dump(result, out, indent=2, allow_nan=False)
            out.write('\n')
    print(json.dumps(result['summary'], indent=2, allow_nan=False))
