"""A stationary comparison spanning the very same departure and arrival."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import f

from ...chime import sphere
from ...unison_loom import balance
from .. import clock_trial as trial, trial_booking as booking
from . import angles, read as arrivals, routes

HERE = Path(__file__).parent


def events(info, trips):
    """Use only the station's next charged read, then remove shared innovations."""
    words = sphere._codes(info).reshape(len(info['faces']), -1, 3).astype(int).transpose(1, 0, 2)
    fired = (words//27 != words//3 % 3).any(axis=2)
    charged = fired & (words[:, :, -1]//3 % 3 != 1)
    edges = balance.endpoints(info)[0]
    used = np.zeros((min(routes.PREFIX, len(words))-1, len(info['faces'])*3//2), bool)
    selected, intervening, overlap = [], 0, 0
    for r in sorted(trips, key=lambda a: (a.end, a.origin)):
        if r.tied or not r.start or not r.returned or not any(s.read for s in r.steps[:-1]):
            continue
        if charged[r.start:r.end-1, r.origin].any():
            intervening += 1
            continue
        if not charged[[r.start-1, r.end-1], r.origin].all():
            raise ValueError('missing station marker')
        span = slice(r.start-1, r.end-1)
        slots = edges[r.origin]
        if used[span, slots].any():
            overlap += 1
            continue
        used[span, slots] = True
        selected.append((r, span, slots))
    return selected, used, intervening, overlap


def residuals(tape, length):
    """First difference starts with closing 1 and opening 2."""
    opening = (tape['lo'][1:length+1]+tape['hi'][1:length+1])/2
    return opening-tape['close'][:length]


def read(info, tape, h):
    selected, used, intervening, overlap = events(info, routes.plan(info, tape))
    noise = residuals(tape, len(used))
    rows = []
    for r, span, slots in selected:
        # Three numbers the origin can accumulate locally, one per port.
        y = noise[span, slots].sum(axis=0)
        rows.append((r.end-r.start, sum(s.crossings for s in r.steps), y@y))
    spectra = []
    for k in range(2, angles.MAX_MOVES+1):
        active = [r for r, _, _ in selected if len(r.steps) == k and all(s.crossings for s in r.steps)]
        if active:
            coef = angles.spectrum(active)
            plus = np.array([h[r.end-1, r.origin] > 0 for r in active])
            spectra.append((coef, np.full(len(active), k), plus))
    _, tests, _ = arrivals.compare([r for r, _, _ in selected], h, True)
    return (dict(in_between=intervening, shared=overlap, used=len(selected)), rows, spectra, tests,
            float(np.sum(noise[~used]**2)), int((~used).sum()))


def compare(rows, calibration, size):
    n, m, energy = np.array(rows).T
    # Conditional on the route, each competing clock gives independent
    # centred Gaussian triples, up to one unknown scale across the sample.
    def radial(v):
        return -1.5*(np.log(v).sum()+len(n)*np.log((energy/v).sum()))
    def scale(keep):
        count = int(3*keep.sum())
        ratio = (energy[keep]/n[keep]).sum()/count/(calibration/size)
        limits = ratio/f.ppf([1-angles.RISK/2, angles.RISK/2], count, size)
        return dict(episodes=count//3, ratio=float(ratio), interval=limits.tolist())
    return dict(variance=calibration/size, unused=size,
                sums=dict(labels=int(n.sum()), crossings=int(m.sum())),
                per_trip=float(radial(n)-radial(np.ones_like(n))),
                per_crossing=float(radial(n)-radial(m)),
                all=scale(n > 0), short=scale(n == 2), long=scale(n > 2))


def report(root):
    digest = booking.digest(root/'manifest.json')
    if digest not in [json.loads((HERE/file).read_bytes())['manifest']
                      for file in ('signs.json', 'repeat_signs.json')]:
        raise ValueError('unrecognized source')
    book = json.loads((root/'manifest.json').read_bytes())
    selection, readings, spectra, scores, cal, size = {}, [], [], [], 0., 0
    for key, row in book.items():
        counts, rows, blocks, tests, value, number = read(*trial.read(root, key, row))
        selection[key] = counts
        readings.extend(rows)
        spectra.extend(blocks)
        scores.extend(tests)
        cal += value
        size += number
    sample = tuple(map(np.concatenate, zip(*spectra, strict=True)))
    return dict(manifest=digest, selection=selection, comparisons=compare(readings, cal, size),
                moving=angles.moving(*sample), hand=arrivals.summarize(scores)['all'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2))
