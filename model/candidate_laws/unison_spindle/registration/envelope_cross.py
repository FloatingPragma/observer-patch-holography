"""Cross-check a completed receipt with direct hand and phase calculations.

This is a numerical diagnostic. Only envelope_support supplies outward bounds.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from . import calibrate, envelope as env, envelope_book, fresh, predict, replay, split


def inside(x, interval):
    lo, hi = interval
    if not np.isfinite([x, lo, hi]).all() or not lo <= hi or not lo-1.e-8 <= x <= hi+1.e-8:
        raise ArithmeticError('inconsistent interval')


def cross(root, directory):
    result = json.loads((directory/'result.json').read_bytes())
    if result['design_hash'] != booking.digest(directory/'design.json'):
        raise ValueError('design drift')
    design = json.loads((directory/'design.json').read_bytes())
    if any(result.get(key) != value for key, value in design.items()):
        raise ValueError('post-score change')
    if 'proceed' in design:
        expected_keys = fresh.RECEIVER_KEYS
        expected = json.loads((predict.HERE/'receiver.json').read_bytes())['manifests']
        if design['manifests'] != expected:
            raise ValueError('historical drift')
    else:
        expected_keys = envelope_book.reservation()
    if design['keys'] != expected_keys:
        raise ValueError('wrong bookings')
    fits = json.loads((predict.HERE/'learned.json').read_bytes())
    angles = np.array([fits[a]['constant']['angles'] for a in fresh.ARMS])
    blocks, labels, signs, ids = [], [], [], []
    worst = np.zeros(2)
    for key, info, tape, h, other in split.deliveries(
            root, keys=result['keys'], manifests=result['manifests']):
        # Reverse the source of the mask, suppress both answers, then compare
        # both incoming forecasts to direct five-component rotations.
        d, tags = calibrate.records(info, tape, (other != 0).astype(int))
        keep = tags[:, 1] != 0
        d = d[keep]
        native = replay.direct(info, tape, angles)
        expected = np.stack([predict.predict(d, pair) for pair in angles], axis=1)
        np.testing.assert_allclose(native, expected, rtol=0., atol=1.e-6, equal_nan=False)
        worst = np.maximum(worst, abs(native-expected).max(axis=0, initial=0.))
        blocks.append(d)
        labels.append(tags[keep])
        w, r = d['write'], d['receiver']
        ids.extend((key, int(j), int(i)) for j, i in zip(w, r, strict=True))
        signs.append(np.stack([stream[w-1, r] == 1 for stream in (h, other)]))
    d = np.concatenate(blocks)
    tags = np.concatenate(labels)
    if (len(ids) != result['signs'] or len(set(ids)) != len(ids)
            or env.digest(ids) != result['ids']
            or env.fingerprint(tags, *(d[k] for k in env.FIELDS)) != result['settings']):
        raise ValueError('different selected settings')
    print('signs and direct forecast deviations', len(d), worst, flush=True)
    wait, charge, moves = tags.T
    controls = [charge, moves, d['receiver'] % 2]
    models = dict(wait=[wait], apparatus=[wait, *controls],
                  report=[wait, *controls, d['write']], home=[wait, d['receiver']],
                  reverse=[d['age'], *controls])
    for arm, y, pair in zip(fresh.ARMS, np.concatenate(signs, axis=1), angles, strict=True):
        for name, keys in models.items():
            summary = result['designs'][arm][name]
            detail = json.loads((directory/f'{arm}-{name}.json').read_bytes())
            if env.digest(detail) != summary['details']:
                raise ValueError('group receipt drift')
            index = {}
            for j, key in enumerate(zip(*keys, strict=True)):
                index.setdefault(key, []).append(j)
            if len(index) != len(detail):
                raise ValueError('wrong group count')
            x, z = pair
            count = wait if name == 'reverse' else d['age']
            low = np.polynomial.polynomial.polyval(np.exp(-1j*x), d['poly'].T)
            target = np.clip(abs(low+d['high']*np.exp(-1j*z*count))**2, 1.e-12, 1-1.e-12)
            q = np.sum(abs(d['poly'])**2, axis=1)+abs(d['high'])**2
            for g in detail:
                ix = index[tuple(g['key'])]
                if len(ix) != g['size']:
                    raise ValueError('wrong size')
                if g['steps']:
                    x, z, step = np.asarray(g['steps']).T
                    # Expand convex updates into explicit atom masses.
                    if not np.all((0 <= step) & (step <= 1)):
                        raise ValueError('invalid mass')
                    suffix = np.cumprod(np.r_[1., 1-step[::-1]])[::-1]
                    mass = step*suffix[1:]
                    t = d['poly'][ix]@np.exp(-1j*np.outer(np.arange(d['poly'].shape[1]), x))
                    atoms = abs(t+d['high'][ix, None]*np.exp(-1j*z))**2
                    q[ix] = suffix[0]*q[ix]+atoms@mass
                inside(np.linalg.norm(target[ix]-q[ix]), [0., g['distance_upper']])
            w = target-q
            length = np.linalg.norm(w)
            rec = summary['fw']
            inside(length, rec['norm'])
            if not rec['active']:
                continue
            w /= length
            # Reconstruct the z sinusoid at 256 rates using four intensities.
            # Check both sides using the row-wise curvature from amplitude sums.
            for g in detail:
                ix = index[tuple(g['key'])]
                a, c = d['poly'][ix, :g['degree']+1], d['high'][ix]
                t = np.fft.fft(a, 256, axis=1)
                p0, p1, p2, p3 = (w[ix]@abs(t+u*c[:, None])**2 for u in (1, -1j, -1, 1j))
                best = .5*np.max(p0+p2+np.hypot(p0-p2, p1-p3))
                j = np.arange(a.shape[1])
                b = abs(a)
                curve = 2*abs(w[ix])@((b@j)**2+(b.sum(axis=1)+abs(c))*(b@(j*j)))
                lo, hi = g['fw']['support']
                inside(best, [lo-curve*(2*np.pi/256)**2/8, hi])
                inside(w[ix]@q[ix], [-np.linalg.norm(q[ix]), hi])
            for label, obs in [('margin', target), ('score', y)]:
                interval = rec[label] if label == 'margin' else result['scores'][arm][name]['fw']
                for s, h in zip(interval, rec['support'][::-1], strict=True):
                    inside(w@obs-h, [s, s])
            print(arm, name, len(index), 'groups checked', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    cross(args.root, args.directory)
