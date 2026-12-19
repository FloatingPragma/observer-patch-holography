"""Test a free clock calibration for each receiver wait using only recorded controls."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from . import fresh, predict, split

BOUND = np.sqrt(.5*np.log(10000.))


def products(d):
    """Off-diagonal amplitudes for a common triplet rate and total doublet phase."""
    k = d['age'].max()
    if k < 1 or d['poly'][:, k+1:].any():
        raise ValueError('inconsistent polynomial length')
    a = d['poly'][:, :k+1]
    terms = [np.sum(a[:, j:].conj()*a[:, :-j], axis=1) for j in range(1, k+1)]
    return 2*np.column_stack([*terms, a.conj()*d['high'][:, None]])


def contrast(d, keys, direction):
    """Choose one contrast before scoring. Include finite projection error explicitly."""
    groups = defaultdict(list)
    for i, key in enumerate(zip(*keys, strict=True)):
        groups[key].append(i)
    if not groups or sum(map(len, groups.values())) != len(d):
        raise ValueError('missing group assignments')
    weights = np.zeros(len(d))
    leakage = 0.
    for ids in groups.values():
        z = products(d[ids])
        X = np.column_stack([z.real, z.imag])
        v = direction[ids]
        w = v-X@np.linalg.lstsq(X, v, rcond=1.e-10)[0]
        weights[ids] = w
        leakage += np.sum(abs(w@z))
    norm = np.linalg.norm(weights)
    if norm <= 1.e-9:
        return np.zeros_like(weights), 0., len(groups)
    return weights/norm, float(leakage/norm), len(groups)


def comparisons(d, tags, bits, angles):
    wait, charge, moves = tags.T
    if np.any(charge == 0) or np.any(moves < 1) or np.any(wait < 1):
        raise ValueError('incomplete charged transfer')
    controls = [charge, moves, d['receiver'] % 2]
    models = dict(wait=[wait], apparatus=[wait, *controls],
                  report=[wait, *controls, d['write']], home=[wait, d['receiver']],
                  reverse=[d['age'], *controls])
    baseline = np.sum(abs(d['poly'])**2, axis=1)+abs(d['high'])**2
    answer = {}
    for name, keys in models.items():
        aim = predict.predict(d, angles, wait if name == 'reverse' else None)
        w, error, count = contrast(d, keys, aim-baseline)
        score = float(w@(bits-baseline))-error
        answer[name] = dict(groups=count, leakage=error, score=score,
                            expected_along_aim=float(w@(aim-baseline))-error,
                            rejected=bool(score > BOUND+1.e-6))
    return answer


def report(root):
    pins = {a:booking.digest(root/a/'manifest.json') for a in fresh.ARMS}
    d, tags, groups = split.sample(root, keys=fresh.RECEIVER_KEYS, manifests=pins)
    keep = tags[:, 1] != 0
    fits = json.loads((predict.HERE/'learned.json').read_bytes())
    results = {a:comparisons(d[keep], tags[keep], groups[a][keep],
                             fits[a]['constant']['angles']) for a in fresh.ARMS}
    return dict(manifests=pins, signs=int(keep.sum()), threshold=float(BOUND), **results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2, allow_nan=False))
