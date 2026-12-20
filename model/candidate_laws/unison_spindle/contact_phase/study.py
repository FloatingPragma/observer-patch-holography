"""From verified paths to bounds on the clock and a separate reverse-path check."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock
from ..registration.fresh import ARMS
from ..surface_recovery import common
from . import cover, later, paths, phase, scale


SETTINGS = dict(opening=clock.LOW*np.array([1., 0., 0., 0.]), stopped=np.zeros(4),
                closing=clock.LOW*np.array([0., 0., 0., 1.]), even=np.full(4, clock.LOW/4))


def losses(scores):
    return dict(reference=float(scores[0]), excess={name: float(z-scores[0])
                for name, z in zip(SETTINGS, scores, strict=True) if name != 'opening'})


def reverse(data):
    """Use amplitudes directly. A gap may occur twice along the same path."""
    scores = np.zeros((2, len(SETTINGS)))
    for tag in scale.REVERSE:
        gaps = paths.gaps(tag)
        for rows in np.array_split(data[tag], 1+len(data[tag])//2048):
            c, powers = phase.amplitude(rows, gaps)
            for a in range(2):
                angles = np.array([scale.profile(a, gaps, v) for v in SETTINGS.values()])
                pred = abs(c@np.exp(-1j*powers@angles.T))**2
                scores[a] += ((pred-(rows['sign'][:, a, None] > 0))**2).sum(axis=0)
    return list(map(losses, scores))


def primary(data, first, slack):
    arms = [[], []]
    scores = np.zeros((2, len(SETTINGS)))
    free = {}
    for group in scale.GROUPS:
        gaps = paths.gaps(group[0])
        rows = np.concatenate([data[g] for g in group])
        for a, raw in enumerate(phase.forms(rows, gaps)):
            angles = np.array([scale.profile(a, gaps, v) for v in SETTINGS.values()])
            values = raw.loss(angles)
            scores[a] += values
            if first and len(group) == 1:
                free.setdefault(group[0], {})[ARMS[a]] = dict(
                    **losses(values), outer=cover.cover([raw], 8).tolist())
            arms[a].append(scale.reduce_form(raw, gaps, a))
    calibrated = {}
    for a, forms in enumerate(arms):
        reduced = [phase.Form(f.frequencies[:, :1], f.gram, f.base[:1]) for f in forms]
        opening = cover.cover(reduced, 16, positive=True, slack=slack)
        calibrated[ARMS[a]] = dict(**losses(scores[a]), opening_only=opening[0].tolist(),
                                   **scale.enclose(forms, a, slack=slack))
    return free, calibrated


def evaluate(data, totals, *, first=False, max_error=0.):
    counts = {k: len(v) for k, v in data.items()}
    selected = sum(counts.values())
    n_reverse = sum(counts[tag] for tag in scale.REVERSE)
    n = sum(int(np.sum(x)) for x in totals)
    if n < selected or not 0 <= max_error <= 1.e-8:
        raise ValueError('invalid path totals or link check')
    # One link per moving path. Cover either reconstruction, at most
    # 5 times the entry discrepancy in norm. Use the same cap across platforms.
    allowance = 0. if first else 40.e-8
    free, calibrated = primary(data, first, allowance*(selected-n_reverse))
    result = dict(starts=len(totals), signs=n, skipped=n-selected, routes=counts,
                  primary=selected-n_reverse, reverse=n_reverse, slow=calibrated,
                  reverse_check=dict(zip(ARMS, reverse(data), strict=True)))
    if first:
        result['independent_angles'] = free
    else:
        result.update(reports=sum(map(len, totals)), largest_link_difference=max_error,
                      primary_slack=allowance*(selected-n_reverse), reverse_slack=allowance*n_reverse)
    return result


def run(initial, recent, chosen):
    result = dict(first_manifests=[paths.manifests(i) for i in (0, 1)],
                  common_manifests=common.MANIFESTS, threshold=float(cover.ALLOW),
                  first=evaluate(*paths.read(initial), first=True))
    for name, keys in [('common', common.KEYS), ('relay', chosen)]:
        data, totals, _, error = later.read(recent, keys)
        result[name] = evaluate(data, totals, max_error=error)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('initial', type=Path)
    parser.add_argument('recent', type=Path)
    parser.add_argument('cases', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    output = run(args.initial, args.recent, later.cases(args.cases))
    body = json.dumps(output, indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
