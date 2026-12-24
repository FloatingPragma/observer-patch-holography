"""An independent check of a reversal on two identical source bits."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from .. import clock_trial, trial_booking
from ..registration.prefix import WORDS
from ..spectroscopy import drive, report
from . import experiment, results

KEY = 'L2-544093'


def check(means, meter, bit, deadline):
    """Use raw differences and the nearest word alone on the specified prefix."""
    labels = WORDS[:, bit]
    if not 1 < deadline <= len(meter):
        raise ValueError('incomplete deadline')
    before, after = [], []
    for i, word in enumerate(means):
        other = means[labels != labels[i]]
        if np.array_equal(*other[:, :deadline]):
            other = other[:1]
        delta = (other-word)/np.sqrt(3.)
        norms = np.sum(delta**2, axis=2)
        before.extend(ndtr(-.5*np.sqrt(norms[:, :deadline-1].sum(axis=1))))
        after.append(ndtr(-.5*np.sqrt(norms[:, :deadline].sum(axis=1))).sum())
    cost = np.sum((means[:, :deadline]-meter[:deadline])**2, axis=(1, 2))
    return float(max(after)), float(max(before)), int(labels[cost.argmin()])


def certificate(item, means, meters, groups, risk):
    index = (.01, .1).index(risk)
    scores = []
    periods = []
    for tag in ('near', 'far'):
        readings = item['bands'][tag]['joint']
        marks = []
        for j, launch in enumerate(item['labels']):
            a, b, answer = readings[j]['known'][index]
            if a != b or answer != item['word'][j]:
                raise ValueError('incomplete or incorrect message')
            start = slice(launch, launch+b)
            p, y = [], []
            for v, obs, mask in zip(means, meters, groups[tag], strict=True):
                p.append(v[:, start][:, :, mask].reshape(4, b, -1))
                y.append(obs[start][:, mask].reshape(b, -1))
            upper, lower, label = check(np.concatenate(p, 2), np.concatenate(y, 1), j, b)
            if not (upper < risk < lower and label == answer):
                raise ValueError('unverified reversal')
            marks.append(launch+b)
            scores.append([upper, lower])
        periods.append(marks[1]-marks[0])
    upper, lower = np.asarray(scores).T
    return dict(periods=periods, risk=[float(upper.max()), float(lower.min())])


def run(root, ldc):
    drive.verify(ldc)
    path = root/'spindle'/'manifest.json'
    pin = json.loads(Path(report.__file__).with_suffix('.json').read_bytes())['manifests']['spindle']
    if trial_booking.digest(path) != pin:
        raise ValueError('different settlements')
    info, tape, _ = clock_trial.read(path.parent, KEY, json.loads(path.read_bytes())[KEY])
    item = json.loads((results.HERE/'timing.json').read_bytes())['archive']['cases'][KEY]
    layout, contrast, pair, ledger = experiment.disclose(info, tape)
    u, t, e = pair
    if ([t+1, u+1] != item['labels'] or e != item['edge']
            or experiment.word_at(tape, pair).tolist() != item['word']):
        raise ValueError('different launches')
    native, _ = experiment.forecasts(layout, contrast, pair, ledger, ldc)
    groups = dict(experiment.groups(layout, e))
    return {str(r):certificate(item, native, experiment.observed(tape), groups, r)
            for r in (.01, .1)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.archive, args.ldc), allow_nan=False, indent=2))
