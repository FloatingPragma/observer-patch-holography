"""Can homes 0 and 319 test the rotation with their shared active records alone?"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from .. import clock_trial as trial, trial_booking as booking
from ..clock_drift import instruments
from ..paired_signals import read
from . import hands, terminal

WIDTH = terminal.WIDTH


def ranges(T):
    if T >= WIDTH:
        yield 'late', slice(T-WIDTH, T)
    if T >= 2*WIDTH:
        yield 'before', slice(T-2*WIDTH, T-WIDTH)
        yield 'after', slice(T-WIDTH, T)


def scores(records, spindle, padding=0.):
    """No suffix. The triplet is one coherent amplitude at the active detector."""
    d = terminal.Panel(records['receiver'], records['age'], records['poly'],
                       np.zeros_like(records['poly']), records['high'], np.zeros(len(records)))
    p, limits, grid = terminal.reference_and_limits(d, spindle, padding)
    stopped = terminal.evidence(p, limits, records['plus'])
    active = terminal.evidence(p, grid, records['plus']) if spindle else None
    return stopped, active


def field(f, o, c, z, B):
    """Keep the last closing, for which there need not be a next opening."""
    C = B/balance.H
    levels = c.copy()
    levels[:-1] = (c[:-1]+o[1:])/2
    x = f[1:]-np.diff(levels, axis=0)
    y = z[1:]@C.T
    D = np.diff(np.eye(len(levels)), axis=0)
    K = 1.5*D@D.T
    K[-1, -1] += 1.5
    v = np.linalg.inv(K+np.eye(len(x)))
    smooth = v@v
    a = 3*balance.ALPHA*(x@C)@C.T
    return instruments.moments(x, y, smooth@K@y, smooth@a, C, K)


def scan(root, arm):
    anchor = json.loads((read.HERE/'native.json').read_bytes())
    base = root/arm
    path = base/'manifest.json'
    if arm not in ('spindle', 'loom') or booking.digest(path) != anchor[arm]:
        raise ValueError('unknown deliveries')
    counts, stats = {}, defaultdict(list)
    for key, entry in json.loads(path.read_bytes()).items():
        if isinstance(anchor['cases'][key], dict):
            continue
        info, tape, h = trial.read(base, key, entry)
        d = hands.local(info, tape['lo']-tape['hi'], h != 0)
        d['plus'] = h[d['write']-1, d['receiver']] > 0
        stopped, active = scores(d, arm == 'spindle')
        T = info['passes']
        selections = {'all':(np.ones(len(d), bool), None)}
        if T >= WIDTH:
            _, _, f, _, _, _, o, c, z, B = balance.observations(info, tape, h)
            for name, s in ranges(T):
                keep = (d['write']-d['age'] >= s.start) & (d['write'] <= s.stop)
                selections[name] = keep, field(f[s], o[s], c[s], z[s], B)
        counts[key] = [int(keep.sum()) for keep, _ in selections.values()]
        for name, (keep, moments) in selections.items():
            angles = active[keep].sum(axis=0) if active is not None else np.zeros(terminal.N)
            stats[name].append((int(keep.sum()), stopped[keep].sum(axis=0), angles, moments))

    result = {}
    for name, data in stats.items():
        sizes, stopped, active, moments = zip(*data, strict=True)
        row = terminal.regions(sum(stopped), sum(active))
        if name != 'all':
            coef = sum(moments)
            kicks = instruments.field_set(coef)
            row.update(kick=kicks, nominal=float(instruments.residual(coef, balance.H)),
                       per_kick=hands.scale(row['angles'], [1/kicks[-1][1], 1/kicks[0][0]]))
        result[name] = dict(settlements=len(data), signs=sum(sizes), **row)
    return dict(counts=counts, result=result)


def report(root):
    spindle, loom = [scan(root, arm) for arm in ('spindle', 'loom')]
    if spindle['counts'] != loom['counts']:
        raise ValueError('different local histories')
    return dict(counts=spindle['counts'], spindle=spindle['result'], loom=loom['result'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2, allow_nan=False))
