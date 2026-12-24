"""An idle report at the sending home, then a single crossing and a sharp read."""
from collections import defaultdict
import json

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import balance, reader
from .. import clock
from ..paired_signals import read
from ..return_clock import routes, revisit
from . import fresh, predict, split, terminal

FIELDS = [('write', int), ('home', int), ('end', int), ('charge', int),
          ('idle', int), ('terms', complex, (5,))]


def coefficients(transfer, held=None):
    """For s the last low phase and r the first, the terms are 1, s, r, r*s, high."""
    fixed, moving = clock.AXIS, np.eye(3)-clock.AXIS
    first = np.zeros((2, 3), complex)
    if held is None:
        first[0, 0] = 1.
    else:
        first[:] = (held[:3, :3]@np.stack([fixed, moving]))[:, :, 0]
    read = transfer[0, :3]@np.stack([fixed, moving])
    low = (first@read.T).ravel()
    high = transfer[3, 3] if held is None else transfer[3]@held[:, 3]
    return np.r_[low, high]/2


def row(t, home, end, charge, idle, traces):
    held = traces[t-1][3][home] if idle else None
    terms = coefficients(traces[t][3][end], held)
    if end % 2:
        terms[-1] *= -1j
    return t+1, home, end, charge, idle, terms


def panel(info, tape, *, reciprocal=False):
    """Check each charged path independently of the measured sign values."""
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int).transpose(1, 0, 2)
    mask = (words//27 != words//3 % 3).any(axis=2)
    field = reader.replay(info, tape, mask, stop=terminal.WIDTH, report=True)
    records, out = [], []
    last = np.zeros(mesh.n, dtype=int)
    count = dict(single=0, older=0, tied=0, immediate=0, idle=0)
    if reciprocal:
        count.update(no_return=0, changed_partner=0, older_partner=0, pairs=0)
    for t, link in enumerate(field['U']):
        z = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        pulse = reader.pulses(ports.H[mesh.port], z)
        trace = routes.trace(mesh, words[t], pulse, link)
        records.append(trace)
        src, moves, meeting, full, bare = trace
        charge = words[t, :, 2]//3 % 3-1
        for end in np.flatnonzero((moves == 1) & (charge != 0)):
            count['single'] += 1
            home = src[end]
            idle = t-last[home]
            if not mask[t, end] or home == end or idle < 0:
                raise ValueError('incomplete crossing')
            if idle > 1:
                count['older'] += 1
                continue
            if meeting[end] or (idle and records[t-1][2][home]):
                count['tied'] += 1
                continue
            held = records[t-1][3][home] if idle else None
            steps = [routes.Step(end, 1, True, full[end], bare[end])]
            if idle:
                steps.insert(0, routes.Step(home, 0, False, held, records[t-1][4][home]))
            trip = routes.Trip(t-idle, home, t+1, charge[end], False, steps)
            if revisit.walk(info, words.transpose(1, 0, 2), trip) != (home, end):
                raise ValueError('backwards receipt disagrees')
            count['idle' if idle else 'immediate'] += 1
            forward = row(t, home, end, charge[end], idle, records)
            if not reciprocal:
                out.append(forward)
                continue
            if src[home] != end or moves[home] != 1 or charge[home] != 0:
                count['no_return'] += 1
                continue
            if not mask[t, home]:
                raise ValueError('missing reciprocal sign')
            if words[t, end, 0]//27 != 1:
                count['changed_partner'] += 1
                continue
            wait = t-last[end]
            if wait > 1:
                count['older_partner'] += 1
                continue
            count['pairs'] += 1
            out.append([forward, row(t, end, home, 0, wait, records)])
        last[mask[t]] = t+1
    return np.asarray(out, dtype=FIELDS).reshape((-1, 2) if reciprocal else -1), count


def electric(info, tape, data):
    """Two separate electrical estimates at the held home. Include simultaneous neighbours."""
    held = data[data['idle'] == 1]
    sites = held['home']
    t = held['write']-1
    if np.any(t < 1):
        raise ValueError('missing quiet report')
    D = balance.design(info)[0]
    initial = np.asarray(info['initial_loads'])-1
    rates = (tape['lo']+tape['hi'])/2
    totals = {}
    for q, name in [(-1, 'vacancy'), (1, 'double')]:
        for neutral in (False, True):
            keep = held['charge'] == q
            if neutral:
                keep &= initial[sites] == 0
            u, h = t[keep], sites[keep]
            W = np.zeros((min(info['passes'], terminal.WIDTH), len(initial)))
            W[u, h] = 1.
            if W.sum() != len(u):
                raise ValueError('reused quiet reading')
            v = W@D
            count = len(v)
            bias = int(initial[h].sum())
            totals[name+('_neutral' if neutral else '')] = np.array([
                len(u), 3*np.sum(v*v), bias+np.sum(v[1:]*tape['close'][:count-1]),
                bias+np.sum(v*rates[:count])])
    return totals


def deliveries(root, group):
    if group == 'earlier':
        meta = json.loads((read.HERE/'native.json').read_bytes())
        pins = {a:meta[a] for a in fresh.ARMS}
        keys = list(meta['cases'])
    else:
        keys, filename = {'first':(fresh.KEYS, 'predictions.json'),
                          'second':(fresh.RECEIVER_KEYS, 'receiver.json')}[group]
        pins = json.loads((predict.HERE/filename).read_bytes())['manifests']
    for key, info, tape, h, other in split.deliveries(root, keys=keys, manifests=pins):
        if group == 'earlier' and isinstance(meta['cases'][key], dict):
            continue
        yield key, info, tape, h, other


def sample(root, group):
    inputs, counts, answers = [], {}, {a:[] for a in fresh.ARMS}
    meters = defaultdict(lambda:np.zeros(4))
    for key, info, tape, h, other in deliveries(root, group):
        d, counts[key] = panel(info, tape)
        inputs.append(d)
        for k, row in electric(info, tape, d).items():
            meters[k] += row
        for arm, signs in zip(fresh.ARMS, (h, other), strict=True):
            raw = signs[d['write']-1, d['end']]
            if not np.all(abs(raw) == 1):
                raise ValueError('missing final answers')
            answers[arm].append(raw > 0)
    return (np.concatenate(inputs), {a:np.concatenate(v) for a, v in answers.items()},
            counts, dict(meters))
