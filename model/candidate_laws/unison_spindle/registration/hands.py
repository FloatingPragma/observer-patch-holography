"""Clock readings at the detectors of the two transmissions. No moving links."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import balance, reader
from .. import clock
from ..clock_drift import instruments
from . import meters

WIDTH = meters.LENGTH
HERE = Path(__file__).parent


def local(info, contrasts, ask):
    """Compile the likelihood before reading a single answer. Start at the last reset."""
    T, n = ask.shape
    code = sphere._codes(info).reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    changed = code//27 != code//3 % 3
    if not np.array_equal(changed.any(axis=2), ask):
        raise ValueError('inconsistent firing record')
    odd = (code//27 + code//9 % 3) % 2 == 1
    stay = ~(changed & odd).any(axis=2)
    last = np.maximum.accumulate(ask*np.arange(1, T+1)[:, None], axis=0)
    previous = np.vstack([np.zeros((1, n), int), last[:-1]])
    end, home = np.where(ask & stay)
    age = end+1-previous[end, home]
    use = age <= WIDTH
    end, home, age = end[use], home[use], age[use]
    rows = np.zeros(len(home), clock.DTYPE)
    rows['write'], rows['receiver'], rows['age'], rows['stay'] = end+1, home, age, True
    hand = pulse_series(info, contrasts, home, end+1-age, age)
    rows['poly'][:, :hand.shape[2]] = hand[:, 0]/np.sqrt(2)
    rows['high'] = hand[:, 3, 0]*np.where(home % 2, -1j, 1)/np.sqrt(2)
    return rows


def pulse_series(info, contrasts, home, start, age):
    """Local reset to analysis, with a formal phase on the transverse triplet."""
    layout = reader.layout(info)
    edge, sense = balance.endpoints(info)
    hand = np.tile(reader.RESET[None, :, None], (len(home), 1, 1))
    for j in range(int(age.max(initial=0))):
        ids = np.flatnonzero(age > j)
        t = start[ids]+j
        old = hand[ids]
        hand = np.pad(hand, ((0, 0), (0, 0), (0, 1)))
        fixed = clock.AXIS@old[:, :3]
        hand[ids, :3, :-1] = fixed
        hand[ids, :3, 1:] += old[:, :3]-fixed
        for slot in range(3):
            i = home[ids]
            e = edge[i, slot]
            p = sense[i, slot]*contrasts[t, e]/np.sqrt(12)
            hand[ids] = reader.pulses(ports.H[layout.port[e]], p)@hand[ids]
    return hand


def kick(contacts, flux, o, c, z, B):
    """Compare two complete successive level readings. Both use a closing and opening."""
    C = B[contacts]/balance.H
    levels = (c[:-1, contacts]+o[1:, contacts])/2
    x = flux[1:-1, contacts]-np.diff(levels, axis=0)
    y = z[1:-1]@C.T
    D = np.diff(np.eye(len(levels)), axis=0)
    K = 1.5*D@D.T
    smooth = np.linalg.inv(K+np.eye(len(x)))
    v = smooth@smooth
    a = 3*balance.ALPHA*(x@C)@C.T
    return instruments.moments(x, y, v@K@y, v@a, C, K)


def panels(root, arm):
    groups = defaultdict(list)
    for _, pair, info, tape, signs, _ in meters.sample(root, arm):
        data = local(info, tape['lo']-tape['hi'], signs != 0)
        data['plus'] = signs[data['write']-1, data['receiver']] > 0
        _, _, f, _, _, _, o, c, z, B = balance.observations(info, tape, signs)
        u, t, e = pair
        for band, homes, contacts in meters.groups(info, B, e):
            for send, start in [('first', t+1), ('repeat', u+1)]:
                s = slice(start, start+WIDTH)
                eligible = (homes[data['receiver']] & (data['write']-data['age'] >= start)
                            & (data['write'] <= s.stop))
                groups[send+'_'+band].append(
                    (data[eligible], kick(contacts, f[s], o[s], c[s], z[s], B)))
    return groups


def scale(intervals, times):
    if times is None:
        return None
    a, b = intervals[0][0], intervals[-1][1]
    result = np.outer([a, b], times)
    return [float(result.min()), float(result.max())]


def report(root, arm, signals):
    result = {}
    for key, group in panels(root, arm).items():
        blocks, moments = zip(*group, strict=True)
        d = np.concatenate(blocks)
        angles = instruments.hand_set(d, arm != 'loom', WIDTH)
        coef = np.sum(moments, axis=0)
        kicks = instruments.field_set(coef)
        result[key] = dict(signs=len(d), counts=list(map(len, blocks)),
                           angle=angles, kick=kicks, nominal=float(instruments.residual(coef, 1/3)),
                           radians=scale(angles, signals[key]['loops']['centroid']),
                           per_kick=scale(angles, [1/kicks[-1][1], 1/kicks[0][0]]))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    base = parser.parse_args().root
    recorded = json.loads((HERE/'transmissions.json').read_bytes())
    print(json.dumps({arm:report(base, arm, recorded['spindle' if arm == 'loom' else arm])
                      for arm in ('spindle', 'loom', 'javascript')}, indent=2, allow_nan=False))
