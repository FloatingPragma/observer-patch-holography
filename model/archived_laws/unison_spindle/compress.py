"""A distribution bound through the last seal, independent of late numerical drift."""
import json
from math import sqrt

import numpy as np

from ..chime import sphere
from . import clock, radar
from .clock import HERE

SCALE = 1.e-6


def ages(info, signs):
    """Count active exposures between resets, including the tails to private seals."""
    mesh = radar.reader.layout(info)
    codes = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    trigger = (codes//27 != codes//3 % 3).any(axis=2).T
    if not np.array_equal(trigger, signs != 0):
        raise ValueError('wrong trigger mask')
    age = np.zeros(mesh.n, dtype=int)
    observations = []
    for k, ask in enumerate(trigger):
        age += 1
        left = codes[mesh.pair[:, 0], k, mesh.slot[:, 0]]
        exchange = ((left//27 != left//3 % 3) & ((left//27+left//9 % 3) % 2 == 1))
        if not np.all(ask[mesh.pair[exchange]]):
            raise ArithmeticError('swapped hand without reset')
        # Every transfer permutes this write's set of triggered hands.
        # The multiset of ages reaching projectors is invariant.
        observations.extend(age[ask].tolist())
        age[ask] = 0
    a = np.array(observations+age.tolist())
    if a.sum() != signs.size:
        raise ArithmeticError('exposures lost')
    return a


def result(key, row):
    info, _, signs, receipts = radar.receive(HERE/'records'/key)
    if receipts != row['receipts']:
        raise ValueError('unmatched receipt')
    a = ages(info, signs)
    sq = int(a @ a)
    # 7/5 bounds the angular error per unit s. Round the TV
    # coefficient up and prove its integer inequality separately.
    coefficient = int(1.4*sqrt(sq))+1
    if (25*coefficient**2 <= 49*sq or clock.LOW*clock.RHO*1.002 >= 1.4):
        raise ArithmeticError('invalid coefficient')
    hops = radar.seal_clock.distances(info['neighbors'])
    end = len(signs)+int(hops.max())+1
    sites = np.array(json.loads((radar.cutoff_events.HERE/'cutoff_events.json')
                               .read_bytes())[key]['sites'])
    # A line with distinct addresses and the same optical offsets.
    spread = np.ptp(sites[:, :3], axis=0)/radar.cutoff_events.UNIT
    if (len(sites) != 962 or max(spread) > 10 or end > 200
            or len(signs) != row['writes'] or np.count_nonzero(signs) != row['signs']):
        raise ArithmeticError('check the placement or the closure window')
    return dict(active_writes=len(signs), last_seal=end, active_signs=len(a)-len(hops),
                local_seals=len(hops), squared_ages=sq, coefficient=coefficient,
                scale=SCALE, tv_upper=coefficient*SCALE)


if __name__ == '__main__':
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    out = {k: result(k, v) for k, v in manifest.items() if k.startswith('L2')}
    for k, v in out.items():
        print(k, v)
    (HERE/'compress.json').write_text(json.dumps(out, indent=2)+'\n')
