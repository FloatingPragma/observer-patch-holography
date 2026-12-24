"""Reconstruct transported hands to settlement from transferred packets."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import logsumexp

from ...chime import ports, sphere
from ...unison_loom import reader
from .. import clock
from ..clock_drift import instruments
from ..registration import predict, split
from . import booking, drive, extra, matched, report, response

WIDTH = 48


def transfers(ldc, info, tape):
    """The same disclosed settings as the field forecast, with no signs."""
    packet = drive.disclosed(info, tape['lo'][0]-tape['hi'][0], info['passes'])
    raw = subprocess.check_output(['node', Path(drive.__file__).with_suffix('.mjs'),
                                   ldc, 'transfers'], input=json.dumps(packet), text=True)
    records = json.loads(raw)
    for flux, rows in zip(packet['current'], records, strict=True):
        if [row[0] for row in rows] != np.flatnonzero(flux).tolist():
            raise ValueError('incomplete link settings')
    return records


def actions(mesh, code, difference, settings):
    """The origin and ordered pulse product at each receiving home."""
    phase = np.sqrt(reader.S)*difference/2
    pulses = reader.pulses(ports.H[mesh.port], phase)
    swaps = (code//3 % 3 != code//27) & ((code//27 + code//9 % 3) % 2 == 1)
    links = {e:np.asarray(raw, dtype=float).view(complex).reshape(5, 5)
             for e, *raw in settings}
    action = np.tile(np.eye(5, dtype=complex), (mesh.n, 1, 1))
    owner = np.arange(mesh.n)
    moved = np.zeros(mesh.n, bool)
    for edges in mesh.visits:
        a, b = mesh.pair[edges].T
        action[a] = pulses[edges]@action[a]
        action[b] = reader.adjoint(pulses[edges])@action[b]
        crossed = edges[swaps[edges]]
        if len(crossed):
            i, j = mesh.pair[crossed].T
            u = np.stack([links[e] for e in crossed])
            owner[i], owner[j] = owner[j], owner[i]
            moved[i] = moved[j] = True
            action[i], action[j] = reader.adjoint(u)@action[j], u@action[i]
    return owner, action, moved


def compile_rows(info, tape, fired, settings, *, windows=None):
    """Keep moving signs on complete paths from reset within a block."""
    mesh = reader.layout(info)
    t = info['passes']
    words = sphere._codes(info).reshape(mesh.n, t, 3).astype(int)
    if not np.array_equal(fired, (words//3 % 3 != words//27).any(axis=2).T):
        raise ValueError('inconsistent triggers')
    if len(settings) != t:
        raise ValueError('missing contacts')
    code = words[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    contrast = tape['lo']-tape['hi']
    groups = {}
    check = min(24, t)
    earlier = clock.design(info, contrast[:min(t, clock.STOP)], fired[:clock.STOP].astype(int))
    error = 0.
    if windows is None:
        windows = matched.thirds(t)
    for period, where in windows.items():
        if not (0 <= where.start < where.stop <= t and where.step is None):
            raise ValueError('incomplete interval')
        age = np.zeros(mesh.n, int)
        # A sign immediately before the block prepares the same reset as
        # the initial preparation. Its answer never enters the forecast.
        ready = fired[where.start-1].copy() if where.start else np.ones(mesh.n, bool)
        hand = np.tile(reader.RESET[None, :, None], (mesh.n, 1, 1))
        blocks = []
        moved = outside = old = 0
        for k in range(where.start, where.stop):
            origin, step, crossed = actions(mesh, code[k], contrast[k], settings[k])
            if np.any(crossed & ~fired[k]):
                raise ValueError('unreported exchange')
            age = age[origin]+1
            ready = ready[origin]
            # Unknown or overlong paths are discarded up to the next reset.
            # Truncation does not affect a younger hand's polynomial.
            width = min(hand.shape[2]+1, WIDTH+1)
            previous = hand[origin]
            shift = previous[:, :3]-clock.AXIS@previous[:, :3]
            previous[:, :3] -= shift
            update = np.zeros((mesh.n, 5, width), complex)
            update[:, :, :previous.shape[2]] = previous
            update[:, :3, 1:] += shift[:, :, :width-1]
            hand = step@update
            moved += crossed.sum()
            outside += (crossed & ~ready).sum()
            old += (crossed & ready & (age > WIDTH)).sum()
            home = np.flatnonzero(crossed & ready & (age <= WIDTH))
            data = np.zeros(len(home), clock.DTYPE)
            data['age'], data['write'], data['receiver'] = age[home], k+1, home
            data['poly'][:, :width] = hand[home, 0]/np.sqrt(2)
            data['high'] = hand[home, 3, 0]*np.where(home % 2, -1j, 1)/np.sqrt(2)
            if k < check and len(home):
                ref = earlier[earlier['write'] == k+1]
                ref = ref[np.searchsorted(ref['receiver'], home)]
                np.testing.assert_array_equal(ref[['receiver', 'age']], data[['receiver', 'age']])
                if ref['stay'].any():
                    raise ValueError('stationary sign included')
                error = max(error, *(float(abs(ref[f]-data[f]).max()) for f in ('poly', 'high')))
            blocks.append(data)
            hand[fired[k]] = 0.
            hand[fired[k], :, 0] = reader.RESET
            age[fired[k]] = 0
            ready[fired[k]] = True
        groups[period] = (np.concatenate(blocks), np.array([moved, outside, old]))
    if error > 1.e-7:
        raise ArithmeticError('different early hand reconstruction')
    return groups, error


def score(data, spindle):
    """Measure without imposing a common angle across the three periods."""
    x = clock.LOW if spindle else 0.
    y = (clock.RHO if spindle else 1.)*clock.LOW
    fixed = instruments.hand_set(data, spindle, WIDTH)
    free = predict.arbitrary_phase(data, data['plus'], (x, y))
    nominal = clock.score(data, x, y)
    nearby = [clock.score(data, x+a, y+b) for a, b in predict.NEARBY]
    return dict(count=len(data), fixed=fixed, free=free,
                against_nominal=float(logsumexp(nearby)-np.log(len(nearby))-nominal))


def challenge(data):
    """Test a ten percent change of the triplet, leaving each doublet phase free."""
    ref = predict.predict(data, (clock.LOW, clock.LOW*clock.RHO))
    powers = np.arange(data['poly'].shape[1])
    lengths = abs(data['poly']@np.exp(-1.1j*clock.LOW*powers))
    c = abs(data['high'])
    lo = (lengths-c)**2
    hi = np.minimum(1., (lengths+c)**2)
    if np.any(lo >= 1.) or np.any(hi <= 0.):
        raise ArithmeticError('degenerate point comparison')
    q = np.clip(ref, lo, hi)
    free = np.where(data['plus'], np.log(ref/q), np.log((1-ref)/(1-q))).sum()
    low = clock.LOW
    fixed = (clock.score(data, low, low*clock.RHO)
             -clock.score(data, 1.1*low, 1.1*low*clock.RHO))
    return dict(fixed=float(fixed), free=float(free))


def summarize(preparations):
    groups = defaultdict(list)
    counts = defaultdict(list)
    error = 0.
    for panel, diff, signs in preparations:
        error = max(error, diff)
        for period, (data, tally) in panel.items():
            counts[period].append(tally)
            for arm, bits in signs.items():
                sample = data.copy()
                sample['plus'] = bits[data['write']-1, data['receiver']] > 0
                groups[period, arm].append(sample)
    result = {}
    for period, arm in groups:
        a, b, c = map(int, sum(counts[period]))
        row = result.setdefault(period, dict(moved=a, outside=b, older=c))
        data = np.concatenate(groups[period, arm])
        row[arm] = score(data, arm == 'spindle')
        if a-b-c != row[arm]['count']:
            raise ValueError('lost signs')
    last = np.concatenate(groups['last', 'spindle'])
    rates = {str(factor):response.alternatives(last, factor*clock.LOW) for factor in (.9, 1., 1.1)}
    return dict(early_error=error, tests=result, ten_percent=challenge(last), rates=rates)


def evaluate(root, other, ldc):
    drive.verify(ldc)
    pins = json.loads(Path(report.__file__).with_suffix('.json').read_bytes())['manifests']
    pin = json.loads(Path(extra.__file__).with_suffix('.json').read_bytes())['manifest']

    def read(records):
        for _, info, tape, h, *control in records:
            signs = dict(spindle=h)
            if control:
                signs.update(loom=control[0])
            settings = transfers(ldc, info, tape)
            yield (*compile_rows(info, tape, h != 0, settings), signs)

    paired = split.deliveries(root, keys=booking.KEYS, manifests=pins)
    return dict(paired=summarize(read(paired)), additional=summarize(read(matched.additional(other, pin))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paired', type=Path)
    parser.add_argument('additional', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.paired, args.additional, args.ldc), indent=2, allow_nan=False))
