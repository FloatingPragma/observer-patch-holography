"""Local active turns with arbitrary owner-specific phases before sealing."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance, seal_clock
from .. import clock, clock_trial as trial, trial_booking as booking
from ..paired_signals import read
from . import meters, hands

WIDTH = meters.LENGTH
N = 2048
RADIUS = np.pi/N
EPS = np.r_[0., np.geomspace(.0001, .5, 65)]
THRESHOLD = np.log(1000)


@dataclass
class Panel:
    home: np.ndarray
    age: np.ndarray
    fixed: np.ndarray
    moving: np.ndarray
    doublet: np.ndarray
    delay: np.ndarray


def compile_panel(info, contrast, fired, delay):
    """Only sites whose last reset precedes the seal by 1 through 48 active pulses."""
    t, n = fired.shape
    last = (fired*np.arange(1, t+1)[:, None]).max(axis=0)
    home = np.flatnonzero((last < t) & (last >= t-WIDTH))
    age = t-last[home]
    # No later exchange of this hand can occur without another reset.
    v = hands.pulse_series(info, contrast, home, last[home], age)
    a = (clock.AXIS@v[:, :3])[:, 0]
    b = v[:, 0]-a
    c = v[:, 3, 0]*np.where(home % 2, -1j, 1)
    return Panel(home, age, a/np.sqrt(2), b/np.sqrt(2), c/np.sqrt(2), delay[home])


def forecast(d, spindle):
    """Use the nominal instrument only in the numerator of the test."""
    x = clock.LOW if spindle else 0.
    y = (clock.RHO if spindle else 1.)*clock.LOW
    powers = np.exp(-1j*x*np.arange(d.fixed.shape[1]))
    a = d.fixed@powers
    b = (d.moving@powers)*np.exp(-1j*x*d.delay)
    c = d.doublet*np.exp(-1j*y*(d.age+d.delay))
    return np.clip(abs(a+b+c)**2, 1.e-12, 1-1.e-12)


def envelope(a, b, c, error):
    """Owner-specific phases sweep the triangle interval. Pad in amplitude."""
    total = a+b+c
    lower = 2*np.maximum(np.maximum(a, b), c)-total
    return (np.maximum(0., lower-error-1.e-10)**2,
            np.minimum(1., total+error+1.e-10)**2)


def reference_and_limits(d, spindle, padding=0.):
    p = forecast(d, spindle)
    c = abs(d.doublet[:, None])
    # Zero active turn, then progressively larger per-pulse perturbations.
    a0, b0 = abs(d.fixed.sum(axis=1))[:, None], abs(d.moving.sum(axis=1))[:, None]
    stopped = envelope(a0, b0, c, d.age[:, None]*EPS/4+padding)
    if not spindle:
        # Without a low-frequency splitting every doublet turn can move
        # into the private seal phase. The active triplet is fixed.
        return p, stopped, None

    def centres(coef):
        shifted = coef*np.exp(-1j*RADIUS*np.arange(coef.shape[1]))
        return abs(np.fft.fft(shifted, n=N, axis=1))

    moving = centres(d.moving) if d.moving.any() else 0.
    active = envelope(centres(d.fixed), moving, c, d.age[:, None]*RADIUS/4+padding)
    return p, stopped, active


def evidence(p, bounds, bits):
    """The denominator is the projection of the forecast on the null interval."""
    p = p[:, None]
    q = np.clip(p, *bounds)
    if np.any((q <= 0) | (q >= 1)):
        raise ArithmeticError('degenerate likelihood denominator')
    return np.where(bits[:, None], np.log(p/q), np.log((1-p)/(1-q)))


def scan(root, arm, sample):
    if sample not in ('paired', 'other'):
        raise ValueError('unknown owner sample')
    base = root/arm
    anchor = json.loads((read.HERE/'native.json').read_bytes())
    path = base/'manifest.json'
    if arm not in ('spindle', 'loom') or booking.digest(path) != anchor[arm]:
        raise ValueError('unknown owner archive')
    book = json.loads(path.read_bytes())
    names = ('all', 'near', 'far') if sample == 'paired' else ('all',)
    counts = {}
    stopped = {k:np.zeros(len(EPS)) for k in names}
    values = {k:np.zeros(N) for k in names}
    for key, entry in book.items():
        case = anchor['cases'][key]
        if isinstance(case, dict) != (sample == 'paired'):
            continue
        info, tape, h = trial.read(base, key, entry)
        hops = seal_clock.distances(info['neighbors'])
        delay = hops.max(axis=1)+1
        panel = compile_panel(info, tape['lo']-tape['hi'], h != 0, delay)
        p, limits, grid = reference_and_limits(panel, arm == 'spindle')
        use = {'all':np.ones(len(panel.home), bool)}
        if sample == 'paired':
            B = balance.loops(info, balance.design(info)[0])
            for name, homes, _ in meters.groups(info, B, case['edge']):
                use[name] = homes[panel.home]
        counts[key] = [int(use[k].sum()) for k in names]
        with np.load(base/'records'/key/'versions.npz') as data:
            digest = entry['receipts'][0]['active_sha256']
            checked, answers = seal_clock.seal_bits(info, dict(data), digest, hops)
        np.testing.assert_array_equal(checked, delay)
        plus = answers[panel.home] > 0
        test = evidence(p, limits, plus)
        full = evidence(p, grid, plus) if grid is not None else None
        for name, ids in use.items():
            stopped[name] += test[ids].sum(axis=0)
            if full is not None:
                values[name] += full[ids].sum(axis=0)
    result = {name:dict(owners=sum(row[j] for row in counts.values()),
                        **regions(stopped[name], values[name])) for j, name in enumerate(names)}
    return dict(counts=counts, result=result)


def regions(stopped, values):
    rejected = np.cumprod(stopped > THRESHOLD+1.e-6).sum()
    below = float(EPS[rejected-1]) if rejected else None
    retained = np.flatnonzero(values <= THRESHOLD+1.e-6)
    islands = np.split(retained, np.flatnonzero(np.diff(retained) != 1)+1)
    return dict(log_against_stop=float(stopped[0]), rejected_through=below,
                angles=[[float(2*cell[0]*RADIUS), float(2*(cell[-1]+1)*RADIUS)]
                        for cell in islands if len(cell)])


def summarize(samples, audit):
    results = {}
    for name in ('paired', 'other'):
        left, right = samples['spindle', name], samples['loom', name]
        if left['counts'] != right['counts']:
            raise ValueError('different local histories')
        results[name] = dict(counts=left['counts'], spindle=left['result'], loom=right['result'])
    results['audit'] = audit
    return results


if __name__ == '__main__':
    from . import audit
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    samples = {(arm, group):scan(args.root, arm, group)
               for arm in ('spindle', 'loom') for group in ('paired', 'other')}
    print(json.dumps(summarize(samples, audit.verify(args.root)), indent=2, allow_nan=False))
