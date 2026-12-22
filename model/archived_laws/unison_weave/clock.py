"""Estimate one central turn from active Weave signs on L1. Freeze it on L2."""
import json
from typing import NamedTuple

import numpy as np
from scipy.special import logsumexp

from ..chime import ports
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive
from . import hands, law

GRID = 7200


class Data(NamedTuple):
    age: np.ndarray
    fixed: np.ndarray
    rotating: np.ndarray
    plus: np.ndarray


def coefficients(samples):
    """The products at zero central phase, in each transported word's order."""
    age = np.array([s.age for s in samples], int)
    # Multiply only live words at each depth. No central phase enters this pass.
    order = np.argsort([-len(s.angles) for s in samples])
    words = [samples[i].angles for i in order]
    psi = np.tile(law.PLUS, (len(words), 1))
    n = len(words)
    for k in range(len(words[0])):
        while len(words[n-1]) <= k:
            n -= 1
        port, angle = map(np.array, zip(*(word[k] for word in words[:n])))
        c = np.expm1(1j*angle)[:, None]
        p = np.einsum('nij,nj->ni', ports.P[port], psi[:n])
        q = np.einsum('nij,nj->ni', ports.Q[port], psi[:n])
        psi[:n] += c*p+c.conj()*q
    analyzer = law.TEST[[s.end % 2 for s in samples]]
    component = analyzer.conj()*psi[np.argsort(order)]
    return age, component[:, :3].sum(axis=1), component[:, 3:].sum(axis=1)


def unpack(key, manifest):
    info, tape, signs, receipts = receive(law.HERE/'records'/key)
    if (receipts != manifest[key]['receipts'] or tape['rate'][:, :, 3].any()
            or (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('wrong delivery or preparation')
    # Carry only the difference forward. Pass the mask, never the outcomes.
    dz = tape['lo']-tape['hi']
    paths = hands.paths(info, dict(lo=dz, hi=np.zeros_like(dz)), signs != 0)
    if [(s.write-1, s.end) for s in paths] != list(zip(*np.nonzero(signs))):
        raise ValueError('trigger order')
    return Data(*coefficients(paths), signs[signs != 0] > 0)


def pool(rows):
    return Data(*(np.concatenate(field) for field in zip(*rows)))


def probability(data, theta):
    amp = data.fixed + data.rotating*np.exp(-1j*np.asarray(theta)[..., None]*data.age)
    return np.clip(np.abs(amp)**2, 0., 1.)


def logp(data, theta):
    p = probability(data, theta)
    with np.errstate(divide='ignore'):
        return np.log(np.where(data.plus, p, 1-p)).sum(axis=-1)


def fit(data):
    theta = np.arange(GRID)*(2*np.pi/GRID)
    ll = np.concatenate([logp(data, block) for block in np.array_split(theta, 60)])
    best = int(ll.argmax())
    peaks = np.flatnonzero((ll > np.roll(ll, 1)) & (ll >= np.roll(ll, -1)))
    ranked = peaks[np.argsort(ll[peaks])[::-1]]
    # Finite pointwise test via an equally weighted mixture of predictions.
    # Retain grid candidates whose likelihood ratio against this mixture is >= .05.
    mix = logsumexp(ll)-np.log(GRID)
    accept = np.flatnonzero(ll >= mix-np.log(20))
    spans = np.split(accept, np.flatnonzero(np.diff(accept) != 1)+1)
    # For age one p - offset is linear in (cos(theta), sin(theta)).
    cross = (2*data.fixed.conj()*data.rotating)[data.age == 1]
    sv = np.linalg.svd(np.column_stack([cross.real, cross.imag]), compute_uv=False)
    return dict(grid=GRID, best=best, theta=float(theta[best]), log_mixture=float(mix),
                retained_grid_ranges=[[int(a[0]), int(a[-1])] for a in spans],
                maxima=len(peaks), highest_maxima=[
                    dict(index=int(k), loss=float(ll[best]-ll[k])) for k in ranked[:5]],
                age_one=len(cross), singular_values=sv.tolist())


def scores(data, theta):
    log = {name: float(logp(data, x)) for name, x in
           [('frozen', theta), ('nominal', np.pi/6), ('zero', 0.), ('opposite', -np.pi/6)]}
    return dict(n=len(data.age), plus=int(data.plus.sum()), max_age=int(data.age.max()),
                logp=log, frozen_minus_zero=log['frozen']-log['zero'],
                nominal_minus_frozen=log['nominal']-log['frozen'])


def run():
    manifest = json.loads((law.HERE/'manifest.json').read_bytes())
    def panel(level):
        keys = [f'L{l}-{s}' for l, s in law.BOOKINGS if l == level]
        return {k: unpack(k, manifest) for k in keys}
    train = panel(1)
    a = pool(train.values())
    calibration = fit(a)
    theta = calibration['theta']
    held = panel(2)
    b = pool(held.values())
    longest = max(held, key=lambda k: manifest[k]['writes'])
    shorter = pool([row for k, row in held.items() if k != longest])
    def subset(mask):
        return scores(Data(*(v[mask] for v in b)), theta)
    return dict(s=arc.S, calibration=calibration, train=scores(a, theta), held=scores(b, theta),
                longest=longest, shorter=scores(shorter, theta),
                held_within_train_age=subset(b.age <= a.age.max()),
                held_beyond_train_age=subset(b.age > a.age.max()),
                trials={key:dict(receipts=manifest[key]['receipts'], **scores(row, theta))
                        for key, row in {**train, **held}.items()})


if __name__ == '__main__':
    result = run()
    (law.HERE/'clock.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'trials'}, indent=2))
