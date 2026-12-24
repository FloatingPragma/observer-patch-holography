"""Check the late sign test with direct matrix products and altered detector laws."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import ports
from ...unison_loom import reader, seal_clock
from .. import clock_trial as trial, law, trial_booking as booking
from ..paired_signals import read
from . import terminal

ERROR = np.array([0., .001, .005, .01, .02, .05, .1])
BOUNDARY = np.array([135, 136, 213, 214])


def direct(info, tape, h, delay, angles):
    """Build the complete five-mode rotation at each step from the two declared ports."""
    layout = reader.layout(info)
    t = len(h)
    reset = np.array([int(np.max(np.flatnonzero(col)+1, initial=0)) for col in h.T])
    ids = np.flatnonzero((t-reset > 0) & (t-reset <= terminal.WIDTH))
    contacts = np.empty((layout.n, 3), int)
    orientation = np.empty_like(contacts)
    for e, (pair, slot) in enumerate(zip(layout.pair, layout.slot, strict=True)):
        contacts[pair, slot] = e
        orientation[pair, slot] = [1, -1]
    generators, basis = np.linalg.eigh(law.G)
    tick = (basis*np.exp(-1j*np.outer(angles, generators))[:, None, :])@basis.conj().T
    # The low generator has one fixed and two rotating directions.
    projector = basis[:, :1]@basis[:, :1].conj().T
    v = np.tile(reader.RESET, (len(ids), len(angles), 1))
    for k in range(max(0, t-terminal.WIDTH), t):
        keep = reset[ids] <= k
        site = ids[keep]
        value = (tick@v[keep, :, :, None])[..., 0]
        for j in range(3):
            e = contacts[site, j]
            x = orientation[site, j]*(tape['lo'][k, e]-tape['hi'][k, e])/np.sqrt(12)
            c = np.expm1(1j*x)[:, None, None]
            R = np.eye(5)+c*ports.P[layout.port[e]]+c.conj()*ports.Q[layout.port[e]]
            value = value@R.transpose(0, 2, 1)
        v[keep] = value
    a = v@projector[0]/np.sqrt(2)
    b = v[:, :, 0]/np.sqrt(2)-a
    c = np.where(ids % 2, -1j, 1)[:, None]*v[:, :, 3]/np.sqrt(2)
    # First entry is the ordinary forecast. Rotate to the actual seal.
    rot = (basis*np.exp(-1j*angles[0]*np.outer(delay[ids], generators))[:, None, :])
    w = (rot@basis.conj().T@v[:, 0, :, None])[..., 0]
    p = abs(w[:, 0]+np.where(ids % 2, -1j, 1)*w[:, 3])**2/2
    return ids, t-reset[ids], np.stack([abs(a), abs(b), abs(c)]), p


def check(info, tape, h, delay, answer):
    angles = np.r_[np.pi/6, 0., terminal.RADIUS*(2*BOUNDARY+1)]
    ids, age, lengths, p = direct(info, tape, h, delay, angles)
    # Independent triangle calculation by sorting the three lengths.
    small, middle, large = np.sort(lengths[:, :, 1:], axis=0)
    pad = age[:, None]*np.r_[0., terminal.RADIUS*np.ones(len(BOUNDARY))]/4+1.e-10
    lo = np.maximum(0., large-small-middle-pad)**2
    hi = np.minimum(1., large+small+middle+pad)**2
    prob = np.clip(p[:, None], 1.e-12, 1-1.e-12)
    target = np.minimum(hi, np.maximum(lo, prob))
    true = answer[ids, None] > 0
    score = np.where(true, np.log(prob)-np.log(target), np.log1p(-prob)-np.log1p(-target))
    wide = np.clip(prob, lo[:, :1]-ERROR, hi[:, :1]+ERROR)
    other = np.where(true, np.log(prob/wide), np.log((1-prob)/(1-wide)))
    flipped = np.where(true[:, 0], np.log((1-prob[:, 0])/(1-target[:, 0])),
                       np.log(prob[:, 0]/target[:, 0]))
    return score, other, np.maximum(0., score[:, 0]-flipped)


def budget(total, losses):
    """How many of the largest favourable contributions could be lost?"""
    return int(np.sum(total-np.cumsum(np.sort(losses)[::-1]) > terminal.THRESHOLD+1.e-6))


def verify(root):
    base = root/'spindle'
    ref = json.loads((read.HERE/'native.json').read_bytes())
    if booking.digest(base/'manifest.json') != ref['spindle']:
        raise ValueError('unknown owners')
    rows = []
    for key, entry in json.loads((base/'manifest.json').read_bytes()).items():
        if isinstance(ref['cases'][key], dict):
            continue
        info, tape, h = trial.read(base, key, entry)
        hops = seal_clock.distances(info['neighbors'])
        with np.load(base/'records'/key/'versions.npz') as data:
            digest = entry['receipts'][0]['active_sha256']
            delay, answer = seal_clock.seal_bits(info, dict(data), digest, hops)
        rows.append(check(info, tape, h, delay, answer))
    tests, varied, losses = map(np.concatenate, zip(*rows, strict=True))
    total = float(tests[:, 0].sum())
    spheres = np.array([float(v[:, 0].sum()) for v, _, _ in rows])
    return dict(n=len(tests), stopped=total, cell=BOUNDARY.tolist(),
                boundary=tests[:, 1:].sum(axis=0).tolist(),
                perturbation=ERROR.tolist(), detector=varied.sum(axis=0).tolist(),
                sign_flips=budget(total, losses),
                owners=budget(total, np.maximum(0., tests[:, 0])),
                preparations=budget(total, np.maximum(0., spheres)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(verify(parser.parse_args().root), indent=2, allow_nan=False))
