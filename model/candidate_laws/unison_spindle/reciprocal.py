"""Does the field seen by the probes also respond to a unit transfer?"""
import json
from math import ceil, exp, lgamma, log, sqrt

import numpy as np

from . import feedback, paired, partner, spacing, thermal
from .clock import HERE
from ..unison_loom import surface

BALL = .005
TAIL = .025


def faithful(theta, u):
    """Mirror weight sech(theta/(2u)). Public action and thermal variance."""
    t = np.tanh(theta/(2*u))
    return float(t*t/6), float(t/6)


def sufficient(u):
    """One conservative integer power for both bands on both meshes."""
    return 256*ceil(u)**2


def single(theta, u):
    q = sufficient(u)
    a = 1/(6*q)
    v = float(a/np.tanh(theta/(2*u)))
    cap_a, cap_v = faithful(theta, u)
    if not (theta > .17 and u >= .47 and a <= cap_a and v <= cap_v):
        raise ValueError('outside the sufficient calibration')
    return a, v


def trial(key, spec, prefix):
    info, tape, _, pair = spacing.receive(HERE/'records'/key)
    if pair != spec['receipts'] or pair[0]['active_sha256'] != prefix['active']:
        raise ValueError('wrong receipts')
    b = surface.frame(info)
    d = surface.forcing(info, tape, b)
    _, track = feedback.paths(info, b)
    h = thermal.field.H
    change = tape['close']-(tape['lo']+tape['hi'])/2
    # The measured magnetic force cancels the pre-existing field.
    response = change@b['P'] + h*b['k']*d['g']
    variance = 3*(2+b['alpha']*(h*b['k'])**2)
    weight = d['j']/variance
    output = []
    # One centered block kick per exchanged hand, regardless of crossings.
    worst = np.zeros(track.shape[:2])
    for band, row in zip(thermal.BANDS, prefix['bands'], strict=True):
        w = weight[:, band]
        k, alpha = b['k'][band][0], b['alpha'][band][0]
        worst += abs(np.einsum('thj,tj->th', track[:, :, band], w))
        output.append(dict(modes=row['modes'], radius_sq=row['projected'], theta=row['theta'],
                           score=float(np.sum(response[:, band]*w)),
                           precision=float(np.sum(d['j'][:, band]*w)),
                           pointer=float(np.sum(w*w)*k*k/(12*alpha))))
    return dict(writes=info['passes'], hand=float((5/12)**2*np.sum(worst**2)), bands=output)


def grouped(rows, level, index):
    blocks = [d['bands'][index] for key, d in rows.items() if key.startswith(level)]
    total = {k:sum(b[k] for b in blocks) for k in ('modes','radius_sq','score','precision','pointer')}
    n = total['modes']
    total['angle'] = blocks[0]['theta']
    if any(abs(b['theta']-total['angle']) > 1.e-11 for b in blocks):
        raise ValueError('incompatible angular calibration')
    total['action_ratio_upper'] = 1.5*total['radius_sq']*exp(-(lgamma(n+1)+log(BALL))/n)
    return total


def summarize(rows, bands, prefix):
    groups = [b for k, b in bands.items() if k.startswith(prefix)]
    denom = sum(b['precision'] for b in groups)
    estimate = sum(b['score'] for b in groups)/denom
    pointer = sum(b['pointer'] for b in groups)
    hand = sum(d['hand'] for k,d in rows.items() if k.startswith(prefix))
    width = sqrt(denom+pointer+hand)/denom
    lower = estimate-sqrt(2*log(1/TAIL))*width

    def mean(fn):
        return sum(b['precision']*fn(b) for b in groups)/denom

    def control(b):
        return dict(predicted=b, upper_tail=exp(-.5*(max(0., estimate-b)/width)**2))

    rates = {name:control(mean(lambda r: 6*faithful(r['angle'], u)[0]))
             for name, u in paired.RATES.items()}
    powers = {str(q):mean(lambda b: min(1., q*b['action_ratio_upper'])) for q in [1,2,3,4,5,10]}
    return dict(estimate=estimate, precision=denom, pointer=pointer, hand=hand, width=width,
                lower=lower, predictions=rates, ball_upper=powers,
                native_z=(estimate-1)*sqrt(denom))


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    early = json.loads((HERE/'thermal.json').read_bytes())['panels']
    rows = {k:trial(k, spec, early[k]) for k,spec in manifest.items()}
    bands = {level+'_'+str(i+1):grouped(rows, level, i)
             for level in ('L1','L2') for i in range(2)}
    tests = {level or 'all':summarize(rows, bands, level) for level in ('L1','L2','')}
    forced = partner.report(faithful)
    transport = feedback.report(faithful, forced)
    direct = partner.report(single)
    matched = feedback.report(single, direct)
    powers = {name:sufficient(u) for name, u in paired.RATES.items()}
    return dict(transfer=tests, bands=bands, histories=rows,
                external=forced, disturbance=transport, powers=powers,
                direct=direct, reciprocal_disturbance=matched)


if __name__ == '__main__':
    data = report()
    (HERE/'reciprocal.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for k,v in data['transfer'].items():
        print(k, v)
    print(data['disturbance']['rates'])
    print(data['powers'], data['reciprocal_disturbance']['rates'])
