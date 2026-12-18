"""Compare a receiver's central round trip to the proposed static shell."""
import json
from math import asinh, log, pi, sinh, sqrt

import numpy as np

from . import echo, shell, spacing
from .clock import HERE


def chain(info, tape, signs, digest):
    roots = echo.journal_range.active_chain(info, tape, signs, digest)
    k = int(np.flatnonzero(signs[:-2, 0])[0])
    return [dict(home=i, **echo.packet(*roots, k+1, i, 1, int(signs[k, 0])))
            for i in sorted(info['neighbors'][0])]


def corrected(info, tape, readings, product):
    """Reference and changed kick. All later transfers are the delivered settings."""
    m = spacing.reader.layout(info)
    codes = spacing.sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    u = spacing.reader.pulses(spacing.ports.H[m.port], (tape['lo'][0]-tape['hi'][0])/sqrt(12))
    e = np.zeros_like(u)
    predictions = []
    for k in range(min(info['passes'], 24)):
        observation, gradient = spacing.reader.loops_and_gradient(m, u)
        predictions.append(observation)
        old = codes[m.pair[:, 0], k, m.slot[:, 0]]
        j = old//3 % 3-old//27
        e += j[:, None, None]*spacing.reader.Y-3*product*gradient
        u = u @ spacing.reader.drift(e)
    return ((np.asarray(predictions)-readings[:len(predictions)])**2).sum((1, 2))/3


def read(key, study, score, high):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong commitments')
    turns = chain(info, tape, signs, receipts[0]['active_sha256'])
    kappa = shell.KAPPA
    radius = study['radius_in_local_periods']
    kmax = high*(2*pi/log(3))
    pmax = score['all']['interval'][1]
    min_radius = radius*sqrt(spacing.REFERENCE/pmax)
    earliest = asinh(kmax*min_radius)/kmax
    # Centre the optical metric at any home. All light delays are unchanged.
    largest = study['largest_hop']
    threshold = spacing.REFERENCE*(sinh(kappa*largest/2)/sinh(kappa/2))**2
    pair_need = max(r['pair']['flat'] for r in study['tests'])
    pair_bound = spacing.REFERENCE*(pair_need*kappa/sinh(kappa))**2
    # Keep the ordinary drift, and use the smallest kick that admits all parent hops.
    normal = corrected(info, tape, tape['rate'], spacing.REFERENCE)
    trial = corrected(info, tape, tape['rate'], threshold)
    loss = (trial-normal)/2
    return dict(turns=turns, largest_kappa=kmax, largest_p=pmax, least_radius=min_radius,
                minimum_centre_roundtrip=2*earliest,
                required_for_hops=threshold, required_for_pairs=pair_bound,
                second_loop_loss=float(loss[1]), later_loop_loss=float(loss[2:].sum()),
                losses=loss.tolist())


def report():
    phases = json.loads((HERE/'profile.json').read_bytes()) | json.loads((HERE/'repeat.json').read_bytes())
    scores = json.loads((HERE/'spacing.json').read_bytes())
    domain = json.loads((HERE/'shell.json').read_bytes())
    return {k: read(k, d, scores[k], phases[k]['branches']['0']['low_envelope'][1])
            for k, d in domain.items()}


if __name__ == '__main__':
    result = report()
    (HERE/'survey.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for k, v in result.items():
        print(k, v['turns'][0]['launch'], v['turns'][0]['home'],
              v['minimum_centre_roundtrip'], v['second_loop_loss'], v['later_loop_loss'])
