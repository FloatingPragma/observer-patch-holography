"""Separate a turn on a quiet report from two uncalibrated turns on the moving report."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm

from . import fresh, hold, predict, receiver


def probability(data, low, high, last_low, last_high):
    """First two phases on the idle report only. The last report always occurs."""
    a, b, d, e, c = data['terms'].T
    r, s = np.exp(-1j*low), np.exp(-1j*last_low)
    t = np.exp(-1j*(last_high+high*data['idle']))
    return abs(a+b*s+d*r+e*r*s+c*t)**2


def columns(data, anchor, test):
    """The diagonal and the real design for every unmeasured rotation."""
    a, b, d, e, c = data['terms'].T
    if test == 'low':
        phase = np.exp(-1j*anchor)
        a, b = a+d*phase, b+e*phase
        base = abs(a)**2+abs(b)**2+abs(c)**2
        terms = [a.conj()*b, a.conj()*c, b.conj()*c]
    elif test == 'high':
        c = c*np.exp(-1j*anchor*data['idle'])
        base = np.sum(abs(data['terms'])**2, axis=1)
        terms = [a.conj()*b+d.conj()*e, a.conj()*d+b.conj()*e, a.conj()*e, b.conj()*d,
                 a.conj()*c, b.conj()*c, d.conj()*c, e.conj()*c]
    else:
        raise ValueError('unknown held angle')
    z = 2*np.column_stack(terms)
    return np.column_stack([base, z.real, z.imag])


def compress(data, bits, angles, test, transfer=None):
    """Each column is a constant plus one cosine and sine of the test angle."""
    aim = probability(data, *angles, *(angles if transfer is None else transfer))
    blocks = []
    for q in (-1, 1):
        for parity in (0, 1):
            use = (data['charge'] == q) & (data['end'] % 2 == parity)
            if not np.any(use):
                continue
            zero, half, quarter = [columns(data[use], v, test) for v in (0., np.pi, np.pi/2)]
            constant = (zero+half)/2
            basis = np.column_stack([constant, zero-constant, quarter-constant, aim[use]])
            Q, R = np.linalg.qr(basis, mode='reduced')
            # Only the last multiplication uses answers.
            blocks.append((np.split(R[:, :-1], 3, axis=1), R[:, -1], Q.T@bits[use]))
    return blocks


def evaluate(blocks, x):
    """A fixed linear contrast per trial value. Pay for numerical projection error."""
    size = score = error = 0.
    for (a, b, c), aim, answers in blocks:
        M = a+b*np.cos(x)+c*np.sin(x)
        base, X = M[:, 0], M[:, 1:]
        v = aim-base
        w = v-X@np.linalg.lstsq(X, v, rcond=1.e-10)[0]
        size += w@w
        score += w@(answers-base)
        error += np.linalg.norm((w@X).reshape(2, -1), axis=0).sum()
    return float((score-error)/np.sqrt(size)) if size > 1.e-16 else 0.


def scan(d, bits, angles, test, n=1024, *, transfer=None):
    if test == 'low':
        use = d['idle'] == 1
        d, bits = d[use], bits[use]
    if not len(d) or n < 2:
        raise ValueError('empty angle scan')
    blocks = compress(d, bits, angles, test, transfer)
    limit = receiver.BOUND+1.e-6
    radius = np.pi/n
    pad = np.sqrt(d['idle'].sum())*radius/2
    centres = -np.pi+(2*np.arange(n)+1)*radius
    keep = np.array([evaluate(blocks, x) <= limit+pad for x in centres])
    edges = np.r_[False, keep, False].astype(int)
    cuts = np.flatnonzero(np.diff(edges)).reshape(-1, 2)
    return dict(n=len(d), held=int(d['idle'].sum()), width=2*radius, variation=float(pad),
                stopped=evaluate(blocks, 0.), learned=evaluate(blocks, angles[int(test == 'high')]),
                intervals=(-np.pi+cuts*2*radius).tolist())


def challenge(d, bits, angles):
    """Test the fixed learned pair itself against a mixture of held-angle changes."""
    use = d['idle'] == 1
    quiet = d[use]
    x, y = angles

    def scores(a, b):
        p = np.clip(probability(quiet, a, b, x, y), 1.e-12, 1-1.e-12)
        return float(np.where(bits[use], np.log(p), np.log1p(-p)).sum())

    reference = scores(x, y)
    changes = [scores(x+a, y+b)-reference for a, b in predict.NEARBY]
    return dict(stop_low=reference-scores(0., y), stop_high=reference-scores(x, 0.),
                against_learned=float(logsumexp(changes)-np.log(len(changes))))


def shifted_control(d):
    """Synthetic signs on the recorded settings. Add 1.1 only to the held high phase."""
    x, y, extra = .52, 1.37, 1.1
    shifted = d.copy()
    shifted['terms'][:, 4] *= np.exp(-1j*extra*d['idle'])
    p = probability(shifted, x, y, x, y)
    np.testing.assert_allclose(p, probability(d, x, y+extra, x, y), rtol=0., atol=1.e-12)
    simulated = np.random.default_rng(3433).random(len(d)) < p
    blocks = compress(d, simulated, (x, y+extra), 'high', transfer=(x, y))
    return dict(stop=evaluate(blocks, 0.), unshifted=evaluate(blocks, y),
                shifted=evaluate(blocks, y+extra))


def summarize(samples):
    """Report each angle and charge separately. Count the paired fields only once."""
    parts, groups, counts, meters = zip(*samples, strict=True)
    by_key = {k:v for batch in counts for k, v in batch.items()}
    if len(by_key) != sum(map(len, counts)):
        raise ValueError('reused settlement')
    numbers = {k:sum(row[k] for row in by_key.values()) for k in next(iter(by_key.values()))}
    readings = {}
    z = norm.isf(.001/16)
    for k in meters[0]:
        n, variance, a, b = sum(batch[k] for batch in meters)
        if n <= 0:
            raise ValueError('missing electrical control')
        readings[k] = dict(count=int(n), close=float(a/n), opening=float(b/n),
                           radius=float(z*np.sqrt(variance)/n))
    result = dict(settlements=len(by_key), counts=numbers, electric=readings)
    d = np.concatenate(parts)
    result['synthetic'] = shifted_control(d)
    fit = json.loads((predict.HERE/'learned.json').read_bytes())
    for arm in fresh.ARMS:
        angles = fit[arm]['constant']['angles']
        bits = np.concatenate([g[arm] for g in groups])
        rates = {}
        for label, q in [('both', 0), ('vacancy', -1), ('double', 1)]:
            use = d['charge'] == q if q else np.ones(len(d), bool)
            rates[label] = {k:scan(d[use], bits[use], angles, k) for k in ('low', 'high')}
            rates[label]['challenge'] = challenge(d[use], bits[use], angles)
        result[arm] = rates
    return result


def report(first, second, earlier):
    matched = summarize([hold.sample(first, 'first'), hold.sample(second, 'second')])
    calibration = summarize([hold.sample(earlier, 'earlier')])
    return dict(matched=matched, earlier=calibration)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('first', 'second', 'earlier'):
        parser.add_argument(name, type=Path)
    print(json.dumps(report(**vars(parser.parse_args())), indent=2, allow_nan=False))
