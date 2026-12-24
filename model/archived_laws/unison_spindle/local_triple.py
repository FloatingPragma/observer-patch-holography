"""Three opening choices hidden together from both local receivers."""
from itertools import combinations, product
import json

import numpy as np

from . import two_centres as tc
from .clock import HERE

BITS = np.array(list(product(range(2), repeat=3)))
SIGNS = 2*BITS-1
PRODUCTS = np.column_stack([SIGNS, SIGNS[:, 0]*SIGNS[:, 1], SIGNS[:, 0]*SIGNS[:, 2],
                            SIGNS[:, 1]*SIGNS[:, 2], SIGNS.prod(1)])


def select(d):
    poles = d['sources'][d['sources'] >= 12]
    for tri in combinations(poles, 3):
        v = d['V'][list(tri)]
        if np.max(abs(v@v.T-np.eye(3))) < 1.e-9:
            sites = [np.flatnonzero(d['C'][:, s]) for s in tri]
            if len(np.unique(sites)) == 18:
                return list(map(int, tri)), sites
    raise ValueError('no orthogonal triple')


def conceal(mag, sites):
    base = mag.copy()
    answers = []
    for ring in sites:
        base, bit = tc.word(base, ring)
        answers.append(bit)
    return base, int(np.array(answers)@[4, 2, 1])


def options(base, sites):
    for word in BITS:
        indices = base.copy()
        for b, ring in zip(word, sites, strict=True):
            indices[ring] ^= int(b)*tc.HALF
        yield indices


def experiment(key, receipts):
    info, tape, _ = tc.round_trip.receive(key, receipts)
    design = tc.layout(info)
    m, gains, z = tc.assignments(info, tape['lo']-tape['hi'])
    sign, mag = tc.encoded(z)
    triple, sites = select(design)
    base, answer = conceal(mag, sites)
    means = []
    for idx in options(base, sites):
        loop, _ = tc.round_trip.predict(m, tc.opening(sign, idx), gains)
        means.append(tc.local(loop, design['faces']))
    return triple, np.array(means), tc.local(tape['rate'], design['faces']), answer


def modes(mu):
    # The constant part and the first write carry no hidden setting.
    centered = (mu-mu.mean(0))/np.sqrt(3.)
    if np.ptp(mu[:, :12], axis=0).any():
        raise ValueError('first write sees a source directly')
    B = centered.T@PRODUCTS/8
    B[:12] = 0.
    mixed = B[:, 3:]
    A = B[:, :3]-mixed@np.linalg.lstsq(mixed, B[:, :3], rcond=1.e-13)[0]
    return np.linalg.svd(A, full_matrices=False)


def decoder(decomp, gain):
    u, s, vh = decomp
    factor = gain/s
    if np.any(factor > 1):
        raise ValueError('too much gain')
    P = (vh.T*factor)@u.T
    # Use three independent measured components of the first report to
    # equalize the noise. They are perpendicular to every signal column.
    P[:, :3] += (vh.T*np.sqrt(1-factor**2))@vh
    return P


def readout(means, y, end):
    mu = means[:, :, :end].reshape(8, 2, -1)
    data = y[:, :end].reshape(2, -1)
    decomposition = [modes(mu[:, i]) for i in range(2)]
    limits = [float(d[1][-1]) for d in decomposition]
    gain = min(limits)
    results = []
    for i, decomp in enumerate(decomposition):
        P = decoder(decomp, gain)
        centered = (mu[:, i]-mu[:, i].mean(axis=0))/np.sqrt(3.)
        if (np.max(abs(centered@P.T-SIGNS*gain)) > 1.e-9 or
                np.max(abs(P@P.T-np.eye(3))) > 1.e-9):
            raise ArithmeticError('failed calibration')
        observed = (data[i]-mu[:, i].mean(axis=0))@P.T/np.sqrt(3.)
        full = -np.sum((mu[:, i]-data[i])**2, axis=1)/6
        constrained = (SIGNS@observed)*gain
        results.append(dict(limit=limits[i], raw=(full-full.max()).tolist(),
                            measurement=observed.tolist(), triple=constrained.tolist()))
    return dict(gain=gain, stations=results)


def ranks(row, field):
    scores = np.array([v[field] for v in row['stations']])
    joint = scores.sum(axis=0)
    return np.vstack([scores, joint])


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    data = {}
    for key, r in book.items():
        if key.startswith('L2'):
            tri, means, y, answer = experiment(key, r['receipts'])
            windows = {str(t): readout(means, y, t) for t in (11, 22, 33, 44)}
            data[key] = dict(sources=tri, recorded=answer, windows=windows)
    tails = {}
    for field in ('raw', 'triple'):
        total = np.zeros((3, 1))
        for d in data.values():
            ll = ranks(d['windows']['44'], field)
            total = (total[:, :, None]+(ll-ll[:, d['recorded'], None])[:, None]).reshape(3, -1)
        tails[field] = np.sum(total >= -1.e-8, axis=1).tolist()
    return dict(histories=data, ranks=tails, assignments=total.shape[1])


if __name__ == '__main__':
    result = report()
    (HERE/'local_triple.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['ranks'])
