"""How large a doublet turn at each transfer can the two late receivers miss?"""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from . import fresh, predict, split

CHILDREN = np.array(list(product((0, 1), repeat=3)))
LIMIT = np.log(1000.)
DEPTH = 9


def observed(d, moves, bits, angles):
    """Probability of the recorded outcome at each transported analyser."""
    x, y, extra = angles
    k = np.arange(d['poly'].shape[1])
    a = d['poly']@np.exp(-1j*x*k)
    b = d['high']*np.exp(-1j*(y*d['age']+moves*extra))
    p = abs(a+b)**2
    return np.where(bits, p, 1-p)


def deviation(rows, age, steps, ref):
    """Expansion of candidate minus frozen plus probability by frequency."""
    poly = rows['poly'][:, :age+1]
    if rows['poly'][:, age+1:].any():
        raise ValueError('inconsistent reset age')
    high = rows['high']
    terms = {(0, 0, 0): np.sum(abs(poly)**2, axis=1)+abs(high)**2-ref}
    for j in range(age+1):
        if j:
            terms[j, 0, 0] = np.sum(poly[:, :-j].conj()*poly[:, j:], axis=1)
        terms[-j, age, steps] = poly[:, j].conj()*high
    for (a, b, c), v in list(terms.items()):
        if a or b or c:
            terms[-a, -b, -c] = v.conj()
    return np.array(list(terms)), np.stack(list(terms.values()), axis=1)


def weight(v):
    """Integral of t/(1+t(1/v-1)) on [0,1], divided by v squared."""
    gap = 1-v
    small = gap < 1.e-4
    # Near one, t/(1+t(1/v-1)) >= v*t avoids subtracting near equals.
    result = .5/v
    g = gap[~small]
    result[~small] = (g/v[~small]+np.log(v[~small]))/g**2
    return result


def polynomial(d, moves, bits, ref):
    """Sum a quadratic minorant to the joint log likelihood ratio."""
    if np.any(moves < 1) or np.any(d['age'] < 1):
        raise ValueError('missing path')
    v = np.where(bits, ref, 1-ref)
    if not np.all((0 < v) & (v <= 1)):
        raise ValueError('invalid forecast')
    linear = np.where(bits, -1., 1.)/v
    penalty = weight(v)
    coeff = defaultdict(complex)
    for k, m in np.unique(np.column_stack([d['age'], moves]), axis=0):
        use = (d['age'] == k) & (moves == m)
        freq, z = deviation(d[use], k, m, ref[use])
        first = linear[use]@z
        square = z.T@(z*penalty[use, None])
        for f, a, row in zip(freq, first, square, strict=True):
            coeff[tuple(f)] += a
            for g, b in zip(freq+f, row, strict=True):
                coeff[tuple(g)] += b

    # Conjugate pairs contribute twice the real part. Retain the constant once.
    keep = sorted(f for f in coeff if f >= (0, 0, 0))
    return np.array(keep), np.array([coeff[f]*(2 if any(f) else 1) for f in keep])


def evaluate(freq, coeff, points):
    """Real value and gradient, with points indexing rows."""
    wave = coeff*np.exp(-1j*(points@freq.T))
    return wave.real.sum(axis=1), wave.imag@freq


def cover(freq, coeff, centre, depth=DEPTH, *, limit=LIMIT):
    """Discard a closed cube only when its whole likelihood bound fails."""
    curvature = abs(coeff)@(np.abs(freq).sum(axis=1)**2)
    cells = np.zeros((1, 3), dtype=int)
    history = []
    for level in range(1, depth+1):
        r = np.pi/2**level
        cells = (2*cells[:, None]+CHILDREN).reshape(-1, 3)
        keep = []
        for start in range(0, len(cells), 512):
            group = cells[start:start+512]
            points = centre+(1+2*group)*r-np.pi
            val, grad = evaluate(freq, coeff, points)
            low = val-r*abs(grad).sum(axis=1)-.5*r*r*curvature
            keep.append(group[low <= limit+1.e-6])
        cells = np.concatenate(keep)
        history.append(len(cells))
        if not len(cells):
            return dict(retained=history, angles=None)
    left = centre+2*cells.min(axis=0)*r-np.pi
    right = centre+2*(cells.max(axis=0)+1)*r-np.pi
    return dict(retained=history, angles=np.column_stack([left, right]).tolist())


def compare(d, moves, bits, angles):
    ref = predict.predict(d, angles)
    forecast = np.where(bits, ref, 1-ref)
    freq, coeff = polynomial(d, moves, bits, ref)
    centre = np.r_[angles, 0.]
    offsets = np.r_[0., .02, -.02, .08, -.08, .32, -.32, np.pi]
    pts = np.tile(centre, (len(offsets), 1))
    pts[:, 2] += offsets
    test = np.stack([observed(d, moves, bits, p) for p in pts])
    delta = test-forecast
    expected = ((weight(forecast)*delta-1/forecast)*delta).sum(axis=1)
    value, _ = evaluate(freq, coeff, pts)
    np.testing.assert_allclose(value, expected, rtol=1.e-10, atol=1.e-7)
    ratio = (np.log(test)-np.log(forecast)).sum(axis=1)
    if np.any(value > -ratio+1.e-6):
        raise ArithmeticError('likelihood lower bound failed')
    # A separate, equal mixture of whole-data likelihoods tests the reference.
    answer = cover(freq, coeff, centre)
    return dict(signs=len(bits), age=int(d['age'].max()), moves=int(moves.max()),
                one_and_one=int(((d['age'] == 1) & (moves == 1)).sum()),
                one_and_two=int(((d['age'] == 1) & (moves == 2)).sum()),
                two_and_one=int(((d['age'] == 2) & (moves == 1)).sum()),
                offsets=offsets.tolist(), log_advantage=(-ratio).tolist(),
                against_frozen=float(logsumexp(ratio[1:])-np.log(len(ratio)-1)), **answer)


def report(root):
    data, tags, groups = split.sample(root)
    fit = json.loads((predict.HERE/'learned.json').read_bytes())
    _, charge, moves = tags.T
    out = {}
    for arm in fresh.ARMS:
        angles = fit[arm]['constant']['angles']
        out[arm] = {}
        for name, mask in [('retained', charge != 0), ('vacancy', charge == -1),
                           ('double', charge == 1)]:
            out[arm][name] = compare(data[mask], moves[mask], groups[arm][mask], angles)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2, allow_nan=False))
