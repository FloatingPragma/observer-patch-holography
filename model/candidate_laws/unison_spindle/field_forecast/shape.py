"""One source set, two disjoint shells. Separate waveform and integer-shift tests."""

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import chi2

from . import signs

FILTERS = {
    'loop': np.array([[1.2, 5.3, 9.1, 6.9, -2.8, -5.7, -10.4, -7.2, -4, 2, 5.5, 5.8],
                      [-.5, -.3, 1.3, 3.3, .5, 4, 1.3, -2.4, -4, -4.9, -3.6, -1.5]]),
    'electric': np.array([[.6, 1.5, 5.2, 6, 6.2, 3.5, -.7, -2.1, -4, -2.7, .8, 2.9],
                          [.3, -.7, -2.5, .3, 1.1, 3.7, 4.3, 2.2, 2.1, -.7, -3.6, -1.6]]),
}
VARIANCE = {'loop': 39/25, 'electric': 3/2}
SHIFT_ALPHA = .0008
SHAPE_ALPHA = .004
INNER_ALPHA = .001


def shells(chart, outer):
    inner = signs.Design.from_chart(chart, 1, outer.sources)
    check = signs.Design.from_chart(chart, 2, outer.sources)
    for name in ('corners', 'edges', 'kernel', 'response'):
        np.testing.assert_array_equal(getattr(check, name), getattr(outer, name))
    if (np.intersect1d(inner.corners, outer.corners).size
            or np.intersect1d(inner.edges, outer.edges).size):
        raise ValueError('overlapping receivers')
    return inner, outer


def measure(layout, z, even, tape):
    w, loop, electric = layout.readings(z, even, tape)
    result = {}
    for key, y, h in [('loop', loop, layout.kernel),
                      ('electric', electric, layout.response.T@layout.kernel)]:
        prediction = h@w
        vectors = (FILTERS[key]@y@h)*w
        result[key] = (vectors, y[:11]@prediction, float(prediction@prediction))
    return result


def waveform(inner, outer):
    """Lower bound the worse of two squared sign scores for every common direction."""
    p, q = (v.sum(axis=1) for v in (inner, outer))
    first, second = np.outer(p, p), np.outer(q, q)
    left, right = inner@inner.T, outer@outer.T
    best, exponent = -np.inf, None
    for k in range(-48, 48):
        t = 2.**(k/8)
        denominator = t*left+right
        low, high = eigvalsh(denominator)
        if low <= 1.e-12*high:
            return None
        value = eigvalsh(t*first+second, denominator)[0]
        if value > best:
            best, exponent = value, k
    return dict(lower=float(best), exponent=exponent, bound=float(min(1., 4*np.exp(-best/2))),
                sums=[p.tolist(), q.tolist()], inner=left.tolist(), outer=right.tolist())


def shifts(a, b):
    if a is None or b is None:
        return None
    tests = {}
    for h in range(-4, 5):
        n = 11-abs(h)
        rows = np.stack([a[max(0, -h):max(0, -h)+n], b[max(0, h):max(0, h)+n]])
        squares = np.linalg.svd(rows, compute_uv=False)**2
        tests[str(h)] = dict(squares=squares.tolist(), bound=float(chi2.sf(squares[1], n)))
    return tests


def compare(samples, key):
    vectors, profiles = [], []
    for group in samples:
        v, y, energy = zip(*(item[key] for item in group), strict=True)
        vectors.append(np.concatenate(v, axis=1))
        scale = np.sqrt(sum(energy)*VARIANCE[key])
        profiles.append((sum(y)/scale).tolist() if scale else None)
    tests = shifts(*profiles)
    return dict(waveform=waveform(*vectors), inner=profiles[0], outer=profiles[1], shifts=tests,
                surviving=[int(h) for h, row in tests.items() if row['bound'] > SHIFT_ALPHA]
                if tests else None)


def report(samples):
    if not samples[0]:
        return None
    result = {key: compare(samples, key) for key in FILTERS}
    a, b = [v['surviving'] for v in result.values()]
    result['common'] = sorted(set(a) & set(b)) if a is not None and b is not None else None
    return result
