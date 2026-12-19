"""Test the radial wave with an arbitrary signed source response over two reports."""

import argparse
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path

from . import wave_records

CUT = Q(417529, 100000)

# Each pair compares a necessary lower bound with a necessary upper bound.
PICKS = {
    'L3-1804': (11, 1, 11, 78),
    'L4-1805': (21, 1, 21, 125),
    'L4-2805': (41, 1, 13, 1),
    'L4-3805': (27, 1, 27, 408),
    'L4-41005': (30, 3, 30, 485),
    'L5-1806': (88, 1, 88, 980),
    'L5-2806': (44, 1, 44, 336),
    'L5-3806': (56, 1, 56, 486),
    'L5-41006': (14, 1, 14, 203),
    'L6-1807': (121, 1, 121, 2970),
    'L6-2807': (46, 1, 46, 2093),
    'L6-3807': (57, 1, 57, 3289),
    'L6-41007': (8, 1, 8, 3732),
}
# Positive step, signed gain now, signed gain one report back
FITS = {
    'L3-2804': ('0.00123', '2.73', '-2.79'),
    'L3-3804': ('0.0000001', '0.1708', '0'),
    'L3-41004': ('0.00010975', '3.58925', '-3.55762'),
}


def radius(square):
    """Round the noise allowance up to a multiple of 2^-60."""
    z = 3*CUT**2*square
    return Q(isqrt((z.numerator << 120)//z.denominator)+1, 1 << 60)


def values(c, projection):
    s, t, check = projection
    a, b = map(Q, c['mean'])
    da, db = map(Q, c['mean_error'])
    p, r, q = map(Q, c['gram'])
    dp, dr, dq = map(Q, c['gram_error'])
    if (not c['informative'] or s <= 0 or min(p, q, da, db, dp, dq, dr) < 0
            or abs(p-check) > dp or (p+dp)*(q+dq) < max(0, abs(r)-dr)**2):
        raise ValueError('inconsistent detector contrast')
    return s, t, a, b, da, db, p, r, q, dp, dr, dq


def strip(data):
    """Enclose the current gain plus t/s times the previous gain."""
    s, t, a, b, da, db, p, _, q, dp, _, dq = data
    ea = da+radius(p+dp)
    eb = db+radius(q+dq)
    return ((s+a-ea)/s, (b-eb)/s, (s+a+ea)/s, (b+eb)/s, t/s)


def difference(left, right):
    low, slope, _, _, x = left
    _, _, high, drift, y = right
    return low-high, slope-drift, y-x


def exclude(first, second):
    """Two necessary inequalities must sum to an impossibility for every step."""
    a, b, c = first
    d, e, f = second
    if not c > 0 > f:
        raise ValueError('previous gain is not eliminated')
    intercept = (c*d-f*a)/(c-f)
    slope = (c*e-f*b)/(c-f)
    if intercept <= 0 or slope < 0:
        raise ValueError('no strict separation for all nonnegative steps')
    return intercept, slope


def check_fit(data, step, now, earlier):
    """Check a surviving point with the correlated variance and all errors adverse."""
    s, t, a, b, da, db, p, r, q, dp, dr, dq = data
    if step <= 0:
        raise ValueError('nonpositive step')
    residual = abs(a+(1-now)*s-earlier*t+step*b)+da+step*db
    var = 3*(p-dp+2*step*(r-dr)+step**2*(q-dq))
    if var <= 0 or residual**2 >= CUT**2*var:
        raise ValueError('point misses a reading')
    return residual**2/var


def verify(row, projections):
    key = row['sphere']
    tests = row['contrasts']
    if (row['cutoff'] != float(CUT) or len(tests) > 21
            or len(set(c['k'] for c in tests)) != len(tests)):
        raise ValueError('wrong tests')
    data = {c['k']:values(c, projections[c['k']]) for c in tests}
    if key in FITS:
        point = tuple(map(Q, FITS[key]))
        score = max(check_fit(v, *point) for v in data.values())
        return dict(point=FITS[key], max_score_upper=(isqrt(score*10**6//1)+1)/1000)
    i, j, k, l = PICKS[key]
    limits = {f:strip(v) for f, v in data.items()}
    a, b = exclude(difference(limits[i], limits[j]), difference(limits[k], limits[l]))
    return dict(pairs=PICKS[key], intercept_lower=(a*10**6//1)/10**6,
                slope_lower=(b*1000//1)/1000)


def audit(root, fetch=False):
    results = {}
    for row, info in wave_records.records(root, fetch):
        fs = [c['k'] for c in row['contrasts']]
        result = verify(row, wave_records.project(info, fs))
        results[row['sphere']] = result
    if len(results) != 16 or set(results) != PICKS.keys() | FITS.keys():
        raise ValueError('incomplete survey')
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--fetch', action='store_true', help='download missing released inputs')
    args = parser.parse_args()
    print(json.dumps(audit(args.root, args.fetch), indent=2, allow_nan=False))
